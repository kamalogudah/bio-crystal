require "file_utils"
require "./errors"
require "./coordinates"
require "./read_only"
require "./command"
require "./sequence"
require "./io/report_text"

module Bio
  module Fasta
    # A FASTA package search report in the `-m 10` machine-readable layout
    # (`fasta36`, `ssearch36`, `fastx36`, `tfastx36`, ... `-m 10`), one per
    # query. BioRuby's `Bio::Fasta::Report`.
    #
    # ```
    # report = Bio::Fasta::Report.parse(File.read("fasta-m10.txt")).first
    # {report.query_id, report.query_len, report.program_name} # => {"q1", 60, "fasta36"}
    # hit = report.hits.first
    # {hit.target_id, hit.evalue, hit.bit_score, hit.sw, hit.identity} # => {"h1", 1.2e-17, 72.1, 300, 0.967}
    # hit.lap_at                                                       # => {1, 60, 3, 62}
    # ```
    #
    # A report reads the query line (`1>>>q1 desc - 60 aa`), the text of
    # `The best scores are:` (or `!! No sequences ...`) as `list`, the
    # `; pg_` and `; mp_` lines after `>>>` as `parameters`, one `Hit` per
    # `>>` section, and the text after `>>><<<` as `log`. The lines before
    # the first query (program banner, version, citation) belong to every
    # report as `preamble`.
    #
    # ## Coordinates
    #
    # `Side#start` and `#stop` are FASTA's `al_start` and `al_stop`:
    # one-based and inclusive, counted from `offset` (`sq_offset`, usually
    # 1). On a reverse-complement match (`direction` `"r"`) the nucleotide
    # side has `start > stop`; `Side#span` gives the forward-strand
    # `Bio::Span` with `Strand::Reverse`. `Side#sequence` is the aligned text
    # as printed, from `display_start` (`al_display_start`), with `-` for
    # gaps; FASTA may print context residues around the aligned region.
    #
    # Raises `Bio::ParseError` (format `FASTA -m 10`) for a report without a
    # `>>>` query block, a hit without both sequence blocks, a block without
    # `sq_len`, `al_start`, or `al_stop`, or a number that does not parse.
    class Report
      # One sequence block of a hit: the query or the library sequence.
      class Side
        # The `>` line without `>` and FASTA's ` ..` mark.
        getter definition : String
        # The `; key: value` lines of the block.
        getter data : Hash(String, String)
        getter sequence : String
        getter length : Int64
        getter start : Int64
        getter stop : Int64
        getter offset : Int64
        getter display_start : Int64?

        # :nodoc:
        def initialize(@definition, @data, @sequence, @length, @start, @stop, @offset, @display_start)
        end

        # The first word of `definition`.
        def entry_id : String
          @definition.split(limit: 2).first? || ""
        end

        # `sq_type`: `"p"` for protein, `"D"` for DNA.
        def moltype : String?
          @data["sq_type"]?
        end

        # The aligned interval (see "Coordinates" in `Report`).
        def span : Bio::Span
          from, to = @start - @offset + 1, @stop - @offset + 1
          if from > to
            Bio::Span.from_one_based(to, from, strand: Bio::Strand::Reverse)
          else
            Bio::Span.from_one_based(from, to)
          end
        end
      end

      # One library sequence and its best alignment with the query.
      class Hit
        # The `>>` line, without `>>`.
        getter definition : String
        # The `; fa_`, `sw_`, `fx_`, ... lines, values as written.
        getter score : Hash(String, String)
        getter query : Side
        getter target : Side
        # The `; al_cons:` line(s) below the alignment, or `nil`.
        getter consensus : String?

        # :nodoc:
        def initialize(@definition, @score, @query, @target, @consensus)
        end

        # The E-value of whichever algorithm the report gives (`fa_expect`,
        # `sw_expect`, `fx_expect`, `fy_expect`, `tx_expect`, ...), or `nil`.
        def evalue : Float64?
          algorithm_value("expect")
        end

        def bit_score : Float64?
          algorithm_value("bits")
        end

        def z_score : Float64?
          algorithm_value("z-score")
        end

        # The frame or strand (`fa_frame` and so on): `"f"` forward, `"r"`
        # reverse complement, or a frame number.
        def direction : String?
          @score.each { |key, value| return value if key.ends_with?("_frame") }
          nil
        end

        # The Smith-Waterman score (`sw_score`), or `nil`.
        def sw : Int32?
          @score["sw_score"]?.try { |value| ReportText.int?(value) }
        end

        # The fraction of identical residues (`sw_ident`, 0 to 1), or `nil`.
        def identity : Float64?
          @score["sw_ident"]?.try { |value| ReportText.float?(value) }
        end

        # The fraction of similar residues (`sw_sim`), or `nil`.
        def similarity : Float64?
          @score["sw_sim"]?.try { |value| ReportText.float?(value) }
        end

        # The alignment length (`sw_overlap`), or `nil`.
        def overlap : Int32?
          @score["sw_overlap"]?.try { |value| ReportText.int?(value) }
        end

        def query_id : String
          @query.entry_id
        end

        def target_id : String
          @target.entry_id
        end

        def query_def : String
          @query.definition
        end

        def target_def : String
          @target.definition
        end

        def query_len : Int64
          @query.length
        end

        def target_len : Int64
          @target.length
        end

        def query_seq : String
          @query.sequence
        end

        def target_seq : String
          @target.sequence
        end

        def query_start : Int64
          @query.start
        end

        def query_end : Int64
          @query.stop
        end

        def target_start : Int64
          @target.start
        end

        def target_end : Int64
          @target.stop
        end

        # `{query_start, query_end, target_start, target_end}`.
        def lap_at : {Int64, Int64, Int64, Int64}
          {query_start, query_end, target_start, target_end}
        end

        private def algorithm_value(name : String) : Float64?
          @score.each do |key, value|
            next unless key.ends_with?("_#{name}")
            return ReportText.float?(value)
          end
          nil
        end
      end

      # The lines before the first query.
      getter preamble : String
      # The first word of the query description (`1>>>q1 desc - 60 aa`).
      getter query_id : String?
      # The query description without its length.
      getter query_def : String?
      getter query_len : Int64?
      # `"aa"` or `"nt"`.
      getter query_type : String?
      # The best-scores list, as written.
      getter list : String
      # The `; pg_` and `; mp_` lines, values as written.
      getter parameters : Hash(String, String)
      getter hits : Slice(Hit)
      # The text after `>>><<<`.
      getter log : String

      # :nodoc:
      def initialize(*, @preamble, @query_id, @query_def, @query_len, @query_type, @list, @parameters, hits : Array(Hit), @log)
        @hits = Bio.read_only(hits)
      end

      # Parses every query of a `-m 10` report.
      def self.parse(input : String | IO) : Array(Report)
        Parser.new(ReportText.read(input, "FASTA -m 10")).reports
      end

      # Reads the report at *path*.
      def self.open(path : Path | String) : Array(Report)
        File.open(path, "rb") { |file| parse(file) }
      end

      # `pg_name`, as `"fasta36"`.
      def program_name : String?
        @parameters["pg_name"]?
      end

      # `pg_ver`.
      def version : String?
        @parameters["pg_ver"]?
      end

      # `pg_name_alg`, as `"FASTA"` or `"Smith-Waterman"`.
      def algorithm : String?
        @parameters["pg_name_alg"]?
      end

      # `pg_matrix`, as `"BL50 (15:-5)"`.
      def matrix : String?
        @parameters["pg_matrix"]?
      end

      def each(& : Hit ->) : Nil
        @hits.each { |hit| yield hit }
      end

      # The hits with an E-value below *evalue_max*.
      def threshold(evalue_max : Float64 = 0.1) : Array(Hit)
        @hits.select { |hit| (evalue = hit.evalue) && evalue < evalue_max }
      end

      # The hits whose overlap exceeds *length_min*.
      def lap_over(length_min : Int32 = 0) : Array(Hit)
        @hits.select { |hit| (overlap = hit.overlap) && overlap > length_min }
      end

      # :nodoc:
      class Parser
        private QUERY_LINE = /\A\s*\d+>>>(.*?)\s+-\s+(\d+)\s+(aa|nt)\s*\z/
        private PAIR       = /\A;\s+([^:]+):\s*(.*)\z/

        def initialize(@text : ReportText)
        end

        def reports : Array(Report)
          starts = (0...@text.size).select { |index| @text.lines[index].matches?(/\A\s*\d+>>>/) }
          raise ParseError.new("No query line (such as '1>>>name - 60 aa')", format: "FASTA -m 10") if starts.empty?
          preamble = @text.lines[0...starts[0]].join('\n')
          starts.map_with_index do |start, index|
            finish = starts[index + 1]? || @text.size
            read_report(preamble, start, finish)
          end
        end

        private def read_report(preamble : String, start : Int32, finish : Int32) : Report
          line = @text.lines[start]
          query = line.match(QUERY_LINE)
          query_def = query.try(&.[1].strip)
          query_id = query_def.try(&.split(limit: 2).first?)
          entry = query_id
          block = (start...finish).find { |index| @text.lines[index].starts_with?(">>>") && !@text.lines[index].starts_with?(">>><<<") } ||
                  raise @text.error("Query without its >>> block", start, entry)
          list_start = (start...block).find do |index|
            @text.lines[index].starts_with?("The best scores are") || @text.lines[index].starts_with?("!!")
          end
          list = list_start ? @text.lines[list_start...block].join('\n').strip : ""
          stop = (block...finish).find { |index| @text.lines[index].starts_with?(">>><<<") } || finish
          index = block + 1
          parameters = {} of String => String
          while index < stop && (pair = @text.lines[index].match(PAIR))
            parameters[pair[1].strip] = pair[2].strip
            index += 1
          end
          hits = [] of Hit
          while index < stop
            line = @text.lines[index]
            if line.starts_with?(">>")
              hit, index = read_hit(index, stop, entry)
              hits << hit
            elsif line.blank?
              index += 1
            else
              raise @text.error("Expected a >> hit, not #{line.inspect}", index, entry)
            end
          end
          log = stop < finish ? @text.lines[(stop + 1)...finish].join('\n').strip : ""
          Report.new(preamble: preamble, query_id: query_id, query_def: query_def,
            query_len: query.try(&.[2].to_i64), query_type: query.try(&.[3]), list: list,
            parameters: parameters, hits: hits, log: log)
        end

        # A `>>` section: score lines, then the query and library blocks.
        private def read_hit(index : Int32, stop : Int32, entry : String?) : {Hit, Int32}
          definition = @text.lines[index].lchop(">>").strip
          index += 1
          score = {} of String => String
          while index < stop && (pair = @text.lines[index].match(PAIR))
            score[pair[1].strip] = pair[2].strip
            index += 1
          end
          query, index, _ = read_side(index, stop, entry, "query")
          target, index, consensus = read_side(index, stop, entry, "library")
          {Hit.new(definition, score, query, target, consensus), index}
        end

        private def read_side(index : Int32, stop : Int32, entry : String?, what : String) : {Side, Int32, String?}
          line = @text.lines[index]?
          if index >= stop || line.nil? || !line.starts_with?('>') || line.starts_with?(">>")
            raise @text.error("Hit without its #{what} sequence block", Math.min(index, @text.size - 1), entry)
          end
          at = index
          definition = line.lchop('>').strip.rchop("..").rstrip
          index += 1
          data = {} of String => String
          sequence = String::Builder.new
          consensus = nil.as(String::Builder?)
          while index < stop
            line = @text.lines[index]
            break if line.starts_with?('>')
            if pair = line.match(PAIR)
              if pair[1].strip == "al_cons"
                consensus = String::Builder.new
              else
                data[pair[1].strip] = pair[2].strip
              end
            elsif cons = consensus
              cons << line
            else
              sequence << line.strip
            end
            index += 1
          end
          length = number(data, "sq_len", at, entry)
          start = number(data, "al_start", at, entry)
          finish = number(data, "al_stop", at, entry)
          offset = data["sq_offset"]?.try { |value| int64(value, "sq_offset", at, entry) } || 1_i64
          display = data["al_display_start"]?.try { |value| int64(value, "al_display_start", at, entry) }
          {Side.new(definition, data, sequence.to_s, length, start, finish, offset, display), index, consensus.try(&.to_s)}
        end

        private def number(data : Hash(String, String), key : String, at : Int32, entry : String?) : Int64
          int64(data[key]? || raise(@text.error("Sequence block without #{key}", at, entry)), key, at, entry)
        end

        private def int64(value : String, key : String, at : Int32, entry : String?) : Int64
          value.strip.to_i64? || raise @text.error("Invalid #{key} #{value.inspect}", at, entry)
        end
      end
    end

    # Runs a FASTA package program with `-m 10` and parses its report.
    # BioRuby's `Bio::Fasta.local`.
    #
    # ```
    # fasta = Bio::Fasta::Runner.new("fasta36", "swissprot.fa", options: ["-E", "0.01"])
    # fasta.command("query.fa") # => ["fasta36", "-q", "-H", "-m", "10", "-E", "0.01", "query.fa", "swissprot.fa"]
    # fasta.query(Bio::Sequence.new("MKV...", entry_id: "q1")).first.hits
    # ```
    #
    # The command is the program, `-q -H -m 10` (quiet, no histogram,
    # machine-readable output), the caller's options, the query file, and
    # the library, as an argument array. `query` writes the sequence to a
    # temporary FASTA file. The options the runner sets (`-q`, `-H`, `-m`)
    # and those that change where or how it writes (`-O`, `-Q`) are
    # reserved. Failures raise as `Bio::Command` describes; output that does
    # not parse raises `Bio::ParseError`.
    class Runner
      RESERVED_OPTIONS = %w[-m -O -q -Q -H]

      getter program : String
      getter library : String
      getter options : Array(String)
      getter executable : String
      getter env : Process::Env
      getter timeout : Time::Span?

      def initialize(@program : String, @library : String, *, options : Enumerable(String) = [] of String,
                     executable : String? = nil, @env : Process::Env = nil, @timeout : Time::Span? = nil)
        raise ArgumentError.new("Invalid program name #{@program.inspect}") unless @program.matches?(/\A[a-z][a-z0-9_]*\z/)
        Runner.check_path(@library)
        @options = options.to_a
        if reserved = @options.find(&.in?(RESERVED_OPTIONS))
          raise ArgumentError.new("Option #{reserved} is set by Bio::Fasta::Runner")
        end
        @executable = executable || @program
      end

      def command(query_file : String) : Array(String)
        [@executable, "-q", "-H", "-m", "10"] + @options + [query_file, @library]
      end

      def query_by_filename(path : Path | String) : Array(Report)
        Runner.check_path(path.to_s)
        Report.parse(Command.run(command(path.to_s), env: @env, timeout: @timeout).stdout)
      end

      def query(sequence : Bio::Sequence | Enumerable(Bio::Sequence)) : Array(Report)
        dir = File.tempname("bio-fasta")
        Dir.mkdir(dir, 0o700)
        begin
          path = File.join(dir, "query.fa")
          File.write(path, sequence.is_a?(Bio::Sequence) ? sequence.output(:fasta) : sequence.join(&.output(:fasta)))
          query_by_filename(path)
        ensure
          FileUtils.rm_rf(dir)
        end
      end

      # :nodoc:
      def self.check_path(path : String) : Nil
        raise ArgumentError.new("Invalid file name #{path.inspect}") if path.empty? || path.starts_with?('-')
      end
    end
  end
end
