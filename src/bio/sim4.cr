require "file_utils"
require "./errors"
require "./coordinates"
require "./read_only"
require "./command"
require "./sequence"
require "./io/report_text"

module Bio
  # sim4 cDNA-to-genome alignments: the report parser and a runner.
  #
  # ```
  # report = Bio::Sim4::Report.new(File.read("mrna.sim4"))
  # report.hits.each do |hit|
  #   hit.exons.each { |exon| puts "#{exon.query_from}-#{exon.query_to}\t#{exon.hit_from}-#{exon.hit_to}\t#{exon.percent_identity}" }
  # end
  # ```
  #
  # sim4 calls the cDNA `seq1` (the query) and the genomic sequence `seq2`
  # (the hit). The parser reads the exon list of every output style and the
  # alignment of `A=4` (BioRuby reads the same styles).
  module Sim4
    # The `seq1 =` or `seq2 =` line of a hit, with the `>` line that names
    # the sequence when sim4 prints it.
    class SeqDesc
      getter entry_id : String
      getter definition : String
      getter len : Int64
      # The file name as written, with sim4's `(name)` suffix if any.
      getter filename : String

      def initialize(@entry_id, @definition, @len, @filename)
      end

      # Parses a `seq1 = file (name), 123 bp` line and its optional `>`
      # line. The identifier is the `(name)`, else the first word of the `>`
      # line, else the file name; the definition is the `>` line, else the
      # identifier. Returns `nil` if *line* does not parse.
      def self.parse(line : String, defline : String? = nil) : SeqDesc?
        match = line.match(/\Aseq[12] = (.*?),\s*(\d+)\s*bp\s*\z/) || return
        filename = match[1]
        name = filename[/\((.*)\)\z/, 1]?
        definition = defline.try(&.lchop('>').strip)
        entry_id = name || definition.try(&.split(limit: 2).first?) || filename
        new(entry_id, definition || name || filename, match[2].to_i64, filename)
      end

      def_equals_and_hash @entry_id, @definition, @len, @filename
    end

    # One side of a segment pair: its positions and aligned text.
    #
    # `from` and `to` are sim4's one-based, inclusive positions, `nil` for
    # the side of an intron or gap that has no residues. `seq` is the
    # aligned text, with spaces for gaps (sim4 marks them `-` on the match
    # line); intron sides read as written (`CTG...TAC`, or spaces on the
    # cDNA side), and segments without an alignment are empty.
    record Segment, from : Int64?, to : Int64?, seq : String

    # An exon (`kind` `Exon`) or the intron or gap between two exons.
    # Introns come only from an alignment (`A=4`): the side that shows the
    # intron text has its positions, the other side `nil`; a gap between
    # alignment blocks (after an `==` exon) has positions on both sides and
    # empty text.
    class SegmentPair
      enum Kind
        Exon
        Intron
      end

      getter kind : Kind
      # The cDNA (query) side.
      getter seq1 : Segment
      # The genomic (hit) side.
      getter seq2 : Segment
      getter midline : String
      # The exon's percent identity, `nil` for introns.
      getter percent_identity : Float64?
      # The intron orientation sim4 writes after an exon: `->` and `<-`
      # (the intron that follows is on the forward or reverse strand), `==`
      # (a gap in the alignment follows), or `""` for the last exon; `nil`
      # for introns.
      getter direction : String?

      def initialize(@kind, @seq1, @seq2, @midline, @percent_identity = nil, @direction = nil)
      end

      def exon? : Bool
        @kind.exon?
      end

      def query_from : Int64?
        @seq1.from
      end

      def query_to : Int64?
        @seq1.to
      end

      def hit_from : Int64?
        @seq2.from
      end

      def hit_to : Int64?
        @seq2.to
      end

      def qseq : String
        @seq1.seq
      end

      def hseq : String
        @seq2.seq
      end

      # The number of alignment columns (`0` without an alignment).
      def align_len : Int32
        @midline.size
      end

      # The genomic interval as a zero-based `Bio::Span`, or `nil` for a
      # side without residues.
      def hit_span : Bio::Span?
        from, to = @seq2.from, @seq2.to
        Bio::Span.from_one_based(from, to) if from && to
      end
    end

    # The alignment of seq1 with one seq2.
    class Hit
      getter seq1 : SeqDesc
      getter seq2 : SeqDesc
      getter exons : Slice(SegmentPair)
      getter introns : Slice(SegmentPair)
      # Exons and introns in order.
      getter segmentpairs : Slice(SegmentPair)
      # `{seq1, midline, seq2}` of each segment pair, as BioRuby's `align`.
      getter align : Array({String, String, String})

      def initialize(@seq1, @seq2, @complement : Bool, segmentpairs : Enumerable(SegmentPair),
                     @align = [] of {String, String, String})
        @segmentpairs = Bio.read_only(segmentpairs)
        @exons = Bio.read_only(@segmentpairs.select(&.exon?))
        @introns = Bio.read_only(@segmentpairs.reject(&.exon?))
      end

      # Returns `true` if sim4 aligned the reverse complement of seq1
      # (`(complement)`). seq1 positions then count along that reverse
      # complement; `query_span` converts them.
      def complement? : Bool
        @complement
      end

      # The cDNA interval of *exon* on the forward strand of seq1, with
      # `Strand::Reverse` for `complement?` hits.
      def query_span(exon : SegmentPair) : Bio::Span?
        from, to = exon.query_from, exon.query_to
        return unless from && to
        if @complement
          Bio::Span.new(@seq1.len - to, @seq1.len - from + 1, strand: Bio::Strand::Reverse)
        else
          Bio::Span.from_one_based(from, to)
        end
      end

      def query_id : String
        @seq1.entry_id
      end

      def query_def : String
        @seq1.definition
      end

      def query_len : Int64
        @seq1.len
      end

      def target_id : String
        @seq2.entry_id
      end

      def target_def : String
        @seq2.definition
      end

      def target_len : Int64
        @seq2.len
      end

      def hit_id : String
        target_id
      end

      def definition : String
        target_def
      end

      def len : Int64
        target_len
      end

      # Same as `exons`.
      def hsps : Slice(SegmentPair)
        @exons
      end

      def each(& : SegmentPair ->) : Nil
        @exons.each { |exon| yield exon }
      end
    end

    # A sim4 report: one hit per `seq1 =`/`seq2 =` header.
    #
    # `hits` keeps the hits with at least one exon, `all_hits` every header.
    # Raises `Bio::ParseError` (format `sim4`) for a report without a
    # header, a malformed `seq1`/`seq2` or exon line, an alignment whose
    # segments do not match the exon list, or exon text whose residue count
    # differs from its positions.
    class Report
      getter hits : Slice(Hit)
      getter all_hits : Slice(Hit)
      getter seq1 : SeqDesc

      private EXON        = /\A(\d+)-(\d+)\s*\((\d+)-(\d+)\)\s*([\d.]+)%\s*([-<>=]*)\s*\z/
      private INTRON_MARK = /([<>]+\.+[<>]+)/

      def initialize(input : String | IO)
        text = ReportText.read(input, "sim4")
        text.skip_blank
        raise ParseError.new("Empty sim4 report", format: "sim4") if text.eof?
        hits = [] of Hit
        while !text.eof?
          start = text.index
          finish = text.find(start + 1, &.starts_with?("seq1 = ")) || text.size
          hits << parse_hit(text, start, finish)
          text.index = finish
          text.skip_blank
        end
        @all_hits = Bio.read_only(hits)
        @hits = Bio.read_only(hits.reject(&.exons.empty?))
        @seq1 = hits.first.seq1
      end

      # Reads the report at *path*.
      def self.open(path : Path | String) : self
        File.open(path, "rb") { |file| new(file) }
      end

      def query_id : String
        @seq1.entry_id
      end

      def query_def : String
        @seq1.definition
      end

      def query_len : Int64
        @seq1.len
      end

      def num_hits : Int32
        @hits.size
      end

      def each_hit(& : Hit ->) : Nil
        @hits.each { |hit| yield hit }
      end

      # Paragraphs (runs of non-blank lines) of lines *start*...*finish*,
      # each as `{first line index, lines}`.
      private def paragraphs(text : ReportText, start : Int32, finish : Int32) : Array({Int32, Array(String)})
        result = [] of {Int32, Array(String)}
        current = nil.as(Array(String)?)
        (start...finish).each do |index|
          line = text.lines[index]
          if line.blank?
            current = nil
          elsif lines = current
            lines << line
          else
            current = [line]
            result << {index, current}
          end
        end
        result
      end

      private def parse_hit(text : ReportText, start : Int32, finish : Int32) : Hit
        parts = paragraphs(text, start, finish)
        at, header = parts.shift
        unless header.size == 2 && header[0].starts_with?("seq1 = ") && header[1].starts_with?("seq2 = ")
          raise text.error("Expected the seq1 = and seq2 = lines", at)
        end
        deflines = [] of String
        if (part = parts.first?) && part[1][0].starts_with?('>')
          deflines = parts.shift[1]
        end
        seq1 = SeqDesc.parse(header[0], deflines[0]?) || raise text.error("Invalid seq1 line #{header[0].inspect}", at)
        seq2 = SeqDesc.parse(header[1], deflines[1]?) || raise text.error("Invalid seq2 line #{header[1].inspect}", at + 1)
        complement = false
        if (part = parts.first?) && part[1][0].strip == "(complement)"
          complement = true
          part[1].shift
          parts.shift if part[1].empty?
        end
        exon_lines = [] of {Int32, String}
        if (part = parts.first?) && part[1][0].matches?(EXON)
          at, lines = parts.shift
          lines.each_with_index do |line, offset|
            raise text.error("Invalid exon line #{line.inspect}", at + offset) unless line.matches?(EXON)
            exon_lines << {at + offset, line}
          end
        end
        align = parse_align(text, parts)
        Hit.new(seq1, seq2, complement, segment_pairs(text, exon_lines, align, at), align)
      end

      # The alignment paragraphs, split into segments at the intron marks,
      # with `{"", "", ""}` between blocks that restart at ruler 0.
      private def parse_align(text : ReportText, parts : Array({Int32, Array(String)})) : Array({String, String, String})
        blocks = [] of {String::Builder, String::Builder, String::Builder}
        parts.each do |(at, lines)|
          unless lines.size == 4 && lines[0].matches?(/\A\s*\d+(?:\s|\z)/)
            raise text.error("Expected an alignment block: a ruler and three rows", at)
          end
          row = lines[1].match(/\A(\s*\d+\s)/) || raise text.error("Alignment row without a position", at + 1)
          column = row[1].size
          unless lines[3].matches?(/\A\s*\d+\s/)
            raise text.error("Alignment row without a position", at + 3)
          end
          width = {lines[1].size, lines[2].size, lines[3].size}.max - column
          blocks << {String::Builder.new, String::Builder.new, String::Builder.new} if blocks.empty? || lines[0][/\A\s*(\d+)/, 1] == "0"
          seq1, mid, seq2 = blocks.last
          seq1 << slice(lines[1], column, width)
          mid << slice(lines[2], column, width)
          seq2 << slice(lines[3], column, width)
        end
        result = [] of {String, String, String}
        blocks.each do |(builder1, builder_mid, builder2)|
          seq1, mid, seq2 = builder1.to_s.rstrip, builder_mid.to_s, builder2.to_s
          length = {seq1.size, seq2.rstrip.size, mid.rstrip.size}.max
          seq1, mid, seq2 = seq1.ljust(length)[0, length], mid.ljust(length)[0, length], seq2.ljust(length)[0, length]
          result << {"", "", ""} unless result.empty?
          offset = 0
          mid.split(INTRON_MARK).each do |piece|
            next if piece.empty?
            result << {seq1[offset, piece.size], piece, seq2[offset, piece.size]}
            offset += piece.size
          end
        end
        result
      end

      private def slice(line : String, column : Int32, width : Int32) : String
        (line[column, width]? || "").ljust(width)
      end

      private def segment_pairs(text : ReportText, exon_lines : Array({Int32, String}),
                                align : Array({String, String, String}), at : Int32) : Array(SegmentPair)
        unless align.empty? || align.size == 2 * exon_lines.size - 1
          raise text.error("The alignment has #{align.size} segments; #{exon_lines.size} exons need #{2 * exon_lines.size - 1}", at)
        end
        pairs = [] of SegmentPair
        # The end positions of the previous exon.
        previous = nil.as({Int64, Int64}?)
        exon_lines.each_with_index do |(index, line), number|
          match = line.match!(EXON)
          q_from, q_to, h_from, h_to = match[1].to_i64, match[2].to_i64, match[3].to_i64, match[4].to_i64
          seq1, mid, seq2 = align[2 * number]? || {"", "", ""}
          unless align.empty?
            residues1 = seq1.count { |char| !char.whitespace? }
            residues2 = seq2.count { |char| !char.whitespace? }
            unless residues1 == q_to - q_from + 1 && residues2 == h_to - h_from + 1
              raise text.error("Exon #{number + 1} aligns #{residues1} and #{residues2} residues, not #{q_to - q_from + 1} and #{h_to - h_from + 1}", index)
            end
          end
          exon = SegmentPair.new(SegmentPair::Kind::Exon, Segment.new(q_from, q_to, seq1), Segment.new(h_from, h_to, seq2),
            mid, text.float(match[5], "percent identity", index), match[6])
          if (prev = previous) && !align.empty?
            i1, imid, i2 = align[2 * number - 1]
            gap1 = {prev[0] + 1, q_from - 1}
            gap2 = {prev[1] + 1, h_from - 1}
            side1, side2 = if imid.strip.empty?
                             {gap1, gap2}
                           elsif i2.strip.empty?
                             {gap1, {nil, nil}}
                           else
                             { {nil, nil}, gap2 }
                           end
            pairs << SegmentPair.new(SegmentPair::Kind::Intron, Segment.new(side1[0], side1[1], i1),
              Segment.new(side2[0], side2[1], i2), imid)
          end
          pairs << exon
          previous = {q_to, h_to}
        end
        pairs
      end
    end

    # Runs sim4 on a cDNA and a genomic sequence file and parses the report.
    #
    # ```
    # Bio::Sim4::Runner.new("genome.fa", options: ["A=4"]).query_by_filename("mrna.fa").hits
    # Bio::Sim4::Runner.new("genome.fa").command("mrna.fa") # => ["sim4", "mrna.fa", "genome.fa"]
    # ```
    #
    # The command is `sim4 <seq1> <database>` and the caller's options in
    # sim4's `X=value` form, as an argument array. `query` writes a
    # `Bio::Sequence` to a temporary FASTA file first. Failures raise as
    # `Bio::Command` describes; output that does not parse raises
    # `Bio::ParseError`.
    class Runner
      getter database : String
      getter options : Array(String)
      getter executable : String
      getter env : Process::Env
      getter timeout : Time::Span?

      def initialize(@database : String, *, options : Enumerable(String) = [] of String, executable : String? = nil,
                     @env : Process::Env = nil, @timeout : Time::Span? = nil)
        Runner.check_path(@database)
        @options = options.to_a
        if bad = @options.find { |option| !option.matches?(/\A[A-Za-z]=\S*\z/) }
          raise ArgumentError.new("Invalid sim4 option #{bad.inspect}; expected X=value")
        end
        @executable = executable || "sim4"
      end

      def command(seq1 : String) : Array(String)
        [@executable, seq1, @database] + @options
      end

      def query_by_filename(path : Path | String) : Report
        Runner.check_path(path.to_s)
        Report.new(Command.run(command(path.to_s), env: @env, timeout: @timeout).stdout)
      end

      def query(sequence : Bio::Sequence) : Report
        dir = File.tempname("bio-sim4")
        Dir.mkdir(dir, 0o700)
        begin
          path = File.join(dir, "seq1.fa")
          File.write(path, sequence.output(:fasta))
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
