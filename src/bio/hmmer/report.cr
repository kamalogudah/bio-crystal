require "../errors"
require "../coordinates"
require "../read_only"
require "../io/report_text"

module Bio::HMMER
  # One domain of a hit: a row of the `Parsed for domains` table and, when
  # the report shows it, its alignment.
  #
  # ## Coordinates
  #
  # `seq_from`/`seq_to` and `hmm_from`/`hmm_to` are HMMER's one-based,
  # inclusive positions on the sequence and on the model. `seq_span` and
  # `hmm_span` give them as zero-based, half-open `Bio::Span`s. `seq_ends`
  # and `hmm_ends` are the two-character end codes as printed: `[` or `]`
  # where the domain reaches that end of the sequence or model, `.` where it
  # does not (`..`, `[.`, `.]`, `[]`).
  #
  # ## Alignment
  #
  # `hmmseq` is the model consensus row without HMMER's `*->` and `<-*`
  # end marks, `midline` the match line (padded with spaces to the
  # alignment's width), and `flatseq` the sequence row, column for column.
  # `csline` and `rfline` are the `CS` and `RF` annotation rows, `nil` when
  # the model has none. All five are `nil` when the report shows no
  # alignment for the domain (`hmmpfam -A 0`, or a domain past the
  # alignment limit).
  class Hsp
    # The model (hmmpfam) or sequence (hmmsearch) the domain belongs to.
    getter target_name : String
    # Position among the domains of this target, from 1 (`1` of `1/4`).
    getter domain_index : Int32
    # Domains of this target (`4` of `1/4`).
    getter domain_count : Int32
    getter seq_from : Int64
    getter seq_to : Int64
    getter seq_ends : String
    getter hmm_from : Int64
    getter hmm_to : Int64
    getter hmm_ends : String
    getter score : Float64
    getter evalue : Float64
    getter hmmseq : String?
    getter midline : String?
    getter flatseq : String?
    getter csline : String?
    getter rfline : String?

    # :nodoc:
    def initialize(@target_name, @domain_index, @domain_count, @seq_from, @seq_to, @seq_ends, @hmm_from, @hmm_to,
                   @hmm_ends, @score, @evalue, @hmmseq = nil, @midline = nil, @flatseq = nil, @csline = nil,
                   @rfline = nil)
    end

    # The domain as HMMER writes it, `"1/4"`.
    def domain : String
      "#{@domain_index}/#{@domain_count}"
    end

    # Same as `score`: HMMER 2 scores are in bits.
    def bit_score : Float64
      @score
    end

    def seq_span : Bio::Span
      Bio::Span.from_one_based(@seq_from, @seq_to)
    end

    def hmm_span : Bio::Span
      Bio::Span.from_one_based(@hmm_from, @hmm_to)
    end

    # The query and target rows in BLAST terms: for hmmpfam the query is
    # the sequence and the target the model; for hmmsearch the other way
    # round. See `Report#query_is_model?`.
    def_equals_and_hash @target_name, @domain_index, @domain_count, @seq_from, @seq_to, @hmm_from, @hmm_to,
      @score, @evalue
  end

  # One model (hmmpfam) or sequence (hmmsearch) of the per-target score
  # table, with its domains in report order.
  class Hit
    # The model or sequence name (Pfam accession or name for hmmpfam).
    getter name : String
    # The description column, `nil` when it is empty.
    getter description : String?
    # The total score over all domains, in bits.
    getter score : Float64
    getter evalue : Float64
    # Domains HMMER counted for this target (column `N`). `hsps` holds the
    # ones in the domain table, which can be fewer when a threshold cut
    # some.
    getter domain_count : Int32
    getter hsps : Slice(Hsp)

    # :nodoc:
    def initialize(@name, @description, @score, @evalue, @domain_count, hsps : Enumerable(Hsp))
      @hsps = Bio.read_only(hsps)
    end

    def bit_score : Float64
      @score
    end

    # BioRuby's `hit_id`, `accession`, `target_id`, and `entry_id`.
    def hit_id : String
      @name
    end

    # BioRuby's `definition` and `description`.
    def definition : String?
      @description
    end

    def each(& : Hsp ->) : Nil
      @hsps.each { |hsp| yield hsp }
    end
  end

  # Thresholds and memory of one `tophits_s report` (hmmsearch).
  record TopHits, total_hits : Int32, satisfying_e_cutoff : Int32, total_memory : String

  # The results of one query of a HMMER 2 `hmmpfam` or `hmmsearch` run.
  #
  # ```
  # report = Bio::HMMER.reports(File.read("hmmpfam.out")).first
  # report.program    # => "hmmpfam"
  # report.query_name # => "104K_THEPA"
  # hit = report.hits.first
  # {hit.name, hit.score, hit.evalue} # => {"PF04385.4", 259.3, 6.6e-75}
  # hsp = hit.hsps.first
  # {hsp.seq_from, hsp.seq_to, hsp.domain} # => {36, 111, "1/4"}
  # ```
  #
  # The report keeps the program header (`program_name`, `version`,
  # `copyright`, `license`) and the parameter lines between the dashed rules
  # as written (`parameters`, a `Hash` in report order, values as text). The
  # query block gives `query_name`, `accession`, and `description`; HMMER's
  # `[none]` reads as `nil`. Hits come from the per-target score table, in
  # its order, each with its rows of the domain table; alignments are matched
  # to domains by target name and domain number.
  #
  # Only hmmsearch prints `histogram` (as text), `statistical_detail` (the
  # EVD fit), `total_seq_searched`, and the two `TopHits` summaries; they
  # are `nil` in hmmpfam reports, and in hmmsearch reports that leave them
  # out.
  #
  # HMMER 3 reports (`hmmscan`, `hmmsearch` 3.x) are a different layout and
  # raise `Bio::ParseError`; use `--tblout`/`--domtblout` tables for them.
  class Report
    # The program, `"hmmpfam"` or `"hmmsearch"`.
    getter program : String
    # The first header line, as `"hmmpfam - search one or more sequences against HMM database"`.
    getter program_name : String
    # As `"HMMER 2.3.2 (Oct 2003)"`.
    getter version : String?
    getter copyright : String?
    getter license : String?
    # The `key: value` lines between the dashed rules, in order.
    getter parameters : Hash(String, String)
    # The `Query sequence:` (hmmpfam) or `Query HMM:` (hmmsearch).
    getter query_name : String
    getter accession : String?
    getter description : String?
    getter hits : Slice(Hit)
    getter histogram : String?
    # The `% Statistical details` values by name, such as `"mu"` and
    # `"lambda"`.
    getter statistical_detail : Hash(String, Float64)?
    getter total_seq_searched : Int32?
    getter whole_seq_top_hits : TopHits?
    getter domain_top_hits : TopHits?

    # :nodoc:
    def initialize(*, @program, @program_name, @version, @copyright, @license, @parameters, @query_name, @accession,
                   @description, hits : Enumerable(Hit), @histogram = nil, @statistical_detail = nil,
                   @total_seq_searched = nil, @whole_seq_top_hits = nil, @domain_top_hits = nil)
      @hits = Bio.read_only(hits)
    end

    # Returns `true` for hmmsearch, whose query is a model and whose hits
    # are sequences; `false` for hmmpfam.
    def query_is_model? : Bool
      @program == "hmmsearch"
    end

    # Every domain of every hit, in hit order.
    def hsps : Array(Hsp)
      @hits.flat_map(&.hsps.to_a)
    end

    def each_hit(& : Hit ->) : Nil
      @hits.each { |hit| yield hit }
    end
  end

  # :nodoc:
  #
  # Parses HMMER 2 text into reports.
  class Parser
    private RULE      = /\A(?:- )+-?\s*\z/
    private DASHES    = /\A-+(?:\s+-+)*\s*\z/
    private PROGRAMS  = {"hmmpfam", "hmmsearch"}
    private DOMAIN_RE = /\A(\S+)\s+(\d+)\/(\d+)\s+(\d+)\s+(\d+)\s+(\S\S)\s+(\d+)\s+(\d+)\s+(\S\S)\s+(\S+)\s+(\S+)\s*\z/
    private ALIGN_HDR = /\A(\S+): domain (\d+) of (\d+), from (\d+) to (\d+): score (\S+), E = (\S+)\s*\z/

    private record Header, program : String, program_name : String, version : String?, copyright : String?,
      license : String?, parameters : Hash(String, String)

    private record Alignment, hmmseq : String, midline : String, flatseq : String, csline : String?,
      rfline : String?

    @text : ReportText

    def initialize(input : String | IO)
      @text = ReportText.read(input, "HMMER")
    end

    def reports : Array(Report)
      @text.skip_blank
      raise @text.error("Empty HMMER report", 0) if @text.eof?
      header = read_header
      reports = [] of Report
      loop do
        @text.skip_blank
        break if @text.eof?
        if (line = @text.peek) && PROGRAMS.any? { |name| line.starts_with?("#{name} -") }
          header = read_header
          next
        end
        reports << read_query(header)
      end
      raise @text.error("HMMER report without a query", @text.size - 1) if reports.empty?
      reports
    end

    private def read_header : Header
      first = @text.gets || raise @text.error("Input ends before the program header", @text.size - 1)
      program = first.split(" - ", 2).first.strip
      unless PROGRAMS.includes?(program)
        raise @text.error("Expected a HMMER 2 hmmpfam or hmmsearch header, not #{first.inspect}")
      end
      lines = [] of String
      while (line = @text.peek) && !RULE.matches?(line)
        @text.gets
        lines << line
      end
      raise @text.error("Header without its dashed rule") unless @text.gets
      version = lines[0]?
      if version && !version.starts_with?("HMMER 2")
        raise @text.error("Not a HMMER 2 report: #{version.inspect}", @text.index - 1 - lines.size + 0)
      end
      parameters = {} of String => String
      while (line = @text.gets) && !RULE.matches?(line)
        next if line.blank?
        key, colon, value = line.partition(':')
        raise @text.error("Expected a 'name: value' parameter line") if colon.empty?
        parameters[key.strip] = value.strip
      end
      raise @text.error("Input ends inside the parameter block", @text.size - 1) unless line
      Header.new(program, first.strip, version.try(&.strip), lines[1]?.try(&.strip), lines[2]?.try(&.strip), parameters)
    end

    private def read_query(header : Header) : Report
      label = header.program == "hmmpfam" ? "Query sequence" : "Query HMM"
      line = @text.gets || raise @text.error("Input ends before #{label}:", @text.size - 1)
      unless line.starts_with?("#{label}:")
        raise @text.error("Expected #{label}:, not #{line.inspect}")
      end
      query = line.partition(':')[2].strip
      raise @text.error("#{label} without a name") if query.empty?
      fields = {} of String => String
      while (line = @text.peek) && !line.blank?
        @text.gets
        key, colon, value = line.partition(':')
        fields[key.strip] = value.strip unless colon.empty?
      end
      hits = [] of {String, String?, Float64, Float64, Int32}
      domains = [] of Hsp
      alignments = {} of {String, Int32} => Alignment
      histogram = nil
      detail = nil
      searched = nil
      whole = nil
      domain_tops = nil
      while line = @text.gets
        break if line.starts_with?("//")
        case line
        when .starts_with?("Scores for ")
          hits = read_hit_table(query)
        when .starts_with?("Parsed for domains:")
          domains = read_domain_table(query)
        when .starts_with?("Alignments of top-scoring domains:")
          alignments = read_alignments(query)
        when .starts_with?("Histogram of all scores:")
          histogram = read_histogram
        when .starts_with?("% Statistical details")
          detail = read_detail(query)
        when /\ATotal sequences searched:\s*(\S+)/
          searched = @text.int($1, "sequence count")
        when .starts_with?("Whole sequence top hits:")
          whole = read_top_hits(query)
        when .starts_with?("Domain top hits:")
          domain_tops = read_top_hits(query)
        when .blank?, .starts_with?("  [")
        else
          if PROGRAMS.any? { |name| line.starts_with?("#{name} -") }
            @text.index -= 1
            break
          end
        end
      end
      Report.new(program: header.program, program_name: header.program_name, version: header.version,
        copyright: header.copyright, license: header.license, parameters: header.parameters, query_name: query,
        accession: none(fields["Accession"]?), description: none(fields["Description"]?),
        hits: build_hits(hits, domains, alignments, query), histogram: histogram, statistical_detail: detail,
        total_seq_searched: searched, whole_seq_top_hits: whole, domain_top_hits: domain_tops)
    end

    private def none(value : String?) : String?
      value.nil? || value.empty? || value == "[none]" ? nil : value
    end

    # Skips the column titles and dashes of a table.
    private def table_body(query : String) : Nil
      2.times do
        line = @text.gets || raise @text.error("Input ends inside a table header", @text.size - 1, query)
        if line.blank?
          raise @text.error("Table without its column header", entry_id: query)
        end
      end
      unless DASHES.matches?(@text.lines[@text.index - 1])
        raise @text.error("Expected the dashed line under the column titles", entry_id: query)
      end
    end

    private def read_hit_table(query : String) : Array({String, String?, Float64, Float64, Int32})
      table_body(query)
      rows = [] of {String, String?, Float64, Float64, Int32}
      while (line = @text.peek) && !line.blank?
        @text.gets
        next if line.strip == "[no hits above thresholds]"
        words = line.split
        raise @text.error("Expected name, description, score, E-value, and N", entry_id: query) if words.size < 4
        description = words[1...-3].join(" ")
        rows << {words[0], description.empty? ? nil : description, @text.float(words[-3], "score"),
                 @text.float(words[-2], "E-value"), @text.int(words[-1], "domain count")}
      end
      rows
    end

    private def read_domain_table(query : String) : Array(Hsp)
      table_body(query)
      rows = [] of Hsp
      while (line = @text.peek) && !line.blank?
        @text.gets
        next if line.strip == "[no hits above thresholds]"
        match = line.match(DOMAIN_RE) ||
                raise @text.error("Expected a domain row: name, i/n, seq-f, seq-t, ends, hmm-f, hmm-t, ends, score, E-value", entry_id: query)
        index, count = match[2].to_i, match[3].to_i
        raise @text.error("Domain #{index}/#{count} out of range", entry_id: query) unless 1 <= index <= count
        seq_from, seq_to, hmm_from, hmm_to = match[4].to_i64, match[5].to_i64, match[7].to_i64, match[8].to_i64
        raise @text.error("Sequence positions #{seq_from}-#{seq_to} out of order", entry_id: query) unless 1 <= seq_from <= seq_to
        raise @text.error("Model positions #{hmm_from}-#{hmm_to} out of order", entry_id: query) unless 1 <= hmm_from <= hmm_to
        rows << Hsp.new(match[1], index, count, seq_from, seq_to, match[6], hmm_from, hmm_to, match[9],
          @text.float(match[10], "score"), @text.float(match[11], "E-value"))
      end
      rows
    end

    private def read_alignments(query : String) : Hash({String, Int32}, Alignment)
      alignments = {} of {String, Int32} => Alignment
      @text.skip_blank
      while (line = @text.peek) && (match = line.match(ALIGN_HDR))
        @text.gets
        key = {match[1], match[2].to_i}
        raise @text.error("Second alignment of #{match[1]} domain #{match[2]}", entry_id: query) if alignments.has_key?(key)
        alignments[key] = read_alignment(query)
        @text.skip_blank
      end
      if (line = @text.peek) && line.strip == "[no hits above thresholds]"
        @text.gets
      end
      alignments
    end

    private SEQ_ROW = /\A\s*(\S+)\s+(\d+|-)\s+(\S+)\s+(\d+|-)\s*\z/

    # The blocks of one domain alignment, up to the next header or section.
    # A block is any `CS` and `RF` rows, the model row, the match row
    # (which is blank where nothing matches), and the sequence row.
    private def read_alignment(query : String) : Alignment
      hmm, mid, seq = String::Builder.new, String::Builder.new, String::Builder.new
      cs = nil.as(String::Builder?)
      rf = nil.as(String::Builder?)
      blocks = 0
      loop do
        @text.skip_blank
        line = @text.peek
        break if line.nil? || line.matches?(ALIGN_HDR) || section?(line)
        block = [] of String
        until (line = @text.gets).nil? || (block.size >= 2 && line.matches?(SEQ_ROW))
          block << line
        end
        raise @text.error("Alignment block without a sequence row", @text.size - 1, query) unless line
        raise @text.error("Alignment block needs a model and a match row before the sequence row", entry_id: query) if block.size < 2
        blocks += 1
        row = line.match!(SEQ_ROW)
        column, width = row.begin(3), row[3].size
        model = block[-2]
        if blocks == 1
          unless model[column - 3, 3]? == "*->"
            raise @text.error("First model row does not start with *->", entry_id: query)
          end
        end
        hmm << slice(model, column, width)
        mid << slice(block[-1], column, width)
        seq << row[3]
        block[0...-2].each do |extra|
          case extra.strip.split(limit: 2).first?
          when "CS" then (cs ||= String::Builder.new) << slice(extra, column, width)
          when "RF" then (rf ||= String::Builder.new) << slice(extra, column, width)
          else           raise @text.error("Unexpected line in an alignment block: #{extra.strip.inspect}", entry_id: query)
          end
        end
      end
      raise @text.error("Domain alignment without blocks", entry_id: query) if blocks == 0
      Alignment.new(hmm.to_s, mid.to_s, seq.to_s, cs.try(&.to_s), rf.try(&.to_s))
    end

    private def slice(line : String, column : Int32, width : Int32) : String
      return " " * width if column >= line.size
      (line[column, width]? || "").ljust(width)
    end

    private def section?(line : String) : Bool
      line.starts_with?("Histogram of") || line.starts_with?("//") || line.starts_with?("% Statistical") ||
        line.starts_with?("Total sequences") || line.starts_with?("\t[no hits")
    end

    private def read_histogram : String
      lines = [] of String
      while (line = @text.peek) && !line.blank?
        @text.gets
        lines << line.rstrip
      end
      lines.join('\n')
    end

    private def read_detail(query : String) : Hash(String, Float64)
      detail = {} of String => Float64
      while (line = @text.peek) && !line.blank?
        @text.gets
        key, colon, value = line.partition('=')
        raise @text.error("Expected 'name = value'", entry_id: query) if colon.empty?
        detail[key.strip] = @text.float(value, key.strip)
      end
      detail
    end

    private def read_top_hits(query : String) : TopHits
      fields = {} of String => String
      while (line = @text.peek) && !line.blank?
        @text.gets
        key, colon, value = line.partition(':')
        fields[key.strip] = value.strip unless colon.empty? || value.blank?
      end
      total = fields["Total hits"]? || raise @text.error("Top hits report without Total hits", entry_id: query)
      cutoff = fields["Satisfying E cutoff"]? || raise @text.error("Top hits report without Satisfying E cutoff", entry_id: query)
      memory = fields["Total memory"]? || raise @text.error("Top hits report without Total memory", entry_id: query)
      TopHits.new(@text.int(total, "hit count"), @text.int(cutoff, "hit count"), memory)
    end

    private def build_hits(rows, domains : Array(Hsp), alignments : Hash({String, Int32}, Alignment),
                           query : String) : Array(Hit)
      names = rows.map(&.[0])
      domains.each do |domain|
        unless names.includes?(domain.target_name)
          raise @text.error("Domain of #{domain.target_name}, which the score table does not list", entry_id: query)
        end
      end
      alignments.each_key do |(name, index)|
        unless domains.any? { |domain| domain.target_name == name && domain.domain_index == index }
          raise @text.error("Alignment of #{name} domain #{index}, which the domain table does not list", entry_id: query)
        end
      end
      rows.map do |(name, description, score, evalue, count)|
        hsps = domains.select { |domain| domain.target_name == name }.map do |domain|
          if alignment = alignments[{name, domain.domain_index}]?
            Hsp.new(domain.target_name, domain.domain_index, domain.domain_count, domain.seq_from, domain.seq_to,
              domain.seq_ends, domain.hmm_from, domain.hmm_to, domain.hmm_ends, domain.score, domain.evalue,
              alignment.hmmseq, alignment.midline, alignment.flatseq, alignment.csline, alignment.rfline)
          else
            domain
          end
        end
        Hit.new(name, description, score, evalue, count, hsps)
      end
    end
  end
end
