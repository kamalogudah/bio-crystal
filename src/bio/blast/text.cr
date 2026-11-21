require "./reader"

module Bio::Blast
  # Reads pairwise text BLAST reports: BLAST+ `-outfmt 0` and legacy
  # `blastall -m 0`.
  #
  # ```
  # Bio::Blast::TextReader.open("hits.txt") do |reader|
  #   reader.each do |report|
  #     report.hits.each do |hit|
  #       hit.hsps.each { |hsp| puts "#{hit.hit_id}\t#{hsp.query_span.to_range}\t#{hsp.evalue}" }
  #     end
  #   end
  # end
  # ```
  #
  # Each `Query=` starts a report. BLAST+ prints the program, references, and
  # database once, before the first query, and they apply to every report
  # after them; legacy `blastall` repeats them for each query. PSI-BLAST
  # rounds (`Results from round 2` and up) become further iterations of the
  # same report, and `Search has CONVERGED!` marks the last one converged.
  #
  # What a report takes from the text:
  #
  # * the program line (`program` `"BLASTP"`, `version` `"BLASTP 2.16.0+"`),
  #   the first `Reference:` paragraph without that label and with its line
  #   breaks and runs of spaces collapsed, and the database name;
  # * `query_def` (the `Query=` lines joined) and `query_len`; text reports
  #   have no query identifier, so `query_id` is `nil`;
  # * one hit per line of the `Sequences producing significant alignments`
  #   summary, in order, each with the alignments shown for it. `hit_id` is
  #   the first word of the `>` definition (or summary line) and
  #   `definition` the whole line. A hit whose alignments are not shown has
  #   no HSPs and the summary's (truncated) definition, bit score, and E-value;
  # * per HSP: bit score, raw score, E-value, identities, positives, gaps,
  #   `Strand` (`Plus` is `1`, `Minus` `-1`) and `Frame` (the query's, but
  #   the hit's for TBLASTN), the aligned sequences, and their coordinates.
  #   Masked query residues stay as printed (`X`, lower case); the midline is
  #   padded with spaces to the alignment length;
  # * per iteration: `Lambda`, `K`, and `H` (gapped as `kappa`, `lambda`,
  #   `entropy`; ungapped too), effective search space and HSP length, the
  #   database size, and `"No hits found"` as `message`;
  # * the matrix (with BLASTN's match and mismatch scores), gap costs, and
  #   legacy "Number of sequences better than" E-value threshold. BLAST+
  #   prints these once, after the last query, so only the last report of a
  #   BLAST+ run has them; legacy reports each have their own.
  #
  # Lines the reader does not use (search counts, word thresholds, posted
  # dates, `Features in this part of subject sequence`, and so on) are
  # skipped. Everything it does use is checked strictly and raises
  # `Bio::ParseError` (format `BLAST text`, with line, byte, and the query
  # definition as entry): text before the first program line, a hit or
  # summary before `Query=`, a `Query=` without its length, a definition
  # without `Length=`, a malformed `Score`, `Identities`, `Strand`, or
  # `Frame` line, a summary line without a score and E-value, an HSP without
  # alignment rows, and `Query`/`Sbjct` rows that are malformed, unpaired,
  # or of different lengths. Input that ends inside any of these raises too.
  class TextReader < Reader
    private SCORE_LINE = /\A\s*Score\s*=/

    # WU-BLAST's `Plus Strand HSPs:` and `Minus Strand HSPs:` headings.
    private STRAND_GROUP = /\A\s*(?:Plus|Minus)\s+Strand\s+HSPs:/

    private HEADER_KEYWORDS = /\A(?:Query=|Results from round|>|Sequences producing|\s*\*{5} No hits found|Lambda\s|Gapped$|\s*Database:|Search has CONVERGED|CONVERGED!|Effective search space|Matrix:|Gap Penalties:)/

    # A hit's alignments as they are read.
    private class HitDraft
      getter definition : String
      getter hit_id : String
      getter len : Int64
      getter hsps = [] of Hsp

      def initialize(@definition, @len)
        @hit_id = @definition.split(limit: 2).first? || ""
      end
    end

    # The fields of an HSP as they are read.
    private class HspDraft
      property identity : Int32? = nil
      property positive : Int32? = nil
      property gaps : Int32? = nil
      property align_len : Int32? = nil
      property query_frame : Int32? = nil
      property hit_frame : Int32? = nil
      property query_from : Int64? = nil
      property query_to : Int64? = nil
      property hit_from : Int64? = nil
      property hit_to : Int64? = nil
      getter qseq = IO::Memory.new
      getter hseq = IO::Memory.new
      getter midline = IO::Memory.new

      # The four coordinates, once an alignment row has been read.
      def coordinates : {Int64, Int64, Int64, Int64}?
        query_from, query_to, hit_from, hit_to = @query_from, @query_to, @hit_from, @hit_to
        {query_from, query_to, hit_from, hit_to} if query_from && query_to && hit_from && hit_to
      end
    end

    # The values of a `Score` line. `pvalue` and `sum_n` are WU-BLAST's
    # `P =` or `Sum P(N) =`.
    private record ScoreFields, bit_score : Float64, score : Int32, evalue : Float64, pvalue : Float64? = nil,
      sum_n : Int32? = nil

    # One line of the hit summary.
    private record SummaryLine, definition : String, hit_id : String, bit_score : Float64?, evalue : Float64?

    private class IterationDraft
      property num : Int32
      property summary = [] of SummaryLine
      property alignments = [] of HitDraft
      property message : String? = nil
      property? converged = false
      property hsp_len : Int64? = nil
      property eff_space : Float64? = nil
      property ungapped : {Float64, Float64, Float64}? = nil
      property gapped : {Float64, Float64, Float64}? = nil
      property db_num : Int64? = nil
      property db_len : Int64? = nil

      def initialize(@num)
      end

      def empty? : Bool
        @summary.empty? && @alignments.empty? && @message.nil?
      end
    end

    private class ReportDraft
      property query_def : String = ""
      property query_len : Int64? = nil
      getter iterations = [] of IterationDraft
      property matrix : String? = nil
      property sc_match : Int32? = nil
      property sc_mismatch : Int32? = nil
      property gap_open : Float64? = nil
      property gap_extend : Float64? = nil
      property expect : Float64? = nil

      def initialize(num : Int32)
        @iterations << IterationDraft.new(num)
      end

      def iteration : IterationDraft
        @iterations.last
      end
    end

    @lines : Lines
    @done = false
    @draft : ReportDraft? = nil

    # Applies to every report after it until the next program line.
    @program : String? = nil
    @version : String? = nil
    @reference : String? = nil
    @db : String? = nil
    @db_num : Int64? = nil
    @db_len : Int64? = nil

    # Set by `Results from round N` for N > 1: the `Query=` that follows
    # repeats the query instead of starting a report.
    @round_pending = false
    @next_round = 1
    @gapped_stats = false

    # Reports without a program line (legacy `bl2seq`) are allowed.
    @headerless = false

    # Reads *io*, decompressing it if it is gzip (see
    # `Bio::FlatFile.uncompressed`). *max_line_size* caps one line.
    def self.new(io : IO, *, gzip : Bool? = nil, sync_close : Bool = false, max_line_size : Int? = nil) : self
      if max_line_size && max_line_size <= 0
        raise ArgumentError.new("max_line_size must be positive")
      end
      buffer, closer = buffer(io, gzip, sync_close)
      new(buffer, closer, max_line_size.try(&.to_i64))
    end

    # Opens the file at *path*, yields a reader over it, and closes the file
    # when the block returns.
    def self.open(path : Path | String, *, gzip : Bool? = nil, max_line_size : Int? = nil, & : self -> T) : T forall T
      File.open(path, "rb") do |file|
        reader = new(file, gzip: gzip, max_line_size: max_line_size)
        begin
          yield reader
        ensure
          reader.close
        end
      end
    end

    # :nodoc:
    def initialize(input : FlatFile::Buffer, closer : IO?, max_line_size : Int64?)
      super(input, closer)
      @lines = Lines.new(input, max_line_size, format)
    end

    # :nodoc:
    #
    # A reader for reports that start at `Query=` without a program line,
    # as legacy `bl2seq` writes them. *program*, if given, is the program
    # every report names (and decides how a lone `Frame` line is read).
    def self.headerless(io : IO, *, program : String? = nil, gzip : Bool? = nil, sync_close : Bool = false,
                        max_line_size : Int? = nil) : self
      reader = new(io, gzip: gzip, sync_close: sync_close, max_line_size: max_line_size)
      reader.allow_headerless(program)
      reader
    end

    protected def allow_headerless(program : String?) : Nil
      @headerless = true
      @program = program
    end

    def format : Format
      Format::Text
    end

    # Parses and returns the next report, or `Iterator::Stop::INSTANCE` at the
    # end of the input.
    def next : Report | Iterator::Stop
      return stop if @done
      while line = @lines.gets
        report = top_level(line)
        return report if report
      end
      @done = true
      @draft.try { |draft| @draft = nil; build(draft) } || stop
    end

    # Handles one line outside hits and HSPs. Returns a finished report when
    # the line starts the next one.
    private def top_level(line : String) : Report?
      return program_line(line) if PROGRAM_LINE.matches?(line)
      if @program.nil? && !@headerless
        return if line.blank?
        raise @lines.error("Expected a BLAST program line, such as \"BLASTP 2.16.0+\"")
      end
      return query(line) if line.starts_with?("Query=")
      section(line)
      nil
    end

    # A program line starts a new run: the report being read ends, and the
    # header that applies to the reports after it is reset.
    private def program_line(line : String) : Report?
      finished = take_draft
      version = line.strip
      @version = version
      @program = version.split(limit: 2).first
      @reference = @db = nil
      @db_num = @db_len = nil
      @round_pending = false
      @next_round = 1
      finished
    end

    private def section(line : String) : Nil
      case line
      when /\AResults from round\s+(\d+)/
        round($1.to_i)
      when .starts_with?("Reference: ")
        paragraph = read_paragraph(line).lchop("Reference: ")
        @reference ||= paragraph
      when /\ADatabase:\s*(.*)\z/
        database($1)
      when /\A\s+Database:\s*(.*)\z/
        @db ||= $1.strip
      when .starts_with?("Sequences producing significant alignments")
        summary(line)
      when /\A\s*\*{5} No hits found/
        current("No hits found").iteration.message = "No hits found"
        @round_pending = false
      when .starts_with?('>')
        hit(line)
      when /\A(?:Search has )?CONVERGED!/
        current("CONVERGED!").iteration.converged = true
      else
        footer(line)
      end
    end

    # Starts a report at `Query=`, or continues the current one for a
    # PSI-BLAST round already started.
    private def query(line : String) : Report?
      finished = nil
      if @round_pending && (draft = @draft)
        @round_pending = false
      else
        finished = take_draft
        draft = @draft = ReportDraft.new(@next_round)
        @next_round = 1
      end
      parts = [line.lchop("Query=").strip]
      loop do
        text = @lines.gets || raise @lines.error("Input ends before the query length", draft.query_def)
        if text =~ /\A\s*Length\s*=\s*([\d,]+)\s*\z/ || text =~ /\A\s*\(\s*([\d,]+)\s+letters(?:;\s*record\s+[\d,]+)?\)\s*\z/
          draft.query_def = parts.reject(&.empty?).join(" ")
          draft.query_len = Numbers.int64?($1)
          break
        end
        if text.matches?(HEADER_KEYWORDS) || PROGRAM_LINE.matches?(text)
          raise @lines.error("Query definition without a length", parts.join(" "))
        end
        parts << text.strip
      end
      finished
    end

    private def round(num : Int32) : Nil
      draft = @draft
      if num > 1 && draft
        draft.iterations << IterationDraft.new(num)
        @round_pending = true
      elsif draft && draft.iteration.empty? && draft.iterations.size == 1
        # Legacy PSI-BLAST prints round 1 after the query.
        draft.iteration.num = num
      else
        @next_round = num
      end
    end

    # `Database:` before the hits: the name (possibly over several lines) and
    # its size line.
    private def database(name : String) : Nil
      parts = [name.strip]
      while (text = @lines.peek) && !text.blank?
        @lines.gets
        if text =~ /\A\s*([\d,]+) sequences;\s*([\d,]+) total letters/
          @db_num = Numbers.int64?($1)
          @db_len = Numbers.int64?($2)
          break
        end
        parts << text.strip
      end
      @db = parts.reject(&.empty?).join(" ")
    end

    # The rows under `Sequences producing significant alignments`.
    private def summary(header : String) : Nil
      draft = current("Hit summary")
      @round_pending = false
      columns = header.rstrip.ends_with?(" N") ? 3 : 2
      while text = @lines.peek
        stripped = text.strip
        if stripped.empty? || (stripped.starts_with?("Sequences ") && stripped.ends_with?(':'))
          @lines.gets
          next
        end
        break if text.starts_with?('>') || text.matches?(HEADER_KEYWORDS) || PROGRAM_LINE.matches?(text) ||
                 text.starts_with?("  ")
        @lines.gets
        draft.iteration.summary << summary_line(text, columns, draft)
      end
    end

    private def summary_line(text : String, columns : Int32, draft : ReportDraft) : SummaryLine
      words = text.split
      if words.size <= columns
        raise @lines.error("Summary line without a score and E-value: #{text.strip.inspect}", draft.query_def)
      end
      tail = words[-columns, columns]
      bits = Numbers.float?(tail[0])
      evalue = Numbers.float?(tail[1])
      unless bits && evalue
        raise @lines.error("Invalid score or E-value in summary line: #{text.strip.inspect}", draft.query_def)
      end
      SummaryLine.new(words[0...-columns].join(" "), words[0], bits, evalue)
    end

    # A `>` definition, its length, and its HSPs.
    private def hit(line : String) : Nil
      draft = current("Hit")
      @round_pending = false
      parts = [line.lchop('>').strip]
      len = loop do
        text = @lines.gets || raise @lines.error("Input ends before the hit length", draft.query_def)
        if text =~ /\A\s*Length\s*=\s*([\d,]+)\s*\z/
          break Numbers.int64?($1) || raise @lines.error("Invalid length #{$1.inspect}", draft.query_def)
        end
        if text.blank? || text.matches?(SCORE_LINE)
          raise @lines.error("Hit definition without a length", draft.query_def)
        end
        parts << text.strip
      end
      hit = HitDraft.new(parts.reject(&.empty?).join(" "), len)
      draft.iteration.alignments << hit
      while text = @lines.peek
        if text.blank? || text.matches?(STRAND_GROUP)
          @lines.gets
        elsif text.matches?(SCORE_LINE)
          @lines.gets
          hit.hsps << hsp(text, hit.hsps.size + 1, draft)
        else
          break
        end
      end
    end

    # One HSP, from its `Score` line to its last alignment row.
    private def hsp(score_line : String, num : Int32, draft : ReportDraft) : Hsp
      entry = draft.query_def
      values = score(score_line, entry)
      fields = HspDraft.new
      while (text = @lines.peek) && !row?(text, "Query")
        break if text.matches?(SCORE_LINE) || text.starts_with?('>') || text.matches?(HEADER_KEYWORDS)
        @lines.gets
        hsp_header(text, fields, entry)
      end
      while (text = @lines.peek) && row?(text, "Query")
        @lines.gets
        alignment_block(text, fields, entry)
      end
      query_from, query_to, hit_from, hit_to = fields.coordinates || raise @lines.error("HSP without alignment rows", entry)
      Hsp.new(num: num, bit_score: values.bit_score, score: values.score, evalue: values.evalue,
        pvalue: values.pvalue, sum_n: values.sum_n,
        query_from: query_from, query_to: query_to, hit_from: hit_from, hit_to: hit_to,
        query_frame: fields.query_frame, hit_frame: fields.hit_frame, identity: fields.identity,
        positive: fields.positive, gaps: fields.gaps, align_len: fields.align_len || fields.qseq.bytesize,
        qseq: fields.qseq.to_s, hseq: fields.hseq.to_s, midline: fields.midline.to_s)
    end

    # The bit score, raw score, and E-value of a `Score` line.
    private def score(line : String, entry : String) : ScoreFields
      unless line =~ /Score\s*=\s*(\S+)\s+bits\s*\(\s*(\d+)\s*\),\s*Expect(?:\(\d+\))?\s*=\s*([^\s,]+)/
        raise @lines.error("Invalid Score line: #{line.strip.inspect}", entry)
      end
      ScoreFields.new(Numbers.float?($1) || raise(@lines.error("Invalid bit score #{$1.inspect}", entry)),
        Numbers.int32?($2) || raise(@lines.error("Invalid raw score #{$2.inspect}", entry)),
        Numbers.float?($3) || raise(@lines.error("Invalid E-value #{$3.inspect}", entry)))
    end

    # The `Identities`, `Strand`, and `Frame` lines between `Score` and the
    # alignment; others are skipped.
    private def hsp_header(text : String, fields : HspDraft, entry : String) : Nil
      case text
      when /\A\s*Identities\s*=/
        identities(text, fields, entry)
      when /\A\s*Strand\s*=/
        unless text =~ /Strand\s*=\s*(Plus|Minus)\s*\/\s*(Plus|Minus)\s*\z/
          raise @lines.error("Invalid Strand line: #{text.strip.inspect}", entry)
        end
        fields.query_frame = $1 == "Plus" ? 1 : -1
        fields.hit_frame = $2 == "Plus" ? 1 : -1
      when /\A\s*Frame\s*=/
        unless text =~ /Frame\s*=\s*([-+]\d)(?:\s*\/\s*([-+]\d))?\s*\z/
          raise @lines.error("Invalid Frame line: #{text.strip.inspect}", entry)
        end
        if hit_frame = $2?
          fields.query_frame = $1.to_i
          fields.hit_frame = hit_frame.to_i
        elsif @program.try(&.upcase) == "TBLASTN"
          fields.hit_frame = $1.to_i
        else
          fields.query_frame = $1.to_i
        end
      end
    end

    private def identities(text : String, fields : HspDraft, entry : String) : Nil
      unless text =~ /Identities\s*=\s*(\d+)\/(\d+)/
        raise @lines.error("Invalid Identities line: #{text.strip.inspect}", entry)
      end
      fields.identity = $1.to_i
      fields.align_len = $2.to_i
      {"Positives", "Gaps"}.each do |label|
        next unless text.includes?(label)
        unless text =~ /#{label}\s*=\s*(\d+)\/\d+/
          raise @lines.error("Invalid #{label}: #{text.strip.inspect}", entry)
        end
        label == "Gaps" ? (fields.gaps = $1.to_i) : (fields.positive = $1.to_i)
      end
    end

    # A `Query` row, the midline, and the `Sbjct` row, then blank lines.
    private def alignment_block(query_row : String, fields : HspDraft, entry : String) : Nil
      start, sequence, stop, column = alignment_row(query_row, "Query", entry)
      middle = @lines.gets || raise @lines.error("Input ends inside an alignment", entry)
      subject = @lines.gets || raise @lines.error("Input ends inside an alignment", entry)
      unless row?(subject, "Sbjct")
        raise @lines.error("Expected a Sbjct row after the Query row", entry)
      end
      hit_start, hit_sequence, hit_stop, _ = alignment_row(subject, "Sbjct", entry)
      unless hit_sequence.size == sequence.size
        raise @lines.error("Sbjct row has #{hit_sequence.size} columns, Query row #{sequence.size}", entry)
      end
      fields.query_from ||= start
      fields.hit_from ||= hit_start
      fields.query_to = stop
      fields.hit_to = hit_stop
      fields.qseq << sequence
      fields.hseq << hit_sequence
      fields.midline << (middle.size > column ? middle[column..] : "").ljust(sequence.size)[0, sequence.size]
      while (blank = @lines.peek) && blank.blank?
        @lines.gets
      end
    end

    # Returns `true` if *text* starts an alignment row: the label, then a
    # space or (legacy) a colon. `Query=` is not one.
    private def row?(text : String, label : String) : Bool
      text.starts_with?(label) && text.size > label.size && text[label.size].in?(' ', ':')
    end

    # Parses `Query  1    MKV...  60` (or legacy `Query: 1 ...`) and returns
    # the start, sequence, end, and the column where the sequence starts.
    private def alignment_row(text : String, label : String, entry : String) : {Int64, String, Int64, Int32}
      match = text.match(/\A#{label}:?\s+(\d+)\s+(\S+)\s+(\d+)\s*\z/) ||
              raise @lines.error("Invalid #{label} row: #{text.inspect}", entry)
      {match[1].to_i64, match[2], match[3].to_i64, match.begin(2)}
    end

    # The line after `Lambda K H`: the first three numbers.
    private def karlin_altschul : Nil
      draft = @draft
      text = @lines.gets || raise @lines.error("Input ends before the Lambda, K, H values")
      words = text.split.first(3)
      values = words.compact_map { |word| Numbers.float?(word) }
      unless words.size == 3 && values.size == 3
        raise @lines.error("Invalid Lambda, K, H values: #{text.strip.inspect}", draft.try(&.query_def))
      end
      lambda, kappa, entropy = values
      if draft
        if @gapped_stats
          draft.iteration.gapped = {kappa, lambda, entropy}
        else
          draft.iteration.ungapped = {kappa, lambda, entropy}
        end
      end
      @gapped_stats = false
    end

    # Statistics and parameter lines after the hits.
    private def footer(line : String) : Nil
      case line
      when "Gapped"
        @gapped_stats = true
        return
      when /\ALambda\s+K\s+H/
        return karlin_altschul
      end
      draft = @draft || return
      iteration = draft.iteration
      case line
      when /\A\s*Number of letters in database:\s*([\d,]+)/
        iteration.db_len ||= Numbers.int64?($1)
      when /\A\s*Number of sequences in database:\s*([\d,]+)/
        iteration.db_num ||= Numbers.int64?($1)
      when /\ANumber of Sequences:\s*([\d,]+)/
        # Legacy footers; the only database size bl2seq writes.
        iteration.db_num ||= Numbers.int64?($1)
      when /\A[Ll]ength of database:\s*([\d,]+)/
        iteration.db_len ||= Numbers.int64?($1)
      when /\A\s*effective search space used:\s*(\S+)/i
        iteration.eff_space = Numbers.float?($1)
      when /\A\s*effective HSP length:\s*(\d+)/
        iteration.hsp_len = Numbers.int64?($1)
      when /\AMatrix:\s*(.*)\z/
        draft.matrix = $1.strip
        if $1 =~ /blastn matrix:?\s*(-?\d+)\s+(-?\d+)/
          draft.sc_match = $1.to_i
          draft.sc_mismatch = $2.to_i
        end
      when /\AGap Penalties:\s*Existence:\s*([\d.]+),\s*Extension:\s*([\d.]+)/
        draft.gap_open = Numbers.float?($1)
        draft.gap_extend = Numbers.float?($2)
      when /\ANumber of sequences better than\s+(\S+):/
        draft.expect = Numbers.float?($1)
      end
    end

    # A paragraph from *first* to the next blank line, joined with single
    # spaces.
    private def read_paragraph(first : String) : String
      parts = [first]
      while (text = @lines.peek) && !text.blank?
        @lines.gets
        parts << text
      end
      parts.join(" ").split.join(" ")
    end

    # The report that hits, summaries, and messages belong to.
    private def current(what : String) : ReportDraft
      @draft || raise @lines.error("#{what} before Query=")
    end

    private def take_draft : Report?
      @draft.try { |draft| @draft = nil; build(draft) }
    end

    private def build(draft : ReportDraft) : Report
      iterations = draft.iterations.map { |iteration| build_iteration(iteration) }
      parameters = Parameters.new(matrix: draft.matrix, expect: draft.expect, sc_match: draft.sc_match,
        sc_mismatch: draft.sc_mismatch, gap_open: draft.gap_open, gap_extend: draft.gap_extend)
      Report.new(format: format, iterations: iterations, program: @program, version: @version,
        reference: @reference, db: @db, query_def: draft.query_def, query_len: draft.query_len,
        parameters: parameters)
    end

    # Matches summary lines with alignments by identifier, in order.
    private def build_iteration(draft : IterationDraft) : Iteration
      alignments = draft.alignments.dup
      hits = [] of Hit
      draft.summary.each do |line|
        index = alignments.index { |alignment| alignment.hit_id == line.hit_id }
        if index
          alignment = alignments.delete_at(index)
          hits << Hit.new(num: hits.size + 1, hsps: alignment.hsps, hit_id: alignment.hit_id,
            definition: alignment.definition, len: alignment.len,
            bit_score: line.bit_score, evalue: line.evalue)
        else
          hits << Hit.new(num: hits.size + 1, hit_id: line.hit_id, definition: line.definition,
            bit_score: line.bit_score, evalue: line.evalue)
        end
      end
      alignments.each do |alignment|
        hits << Hit.new(num: hits.size + 1, hsps: alignment.hsps, hit_id: alignment.hit_id,
          definition: alignment.definition, len: alignment.len)
      end
      gapped = draft.gapped || draft.ungapped
      ungapped = draft.ungapped
      statistics = Statistics.new(db_num: draft.db_num || @db_num, db_len: draft.db_len || @db_len,
        hsp_len: draft.hsp_len, eff_space: draft.eff_space,
        kappa: gapped.try(&.[0]), lambda: gapped.try(&.[1]), entropy: gapped.try(&.[2]),
        ungapped_kappa: ungapped.try(&.[0]), ungapped_lambda: ungapped.try(&.[1]),
        ungapped_entropy: ungapped.try(&.[2]))
      Iteration.new(num: draft.num, hits: hits, statistics: statistics, message: draft.message,
        converged: draft.converged?)
    end
  end

  register_reader(Format::Text) { |buffer, closer, max_line_size| TextReader.new(buffer, closer, max_line_size) }
end
