require "./reader"

module Bio::Blast
  # Reads tab-separated BLAST reports: BLAST+ `-outfmt 6` and `-outfmt 7`
  # (with `#` comment lines), and legacy `blastall -m 8` and `-m 9`.
  #
  # ```
  # Bio::Blast::TabularReader.open("hits.tsv") do |reader|
  #   reader.each do |report|
  #     report.hits.each { |hit| puts "#{report.query_id}\t#{hit.hit_id}\t#{hit.evalue}" }
  #   end
  # end
  # ```
  #
  # Each row is one HSP. Consecutive rows with the same query make one
  # `Report`, and consecutive rows with the same subject in it one `Hit`.
  # With comments, each `# BLASTN 2.16.0+` block starts a report, so a query
  # without hits still has one (with no hits); without them such a query
  # leaves no trace. PSI-BLAST blocks of the same query with `# Iteration: 2`
  # and up become further iterations of its report, and a
  # `Search has CONVERGED!` line marks the last one converged.
  #
  # The columns are the twelve defaults unless a `# Fields:` comment names
  # others, or *fields* names them, as the `-outfmt "6 qseqid ..."` format
  # specifiers. `FIELDS` lists those the reader knows; other columns are
  # checked for count but not kept. A row needs a query and a subject
  # identifier (`qseqid`, `qaccver`, `qacc`, or `qgi`; `sseqid`, `saccver`,
  # `sacc`, or `sgi`), the four coordinates, `evalue`, and `bitscore`.
  #
  # From comments a report takes `program`, `version`, `db`, and `query_def`
  # (the `# Query:` line). `query_id` is the row's query identifier, or the
  # first word of `# Query:` when there are no rows. Tabular reports give no
  # parameters or statistics.
  #
  # The reader is strict: every malformed line raises `Bio::ParseError`
  # (format `BLAST tabular`, with line, byte, and the query as entry), as
  # does a block whose row count differs from its `# N hits found` line.
  # Blank lines are skipped, and unknown comment lines are ignored.
  class TabularReader < Reader
    # The columns of `-outfmt 6` and `-m 8` when no fields are named.
    DEFAULT_FIELDS = %w[qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore]

    # The format specifiers the reader keeps, with the label BLAST+ writes
    # for each in `# Fields:` comments.
    FIELDS = {
      "qseqid"   => "query id",
      "qgi"      => "query gi",
      "qacc"     => "query acc.",
      "qaccver"  => "query acc.ver",
      "qlen"     => "query length",
      "sseqid"   => "subject id",
      "sgi"      => "subject gi",
      "sacc"     => "subject acc.",
      "saccver"  => "subject acc.ver",
      "slen"     => "subject length",
      "qstart"   => "q. start",
      "qend"     => "q. end",
      "sstart"   => "s. start",
      "send"     => "s. end",
      "qseq"     => "query seq",
      "sseq"     => "subject seq",
      "evalue"   => "evalue",
      "bitscore" => "bit score",
      "score"    => "score",
      "length"   => "alignment length",
      "pident"   => "% identity",
      "nident"   => "identical",
      "mismatch" => "mismatches",
      "positive" => "positives",
      "gapopen"  => "gap opens",
      "gaps"     => "gaps",
      "frames"   => "query/sbjct frames",
      "qframe"   => "query frame",
      "sframe"   => "sbjct frame",
      "stitle"   => "subject title",
      "sstrand"  => "subject strand",
    }

    # Legacy `-m 9` labels that differ from BLAST+'s.
    LEGACY_LABELS = {"gap openings" => "gapopen", "e-value" => "evalue"}

    private SPECIFIERS = FIELDS.to_h { |specifier, label| {label, specifier} }.merge(LEGACY_LABELS)

    private QUERY_IDS   = %w[qseqid qaccver qacc qgi]
    private SUBJECT_IDS = %w[sseqid saccver sacc sgi]
    private REQUIRED    = %w[qstart qend sstart send evalue bitscore]

    # The comment lines of one `-outfmt 7` block.
    private class Block
      property program : String? = nil
      property version : String? = nil
      property query : String? = nil
      property db : String? = nil
      property iteration : Int32? = nil
      property hits_found : Int32? = nil
      property line_number : Int64 = 0
      property byte_offset : Int64 = 0
      property rows = 0
    end

    # A report being built.
    private class Draft
      getter iterations = [] of Iteration
      property hits = [] of Hit
      property hit_rows = [] of {Hsp, Hash(String, String)}
      property iteration_num = 1
      property? converged = false
      property query_id : String?
      property query_def : String?
      property query_len : Int64?
      property block : Block?

      def initialize(@query_id, @query_def, @block)
      end
    end

    # The columns in force, as format specifiers (unknown labels kept as is).
    getter fields : Array(String)

    @lines : Lines
    @draft : Draft? = nil
    @done = false

    # Reads *io*, decompressing it if it is gzip (see
    # `Bio::FlatFile.uncompressed`). *fields* names the columns of reports
    # without `# Fields:` comments (default `DEFAULT_FIELDS`). *max_line_size*
    # caps one line.
    def self.new(io : IO, *, fields : Enumerable(String)? = nil, gzip : Bool? = nil, sync_close : Bool = false,
                 max_line_size : Int? = nil) : self
      if max_line_size && max_line_size <= 0
        raise ArgumentError.new("max_line_size must be positive")
      end
      buffer, closer = buffer(io, gzip, sync_close)
      new(buffer, closer, max_line_size.try(&.to_i64), fields: fields)
    end

    # Opens the file at *path*, yields a reader over it, and closes the file
    # when the block returns.
    def self.open(path : Path | String, *, fields : Enumerable(String)? = nil, gzip : Bool? = nil,
                  max_line_size : Int? = nil, & : self -> T) : T forall T
      File.open(path, "rb") do |file|
        reader = new(file, fields: fields, gzip: gzip, max_line_size: max_line_size)
        begin
          yield reader
        ensure
          reader.close
        end
      end
    end

    # :nodoc:
    def initialize(input : FlatFile::Buffer, closer : IO?, max_line_size : Int64?, *,
                   fields : Enumerable(String)? = nil)
      super(input, closer)
      @lines = Lines.new(input, max_line_size, Format::Tabular)
      @fields = fields ? fields.to_a : DEFAULT_FIELDS.dup
      check_fields(@fields) { |message| raise ArgumentError.new(message) }
    end

    def format : Format
      Format::Tabular
    end

    # Parses and returns the next report, or `Iterator::Stop::INSTANCE` at the
    # end of the input.
    def next : Report | Iterator::Stop
      return stop if @done
      while line = @lines.gets
        next if line.blank?
        if line.starts_with?('#')
          report = comment(line)
        elsif line.strip == "Search has CONVERGED!"
          @draft.try(&.converged=(true))
        else
          report = row(line)
        end
        return report if report
      end
      @done = true
      finish_block
      @draft.try { |draft| @draft = nil; build(draft) } || stop
    end

    private def comment(line : String) : Report?
      text = line.lchop('#').strip
      return start_block(text) if PROGRAM_LINE.matches?(text)
      apply_comment(text, @draft.try(&.block))
      nil
    end

    # Applies one comment line's text to *block*. `# Fields:` applies to the
    # rows that follow whether or not a block is open.
    private def apply_comment(text : String, block : Block?) : Nil
      case text
      when /\AQuery:\s*(.*)\z/
        block.try(&.query = $1)
      when /\ADatabase:\s*(.*)\z/
        block.try(&.db = $1)
      when /\AIteration:\s*(\d+)\z/
        block.try(&.iteration = $1.to_i)
      when /\A(\d+) hits found\z/
        block.try(&.hits_found = $1.to_i)
      when /\AFields:\s*(.*)\z/
        fields = $1.split(',').map { |label| SPECIFIERS[label.strip.downcase]? || label.strip }
        check_fields(fields) { |message| raise @lines.error(message, @draft.try(&.query_id)) }
        @fields = fields
      end
    end

    # Starts the block at a `# PROGRAM version` comment and reads its other
    # comments. Returns the finished report unless the block continues it (a
    # later PSI-BLAST iteration of the same query).
    private def start_block(text : String) : Report?
      finish_block
      block = Block.new
      block.program = text.split(limit: 2).first
      block.version = text
      block.line_number = @lines.line_number
      block.byte_offset = @lines.byte_offset
      while (line = @lines.peek) && line.starts_with?('#') && !PROGRAM_LINE.matches?(line.lchop('#').strip)
        @lines.gets
        apply_comment(line.lchop('#').strip, block)
      end
      draft = @draft
      if draft && (iteration = block.iteration) && iteration > 1 && block.query == draft.query_def
        close_iteration(draft)
        draft.iteration_num = iteration
        draft.block = block
        return
      end
      started = Draft.new(block.query.try(&.split(limit: 2).first?), block.query, block)
      started.iteration_num = block.iteration || 1
      @draft = started
      draft.try { |previous| build(previous) }
    end

    private def row(line : String) : Report?
      columns = line.split('\t')
      draft = @draft
      unless columns.size == @fields.size
        raise @lines.error("Expected #{@fields.size} tab-separated columns, found #{columns.size}", draft.try(&.query_id))
      end
      values = @fields.zip(columns).to_h
      query_id = first_value(values, QUERY_IDS) || raise @lines.error("Row without a query identifier")
      subject_id = first_value(values, SUBJECT_IDS) || raise @lines.error("Row without a subject identifier", query_id)
      finished = nil
      if draft.nil? || (draft.block.nil? && draft.query_id != query_id)
        finished = draft.try { |previous| build(previous) }
        draft = @draft = Draft.new(query_id, nil, nil)
      else
        claim(draft, query_id)
      end
      draft.block.try { |block| block.rows += 1 }
      if (last = draft.hit_rows.last?) && first_value(last[1], SUBJECT_IDS) != subject_id
        close_hit(draft)
      end
      draft.hit_rows << {parse_hsp(values, draft, query_id), values}
      finished
    end

    # Checks that a row of *query_id* belongs in the block of *draft*. The
    # block's first row names its query, which `# Query:` may write
    # differently (a title rather than an accession).
    private def claim(draft : Draft, query_id : String) : Nil
      return if draft.query_id == query_id
      if draft.hit_rows.empty? && draft.hits.empty? && draft.iterations.empty?
        draft.query_id = query_id
      else
        raise @lines.error("Row for query #{query_id} in the block of query #{draft.query_id}", draft.query_id)
      end
    end

    private def parse_hsp(values : Hash(String, String), draft : Draft, entry_id : String) : Hsp
      query_from = int64(values, "qstart", entry_id)
      query_to = int64(values, "qend", entry_id)
      hit_from = int64(values, "sstart", entry_id)
      hit_to = int64(values, "send", entry_id)
      query_frame = int32?(values, "qframe", entry_id)
      hit_frame = int32?(values, "sframe", entry_id)
      if frames = values["frames"]?
        parts = frames.split('/')
        unless parts.size == 2 && (q = Numbers.int32?(parts[0])) && (s = Numbers.int32?(parts[1]))
          raise @lines.error("Invalid frames #{frames.inspect}", entry_id)
        end
        query_frame ||= q
        hit_frame ||= s
      end
      if strand = values["sstrand"]?
        unless strand.in?("plus", "minus", "N/A")
          raise @lines.error("Invalid subject strand #{strand.inspect}", entry_id)
        end
      end
      draft.query_len ||= int64?(values, "qlen", entry_id)
      Hsp.new(num: draft.hit_rows.size + 1,
        bit_score: float(values, "bitscore", entry_id), evalue: float(values, "evalue", entry_id),
        query_from: query_from, query_to: query_to, hit_from: hit_from, hit_to: hit_to,
        score: int32?(values, "score", entry_id), query_frame: query_frame, hit_frame: hit_frame,
        identity: int32?(values, "nident", entry_id), positive: int32?(values, "positive", entry_id),
        gaps: int32?(values, "gaps", entry_id), gap_opens: int32?(values, "gapopen", entry_id),
        mismatch_count: int32?(values, "mismatch", entry_id), align_len: int32?(values, "length", entry_id),
        qseq: values["qseq"]?, hseq: values["sseq"]?,
        percent_identity: float?(values, "pident", entry_id))
    end

    # Turns the rows of the current subject into a `Hit`.
    private def close_hit(draft : Draft) : Nil
      rows = draft.hit_rows
      return if rows.empty?
      values = rows.first[1]
      draft.hits << Hit.new(num: draft.hits.size + 1, hsps: rows.map(&.[0]),
        hit_id: first_value(values, SUBJECT_IDS), accession: values["sacc"]? || values["saccver"]?,
        definition: values["stitle"]?, len: values["slen"]?.try { |text| Numbers.int64?(text) })
      draft.hit_rows = [] of {Hsp, Hash(String, String)}
    end

    private def close_iteration(draft : Draft) : Nil
      close_hit(draft)
      draft.iterations << Iteration.new(num: draft.iteration_num, hits: draft.hits,
        query_id: draft.query_id, query_def: draft.query_def, query_len: draft.query_len,
        converged: draft.converged?)
      draft.hits = [] of Hit
      draft.converged = false
    end

    # Checks the row count of the block that is ending against its
    # `# N hits found` line.
    private def finish_block : Nil
      return unless (draft = @draft) && (block = draft.block) && (expected = block.hits_found)
      return if block.rows == expected
      raise ParseError.new("Block says #{expected} hits found, but has #{block.rows} rows",
        format: Format::Tabular.error_name, line_number: block.line_number,
        byte_offset: block.byte_offset, entry_id: draft.query_id)
    end

    private def build(draft : Draft) : Report
      close_iteration(draft)
      block = draft.block
      Report.new(format: Format::Tabular, iterations: draft.iterations,
        program: block.try(&.program), version: block.try(&.version), db: block.try(&.db),
        query_id: draft.query_id, query_def: draft.query_def, query_len: draft.query_len)
    end

    private def check_fields(fields : Array(String), & : String ->) : Nil
      yield "No columns named" if fields.empty?
      yield "No query identifier column (#{QUERY_IDS.join(", ")})" unless fields.any?(&.in?(QUERY_IDS))
      yield "No subject identifier column (#{SUBJECT_IDS.join(", ")})" unless fields.any?(&.in?(SUBJECT_IDS))
      missing = REQUIRED.reject(&.in?(fields))
      yield "Missing required columns: #{missing.join(", ")}" unless missing.empty?
    end

    private def first_value(values : Hash(String, String), names : Array(String)) : String?
      names.each { |name| values[name]?.try { |value| return value } }
      nil
    end

    private def int64(values, name, entry_id) : Int64
      int64?(values, name, entry_id) || raise @lines.error("Missing #{name}", entry_id)
    end

    private def int64?(values, name, entry_id) : Int64?
      text = values[name]? || return
      Numbers.int64?(text) || raise @lines.error("Invalid #{name} #{text.inspect}", entry_id)
    end

    private def int32?(values, name, entry_id) : Int32?
      text = values[name]? || return
      Numbers.int32?(text) || raise @lines.error("Invalid #{name} #{text.inspect}", entry_id)
    end

    private def float(values, name, entry_id) : Float64
      float?(values, name, entry_id) || raise @lines.error("Missing #{name}", entry_id)
    end

    private def float?(values, name, entry_id) : Float64?
      text = values[name]? || return
      Numbers.float?(text) || raise @lines.error("Invalid #{name} #{text.inspect}", entry_id)
    end
  end

  register_reader(Format::Tabular) { |buffer, closer, max_line_size| TabularReader.new(buffer, closer, max_line_size) }
end
