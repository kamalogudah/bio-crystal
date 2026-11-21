require "./gene_model"
require "./gene_model/text"
require "./gene_model/gtf_like"

module Bio
  # GeneMark gene-prediction output in GTF (`gmhmm.pl`, GeneMark.hmm, and
  # GeneMarkS `--format GTF`).
  #
  # ```
  # text = "ctg1\tGeneMark.hmm\tCDS\t101\t200\t.\t+\t0\tgene_id \"1_g\"; transcript_id \"1_t\";\n" \
  #        "ctg1\tGeneMark.hmm\tCDS\t301\t400\t.\t+\t1\tgene_id \"1_g\"; transcript_id \"1_t\";\n"
  # report = Bio::GeneMark.parse(text)
  # report.transcripts.first.cds_spans.map(&.to_range) # => [100...200, 300...400]
  # ```
  #
  # ## Format
  #
  # GTF rows of nine tab-separated columns (the GTF2.2 layout): sequence,
  # source, feature, start, end, score, strand, frame, attributes.
  # Coordinates are one-based and closed. The attributes are `key "value";`
  # pairs (a value may also be bare); `gene_id` and `transcript_id` are
  # required. `CDS` and `exon` rows build the transcript: its exons are the
  # `exon` rows if there are any, otherwise the `CDS` rows; its CDS spans the
  # `CDS` rows. A `stop_codon` row that lies outside the CDS rows (GTF2.2
  # excludes the stop from `CDS`) is added to the CDS, so the CDS is complete
  # either way; one inside them changes nothing. The frame of the first CDS row
  # in transcription order is the transcript's `phase`. `start_codon` rows
  # and other features are kept in `Report#rows` only. Comment lines and
  # blank lines are skipped.
  #
  # ## Malformed rows
  #
  # | Row | Strict | Lenient |
  # | --- | --- | --- |
  # | Not 9 columns | raises | skipped |
  # | Start/end not positive integers, or start after end | raises | skipped |
  # | Strand not `+`/`-` on a `CDS`, `exon`, or `stop_codon` | raises | skipped |
  # | Frame not `0`, `1`, `2`, `.` (a `CDS` needs one) | raises | read as `.` |
  # | Attribute text that is not `key value;` pairs, or no `gene_id`/`transcript_id` | raises | skipped |
  # | A transcript whose rows overlap, differ in strand, or lie on two sequences | raises | the transcript is skipped |
  #
  # Errors are `Bio::ParseError` (format `"GeneMark"`); lenient mode logs to
  # `Log` source `bio.genemark`. The examples were written to the documented
  # layout; no output of a real GeneMark run is bundled.
  module GeneMark
    struct Row
      getter seqname : String
      getter source : String
      getter feature : String
      getter span : Span
      getter score : Float64?
      getter frame : Int32?
      getter attributes : Hash(String, String)
      getter line_number : Int64

      def initialize(@seqname, @source, @feature, @span, @score, @frame, @attributes, @line_number)
      end

      def gene_id : String
        @attributes["gene_id"]
      end

      def transcript_id : String
        @attributes["transcript_id"]
      end
    end

    class Report
      getter rows : Array(Row)
      getter transcripts : Array(GeneModel::Transcript)

      def initialize(@rows, @transcripts)
      end

      def gene_models : GeneModel::Annotation
        gene_ids = {} of String => String
        @rows.each { |row| gene_ids[row.transcript_id] = row.gene_id }
        GeneModel::Annotation.from_transcripts(@transcripts, gene_ids)
      end
    end

    STRANDED = {"CDS", "exon", "stop_codon"}

    def self.parse(input : String | IO, *, lenient : Bool = false) : Report
      io = input.is_a?(String) ? IO::Memory.new(input) : input
      rows = [] of Row
      GeneModel::Text.each_line(io) do |line, number, offset|
        next if line.starts_with?('#')
        begin
          rows << parse_line(line, number, offset, lenient)
        rescue error : ParseError
          GeneModel::Text.recover(error, lenient, "bio.genemark", "skipping the row")
        end
      end
      groups = {} of String => Array(Row)
      rows.each { |row| (groups["#{row.seqname}\t#{row.transcript_id}"] ||= [] of Row) << row if STRANDED.includes?(row.feature) }
      transcripts = [] of GeneModel::Transcript
      groups.each do |key, list|
        chrom, id = key.split('\t', 2)
        begin
          cds = list.select { |r| r.feature == "CDS" }
          next if cds.empty? && list.none? { |r| r.feature == "exon" }
          if list.map(&.span.strand).uniq!.size > 1
            raise ParseError.new("Transcript #{id} has rows on different strands", format: "GeneMark", entry_id: id)
          end
          transcripts << build(id, chrom, list, cds)
        rescue error : ArgumentError
          GeneModel::Text.recover(ParseError.new(error.message.to_s, format: "GeneMark", entry_id: id), lenient, "bio.genemark", "skipping the transcript")
        rescue error : ParseError
          GeneModel::Text.recover(error, lenient, "bio.genemark", "skipping the transcript")
        end
      end
      Report.new(rows, transcripts)
    end

    private def self.build(id : String, chrom : String, list : Array(Row), cds : Array(Row)) : GeneModel::Transcript
      stop = list.find { |r| r.feature == "stop_codon" }.try(&.span)
      exons = list.select { |r| r.feature == "exon" }
      if exons.empty? || cds.empty?
        return GeneModel::CodingGroup.transcript(id, chrom, cds.map { |r| {r.span, r.frame} }, extra_stop: stop)
      end
      strand = exons.first.span.strand
      bounds_start = cds.min_of(&.span.start)
      bounds_stop = cds.max_of(&.span.stop)
      if stop
        bounds_start = Math.min(bounds_start, stop.start)
        bounds_stop = Math.max(bounds_stop, stop.stop)
      end
      first = strand.reverse? ? cds.max_by(&.span.start) : cds.min_by(&.span.start)
      GeneModel::Transcript.new(id, chrom, strand, exons.map(&.span), cds: Span.new(bounds_start, bounds_stop, strand: strand),
        phase: first.frame || 0)
    end

    private def self.parse_line(line : String, number : Int64, offset : Int64, lenient : Bool) : Row
      fields = line.split('\t')
      unless fields.size == 9
        raise ParseError.new("Expected 9 columns, found #{fields.size}", format: "GeneMark", line_number: number, byte_offset: offset)
      end
      feature = fields[2]
      start = GeneModel::Text.int(fields[3], "Start", "GeneMark", number, offset)
      stop = GeneModel::Text.int(fields[4], "End", "GeneMark", number, offset)
      unless 1 <= start <= stop
        raise ParseError.new("Interval #{start}..#{stop} is not a positive, ordered range", format: "GeneMark", line_number: number, byte_offset: offset)
      end
      strand = STRANDED.includes?(feature) ? GeneModel::Text.strand(fields[6], "GeneMark", number, offset) : (fields[6] == "-" ? Strand::Reverse : Strand::Forward)
      frame = nil
      unless fields[7] == "."
        frame = fields[7].to_i?
        unless frame && 0 <= frame <= 2
          frame = nil
          GeneModel::Text.recover(ParseError.new("Frame #{fields[7].inspect} is not 0, 1, 2, or .", format: "GeneMark", line_number: number, byte_offset: offset), lenient, "bio.genemark", "reading it as .")
        end
      end
      score = fields[5] == "." ? nil : fields[5].to_f?
      attributes = attributes(fields[8], number, offset)
      %w[gene_id transcript_id].each do |key|
        unless attributes.has_key?(key)
          raise ParseError.new("Missing #{key} attribute", format: "GeneMark", line_number: number, byte_offset: offset)
        end
      end
      Row.new(fields[0], fields[1], feature, Span.from_one_based(start, stop, strand: strand), score, frame, attributes, number)
    end

    # Parses `key "value"; key value;` into a hash (later keys win).
    def self.attributes(text : String, number : Int64 = 1_i64, offset : Int64 = 0_i64) : Hash(String, String)
      result = {} of String => String
      text.split(';').each do |part|
        part = part.strip
        next if part.empty?
        match = part.match(/\A([A-Za-z_][\w.-]*)\s+(?:"([^"]*)"|(\S+))\z/)
        unless match
          raise ParseError.new("Malformed attribute #{part.inspect}", format: "GeneMark", line_number: number, byte_offset: offset)
        end
        result[match[1]] = match[2]? || match[3]
      end
      result
    end
  end
end
