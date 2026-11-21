require "./gene_model"
require "./gene_model/text"
require "./gene_model/gtf_like"

module Bio
  # GeneID gene-prediction output in GFF2 (`geneid -G`).
  #
  # ```
  # text = "ctg1\tgeneid_v1.4\tFirst\t101\t200\t5.2\t+\t0\tctg1_1\n" \
  #        "ctg1\tgeneid_v1.4\tTerminal\t301\t400\t3.1\t+\t1\tctg1_1\n"
  # report = Bio::GeneID.parse(text)
  # report.genes.first.id # => "ctg1_1"
  # tx = report.transcripts.first
  # tx.exons.map(&.to_range) # => [100...200, 300...400]
  # tx.phase                 # => 0
  # ```
  #
  # ## Format
  #
  # GFF2 rows of nine columns: sequence, source, feature, start, end, score,
  # strand, frame, group. Columns are split at tabs, or at runs of
  # whitespace when there are no tabs; the group is the rest of the line
  # and its first word is the gene ID. Coordinates are one-based, closed,
  # and become zero-based half-open `Span`s. The features `First`,
  # `Internal`, `Terminal`, and `Single` are coding exons; every other
  # feature (`Promoter`, `Start`, `Stop`, `Acceptor`, `Donor`, ...) is kept
  # as a `Site` record and takes no part in the gene. The frame (`0`, `1`,
  # `2`, or `.`) is read as the GFF phase of the exon: bases to skip to the
  # first full codon. The first exon of each gene in transcription order
  # sets the transcript's `phase`. Lines that start with `#` are comments.
  #
  # ## Malformed rows
  #
  # | Row | Strict | Lenient |
  # | --- | --- | --- |
  # | Fewer than 9 columns | raises | skipped |
  # | Start/end not positive integers, or start after end | raises | skipped |
  # | Strand not `+` or `-` on a coding exon | raises | skipped |
  # | Score that is not a number or `.` | raises | read as no score |
  # | Frame not `0`, `1`, `2`, `.` | raises | read as `.` |
  # | Exons of one gene that overlap, differ in strand, or sit on two sequences | raises | the gene is skipped |
  #
  # Errors are `Bio::ParseError` (format `"GeneID"`); lenient mode logs to
  # `Log` source `bio.geneid`. The fixture-less examples here were written
  # to the documented layout; no output of a real `geneid` run is bundled.
  module GeneID
    EXON_FEATURES = {"First", "Internal", "Terminal", "Single"}

    struct Row
      getter seqname : String
      getter source : String
      getter feature : String
      getter span : Span
      getter score : Float64?
      getter frame : Int32?
      getter group : String
      getter line_number : Int64

      def initialize(@seqname, @source, @feature, @span, @score, @frame, @group, @line_number)
      end

      def exon? : Bool
        EXON_FEATURES.includes?(@feature)
      end

      # The first word of the group: the gene ID.
      def gene_id : String
        @group.split(/\s+/).first? || ""
      end
    end

    class Report
      getter rows : Array(Row)
      getter transcripts : Array(GeneModel::Transcript)
      getter sites : Array(Row)

      def initialize(@rows, @transcripts, @sites)
      end

      def genes : Array(GeneModel::Gene)
        gene_models.genes
      end

      def gene_models : GeneModel::Annotation
        GeneModel::Annotation.from_transcripts(@transcripts)
      end
    end

    def self.parse(input : String | IO, *, lenient : Bool = false) : Report
      io = input.is_a?(String) ? IO::Memory.new(input) : input
      rows = [] of Row
      GeneModel::Text.each_line(io) do |line, number, offset|
        next if line.starts_with?('#')
        begin
          rows << parse_line(line, number, offset, lenient)
        rescue error : ParseError
          GeneModel::Text.recover(error, lenient, "bio.geneid", "skipping the row")
        end
      end
      groups = {} of String => Array(Row)
      rows.select(&.exon?).each { |row| (groups["#{row.seqname}\t#{row.gene_id}"] ||= [] of Row) << row }
      transcripts = [] of GeneModel::Transcript
      groups.each do |key, list|
        begin
          chrom, gene_id = key.split('\t', 2)
          raise ParseError.new("Gene #{gene_id} has exons on different strands", format: "GeneID", entry_id: gene_id) if list.map(&.span.strand).uniq!.size > 1
          transcripts << GeneModel::CodingGroup.transcript(gene_id, chrom, list.map { |r| {r.span, r.frame} })
        rescue error : ArgumentError
          GeneModel::Text.recover(ParseError.new(error.message.to_s, format: "GeneID", entry_id: key.split('\t', 2)[1]), lenient, "bio.geneid", "skipping the gene")
        rescue error : ParseError
          GeneModel::Text.recover(error, lenient, "bio.geneid", "skipping the gene")
        end
      end
      Report.new(rows, transcripts, rows.reject(&.exon?))
    end

    private def self.parse_line(line : String, number : Int64, offset : Int64, lenient : Bool) : Row
      fields = line.includes?('\t') ? line.split('\t', 9) : line.strip.split(/\s+/, 9)
      unless fields.size == 9
        raise ParseError.new("Expected 9 columns, found #{fields.size}", format: "GeneID", line_number: number, byte_offset: offset)
      end
      start = GeneModel::Text.int(fields[3], "Start", "GeneID", number, offset)
      stop = GeneModel::Text.int(fields[4], "End", "GeneID", number, offset)
      unless 1 <= start <= stop
        raise ParseError.new("Interval #{start}..#{stop} is not a positive, ordered range", format: "GeneID", line_number: number, byte_offset: offset)
      end
      exon = EXON_FEATURES.includes?(fields[2])
      strand = if exon
                 GeneModel::Text.strand(fields[6], "GeneID", number, offset)
               else
                 symbol = fields[6]
                 symbol.size == 1 && "+-.?".includes?(symbol[0]) ? Strand.from_symbol(symbol[0]) : Strand::Unknown
               end
      score = nil
      unless fields[5] == "."
        score = fields[5].to_f?
        if score.nil?
          lenient_or_raise("Score #{fields[5].inspect} is not a number", number, offset, lenient, "reading it as no score")
        end
      end
      frame = nil
      unless fields[7] == "."
        frame = fields[7].to_i?
        unless frame && 0 <= frame <= 2
          frame = nil
          lenient_or_raise("Frame #{fields[7].inspect} is not 0, 1, 2, or .", number, offset, lenient, "reading it as .")
        end
      end
      Row.new(fields[0], fields[1], fields[2], Span.from_one_based(start, stop, strand: strand), score, frame, fields[8].strip, number)
    end

    private def self.lenient_or_raise(message : String, number : Int64, offset : Int64, lenient : Bool, action : String) : Nil
      GeneModel::Text.recover(ParseError.new(message, format: "GeneID", line_number: number, byte_offset: offset), lenient, "bio.geneid", action)
    end
  end
end
