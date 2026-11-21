require "./gene_model"
require "./gene_model/text"

module Bio::UCSC
  # UCSC `refFlat` gene tables (`refFlat.txt`, `refGene` flattened).
  #
  # ```
  # row = "MYGENE\tNM_000001.1\tchr1\t+\t100\t400\t130\t380\t2\t100,300,\t200,400,"
  # record = Bio::UCSC::RefFlat.parse(row).first
  # record.gene_name             # => "MYGENE"
  # record.exons.map(&.to_range) # => [100...200, 300...400]
  # tx = record.to_transcript
  # tx.genomic_to_protein?(130) # => 0
  # ```
  #
  # ## Format
  #
  # Eleven tab-separated columns, no header: gene name, transcript name,
  # chromosome, strand (`+` or `-`), `txStart`, `txEnd`, `cdsStart`,
  # `cdsEnd`, exon count, comma-separated `exonStarts`, comma-separated
  # `exonEnds` (a trailing comma is allowed). Coordinates are zero-based
  # half-open, as in every UCSC table, so they are used as they are. A
  # noncoding transcript has `cdsStart == cdsEnd`. UCSC `genePred` tables
  # that begin with a `bin` column are not read. Lines that begin with `#` and
  # blank lines are skipped. The CDS is taken as complete (`phase` 0): refFlat
  # has no frame column.
  #
  # ## Malformed rows
  #
  # | Row | Strict | Lenient |
  # | --- | --- | --- |
  # | Not 11 columns | raises | skipped |
  # | Empty name or chromosome; strand not `+`/`-` | raises | skipped |
  # | A coordinate that is not an integer or is negative | raises | skipped |
  # | `txStart >= txEnd`, or `cdsStart > cdsEnd` | raises | skipped |
  # | `exonCount` differs from the list lengths, or is 0 | raises | skipped |
  # | Exon starts and ends that are not ascending, non-overlapping, non-empty | raises | skipped |
  # | `txStart`/`txEnd` not equal to the first/last exon bounds | raises | skipped |
  # | CDS that does not lie in exons at both ends | raises | skipped |
  #
  # Errors are `Bio::ParseError` (format `"refFlat"`) with line and byte
  # offset; lenient mode logs to `Log` source `bio.refflat`.
  module RefFlat
    struct Record
      getter gene_name : String
      getter name : String
      getter chrom : String
      getter strand : Strand
      getter tx : Span
      getter cds : Span?
      getter exons : Array(Span)
      getter line_number : Int64?

      def initialize(@gene_name, @name, @chrom, @strand, @tx, @cds, @exons, @line_number = nil)
      end

      # The transcript this row describes. `gene_name` is kept as the
      # `gene_name` attribute.
      def to_transcript : GeneModel::Transcript
        GeneModel::Transcript.new(@name, @chrom, @strand, @exons, cds: @cds,
          attributes: {"gene_name" => @gene_name})
      end
    end

    # Parses one refFlat row. Raises `Bio::ParseError`.
    def self.parse_line(line : String, number : Int64 = 1_i64, offset : Int64 = 0_i64) : Record
      fields = line.split('\t')
      fail("Expected 11 columns, found #{fields.size}", number, offset) unless fields.size == 11
      gene, name, chrom = fields[0], fields[1], fields[2]
      fail("Empty gene name, transcript name, or chromosome", number, offset) if gene.empty? || name.empty? || chrom.empty?
      strand = GeneModel::Text.strand(fields[3], "refFlat", number, offset)
      tx_start, tx_end, cds_start, cds_end, count = {4, 5, 6, 7, 8}.map { |i| GeneModel::Text.int(fields[i], "Column #{i + 1}", "refFlat", number, offset) }
      if {tx_start, tx_end, cds_start, cds_end}.any? { |value| value < 0 } || count < 0
        fail("Negative coordinate or count", number, offset)
      end
      fail("txStart #{tx_start} is not before txEnd #{tx_end}", number, offset) unless tx_start < tx_end
      fail("cdsStart #{cds_start} is after cdsEnd #{cds_end}", number, offset) if cds_start > cds_end
      starts = list(fields[9], number, offset)
      ends = list(fields[10], number, offset)
      fail("exonCount #{count} but #{starts.size} starts and #{ends.size} ends", number, offset) unless count > 0 && starts.size == count && ends.size == count
      exons = [] of Span
      count.times do |i|
        unless starts[i] < ends[i] && (i == 0 || starts[i] >= ends[i - 1])
          fail("Exons are empty, unordered, or overlapping at exon #{i + 1}", number, offset)
        end
        exons << Span.new(starts[i], ends[i], strand: strand)
      end
      fail("txStart/txEnd #{tx_start}/#{tx_end} differ from exon bounds #{starts.first}/#{ends.last}", number, offset) unless tx_start == starts.first && tx_end == ends.last
      cds = nil
      if cds_start < cds_end
        inside = ->(position : Int64) { exons.any?(&.includes?(position)) }
        fail("CDS #{cds_start}...#{cds_end} does not start and end inside exons", number, offset) unless inside.call(cds_start) && inside.call(cds_end - 1)
        cds = Span.new(cds_start, cds_end, strand: strand)
      end
      Record.new(gene, name, chrom, strand, Span.new(tx_start, tx_end, strand: strand), cds, exons, number)
    end

    # Yields each row of *io* as a `Record`.
    def self.each(io : IO, *, lenient : Bool = false, & : Record ->) : Nil
      GeneModel::Text.each_line(io) do |line, number, offset|
        next if line.starts_with?('#')
        begin
          yield parse_line(line, number, offset)
        rescue error : ParseError
          GeneModel::Text.recover(error, lenient, "bio.refflat", "skipping the row")
        end
      end
    end

    # All rows of *input* (text or an `IO`).
    def self.parse(input : String | IO, *, lenient : Bool = false) : Array(Record)
      io = input.is_a?(String) ? IO::Memory.new(input) : input
      records = [] of Record
      each(io, lenient: lenient) { |record| records << record }
      records
    end

    # The rows as an `Annotation`: genes by `gene_name`, then chromosomes.
    def self.gene_models(input : String | IO, *, lenient : Bool = false, lengths : Hash(String, Int64) = {} of String => Int64) : GeneModel::Annotation
      records = parse(input, lenient: lenient)
      GeneModel::Annotation.from_transcripts(records.map(&.to_transcript),
        records.to_h { |r| {r.name, r.gene_name} }, lengths: lengths)
    end

    private def self.list(text : String, number : Int64, offset : Int64) : Array(Int64)
      text.chomp(',').split(',').map do |item|
        value = item.to_i64? || fail("Exon list item #{item.inspect} is not an integer", number, offset)
        fail("Negative exon coordinate #{value}", number, offset) if value < 0
        value
      end
    end

    private def self.fail(message : String, number : Int64, offset : Int64) : NoReturn
      raise ParseError.new(message, format: "refFlat", line_number: number, byte_offset: offset)
    end
  end
end
