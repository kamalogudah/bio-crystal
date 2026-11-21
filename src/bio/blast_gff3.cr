require "./search_io"
require "./db/gff3"
require "./db/gff3/writer"

module Bio::GFF3
  # Converts BLAST (or any `Bio::SearchIO`) hits against UniProt into GFF3
  # `protein_match` features.
  #
  # ```
  # result = Bio::SearchIO::QueryResult.new(format: Bio::SearchIO::Format::BlastTabular, id: "ctg1", hits: [
  #   Bio::SearchIO::Hit.new(id: "sp|P12345|KINX_HUMAN", description: "Kinase X", hsps: [
  #     Bio::SearchIO::HSP.new(evalue: 1e-30, bitscore: 120.5, fragments: [
  #       Bio::SearchIO::Fragment.new(query_span: Bio::Span.new(99, 399, strand: Bio::Strand::Forward),
  #         hit_span: Bio::Span.new(9, 109)),
  #     ]),
  #   ]),
  # ])
  # puts Bio::GFF3::UniProtConverter.new.to_gff3([result])
  # ```
  #
  # For each hit the converter writes a parent `protein_match` over the union
  # of its HSPs and one `match_part` per HSP, as the GFF3 specification
  # recommends for alignments with several parts (the hits of one query
  # share the query's `seqid`):
  #
  # | Column or attribute | Value |
  # | --- | --- |
  # | seqid | query ID (the first word of it) |
  # | source | *source*, default the result's program or `BLAST` |
  # | score | bit score (the raw score when there is none) |
  # | strand | the query span's strand: a BLASTX hit on a reverse frame is `-` |
  # | `ID` | `<query>.<accession>` for the parent, `<query>.<accession>.<n>` for part *n* |
  # | `Parent` | the parent's `ID` (parts only) |
  # | `Target` | `<accession> <start> <end>` on the protein, one-based; on parts the part's, on the parent the union's |
  # | `Name` | the entry name of an `sp|`/`tr|` ID, else the accession |
  # | `Dbxref` | `UniProtKB:<accession>` |
  # | `Note` | the hit description (parent only) |
  # | `evalue`, `identity`, `align_length` | when known (parts); `evalue` on the parent is the best HSP's |
  # | `uniprot_database` | `sp` or `tr` when the ID says so |
  #
  # A UniProt ID is `sp|ACC|ENTRY_SPECIES` or `tr|ACC|ENTRY_SPECIES` (the
  # accession is the second field) or a bare accession (`P12345`,
  # `A0A024R161`); UniRef cluster IDs are not recognized. With `uniprot_only: true` (the default) a
  # hit whose ID is none of these is skipped; with `false` its whole ID is
  # the accession and it carries no `Dbxref`. A hit with no HSP, with no
  # protein span, or whose HSP fails the filters, produces nothing.
  # Positions are not modified: SearchIO spans are zero-based half-open and
  # become one-based closed on output. HSP query frames are not used: the
  # query span's own strand is.
  class UniProtConverter
    # A bare UniProt accession (the 2023 UniProt format).
    ACCESSION = /\A(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\z/

    getter source : String?
    getter? uniprot_only : Bool
    getter max_evalue : Float64?
    getter min_identity : Float64?

    # *min_identity* is a percent (`0..100`) compared with the HSP's
    # `percent_identity`; an HSP without one is kept.
    def initialize(*, @source : String? = nil, @uniprot_only : Bool = true, @max_evalue : Float64? = nil,
                   @min_identity : Float64? = nil)
    end

    # The UniProt `{database, accession, entry_name}` named by *hit_id*, or
    # `nil`.
    def self.parse_id(hit_id : String) : {String?, String, String?}?
      fields = hit_id.split('|')
      if fields.size >= 3 && (fields[0] == "sp" || fields[0] == "tr") && ACCESSION.matches?(fields[1])
        {fields[0], fields[1], fields[2]}
      elsif ACCESSION.matches?(hit_id)
        {nil, hit_id, nil}
      end
    end

    # The records for *results*.
    def records(results : Enumerable(SearchIO::QueryResult)) : Array(Record)
      records = [] of Record
      results.each { |result| convert(result, records) }
      records
    end

    # The GFF3 text for *results*, with its `##gff-version` line.
    def to_gff3(results : Enumerable(SearchIO::QueryResult)) : String
      String.build { |io| write(results, io) }
    end

    # Writes the GFF3 text for *results* to *io*.
    def write(results : Enumerable(SearchIO::QueryResult), io : IO) : Nil
      writer = Writer.new(io)
      writer.version
      records(results).each { |record| writer.write(record) }
    end

    private def convert(result : SearchIO::QueryResult, records : Array(Record)) : Nil
      query = (result.id || "query").split(/\s/, 2).first
      source = @source || result.program.try(&.upcase) || "BLAST"
      result.each do |hit|
        parsed = UniProtConverter.parse_id(hit.id)
        next if parsed.nil? && @uniprot_only
        database, accession, entry = parsed || {nil, hit.id, nil}
        parts = hit.hsps.compact_map { |hsp| (span = hsp.hit_span) && keep?(hsp) ? {hsp, span} : nil }
        next if parts.empty?
        id = "#{query}.#{accession}"
        union_query = HSP_UNION.call(parts.map(&.[0].query_span))
        union_hit = HSP_UNION.call(parts.map(&.[1]))
        best = parts.min_by { |part| part[0].evalue || Float64::INFINITY }[0]
        parent = [Attribute.new("ID", id), Attribute.new("Name", entry || accession),
                  Attribute.new("Target", target(accession, union_hit))]
        parent << Attribute.new("Dbxref", "UniProtKB:#{accession}") if parsed
        parent << Attribute.new("uniprot_database", database) if database
        hit.description.try { |note| parent << Attribute.new("Note", note) unless note.empty? }
        best.evalue.try { |e| parent << Attribute.new("evalue", e.to_s) }
        records << Record.new(query, "protein_match", union_query, source: source,
          score: best.bitscore || best.score, attributes: parent)
        parts.each_with_index do |(hsp, hit_span), i|
          attrs = [Attribute.new("ID", "#{id}.#{i + 1}"), Attribute.new("Parent", id),
                   Attribute.new("Target", target(accession, hit_span))]
          hsp.evalue.try { |e| attrs << Attribute.new("evalue", e.to_s) }
          hsp.percent_identity.try { |p| attrs << Attribute.new("identity", p.round(2).to_s) }
          hsp.align_len.try { |n| attrs << Attribute.new("align_length", n.to_s) }
          records << Record.new(query, "match_part", hsp.query_span, source: source,
            score: hsp.bitscore || hsp.score, attributes: attrs)
        end
      end
    end

    private def keep?(hsp : SearchIO::HSP) : Bool
      if (limit = @max_evalue) && (e = hsp.evalue)
        return false if e > limit
      end
      if (floor = @min_identity) && (pct = hsp.percent_identity)
        return false if pct < floor
      end
      true
    end

    private def target(accession : String, span : Span) : String
      first, last = span.to_one_based
      "#{accession} #{first} #{last}"
    end

    # Smallest span covering *spans*, on the first one's strand.
    HSP_UNION = ->(spans : Array(Span)) do
      Span.new(spans.min_of(&.start), spans.max_of(&.stop), strand: spans.first.strand)
    end
  end
end
