require "./text"
require "../gene_model"

module Bio::GeneModel
  # :nodoc:
  #
  # Builds transcripts from groups of coding-exon rows, shared by the GeneID
  # (GFF2) and GeneMark (GTF) readers. Each row is
  # `{span (stranded), frame}`; *frame* is the number of bases to skip before
  # the first complete codon, as in GFF.
  module CodingGroup
    def self.transcript(id : String, chrom : String, rows : Array({Span, Int32?}), *, name : String? = nil,
                        extra_stop : Span? = nil, attributes : Hash(String, String) = {} of String => String) : Transcript
      strand = rows.first[0].strand
      spans = rows.map(&.[0])
      if (stop = extra_stop) && !spans.any? { |s| s.start <= stop.start && stop.stop <= s.stop }
        spans << stop
      end
      ordered = spans.sort_by(&.start)
      first_row = strand.reverse? ? rows.max_by(&.[0].start) : rows.min_by(&.[0].start)
      phase = first_row[1] || 0
      merged = merge_touching(ordered, strand)
      Transcript.new(id, chrom, strand, merged, cds: Span.new(ordered.first.start, ordered.last.stop, strand: strand),
        phase: phase, name: name, attributes: attributes)
    end

    # Rows that touch (a stop codon next to its exon) form one exon.
    def self.merge_touching(spans : Array(Span), strand : Strand) : Array(Span)
      result = [] of Span
      spans.each do |span|
        if (last = result.last?) && last.stop == span.start
          result[-1] = Span.new(last.start, span.stop, strand: strand)
        else
          result << Span.new(span.start, span.stop, strand: strand)
        end
      end
      result
    end
  end
end
