require "../gene_model"
require "./gtf_like"
require "../db/gff3"

module Bio::GeneModel
  # Transcript-level GFF3 types read by `GeneModel.from_gff3`.
  TRANSCRIPT_TYPES = Set{
    "mRNA", "transcript", "primary_transcript", "ncRNA", "lnc_RNA", "lncRNA", "miRNA", "snRNA", "snoRNA",
    "tRNA", "rRNA", "pseudogenic_transcript", "mRNA_TE_gene", "antisense_RNA", "RNase_P_RNA",
    "SRP_RNA", "scRNA", "telomerase_RNA", "guide_RNA", "Y_RNA", "V_gene_segment_transcript",
  }

  # Gene-level GFF3 types.
  GENE_TYPES = Set{"gene", "pseudogene", "ncRNA_gene", "transposable_element_gene", "protein_coding_gene"}

  UTR_TYPES = Set{"five_prime_UTR", "three_prime_UTR", "UTR", "five_prime_utr", "three_prime_utr"}

  # Builds an `Annotation` from the gene/transcript/exon/CDS features of a
  # GFF3 block.
  #
  # ```
  # gff = <<-GFF
  #   ##gff-version 3
  #   ctg1\t.\tgene\t11\t50\t.\t+\t.\tID=g1;Name=demo
  #   ctg1\t.\tmRNA\t11\t50\t.\t+\t.\tID=t1;Parent=g1
  #   ctg1\t.\texon\t11\t20\t.\t+\t.\tParent=t1
  #   ctg1\t.\texon\t31\t50\t.\t+\t.\tParent=t1
  #   ctg1\t.\tCDS\t14\t20\t.\t+\t0\tID=c1;Parent=t1
  #   ctg1\t.\tCDS\t31\t45\t.\t+\t1\tID=c1;Parent=t1
  #   GFF
  # reader = Bio::GFF3::Reader.new(IO::Memory.new(gff))
  # model = Bio::GeneModel.from_gff3(reader.blocks.first)
  # model["ctg1"]["g1"]["t1"].cds.try(&.to_range) # => 13...45
  # ```
  #
  # A transcript is a feature of a `TRANSCRIPT_TYPES` type; its gene is its
  # `Parent` of a `GENE_TYPES` type (a transcript with no gene parent is its
  # own gene, named after its ID or `Name`). Exons are the transcript's `exon`
  # children; with none, they are the union of its `CDS` and UTR children.
  # The CDS is the span of its `CDS` children, and `phase` is the phase of the
  # CDS child first in transcription order (a GFF3 `CDS` must have one). A
  # transcript without CDS children is noncoding. A `Gene` takes its
  # symbol from `Name`.
  #
  # Raises `ArgumentError` where `Transcript` does (overlapping exons, a CDS
  # outside the exons) and `ParseError`-free otherwise: a feature that
  # cannot be a transcript (unstranded, no exons) is skipped when *lenient*
  # and raises `ArgumentError` when not.
  def self.from_gff3(block : GFF3::Block, *, lenient : Bool = false, lengths : Hash(String, Int64) = {} of String => Int64) : Annotation
    transcripts = [] of Transcript
    gene_of = {} of String => String
    symbols = {} of String => String
    block.each do |feature|
      next unless GENE_TYPES.includes?(feature.type)
      id = feature.id || next
      feature.name.try { |name| symbols[id] = name }
    end
    block.each do |feature|
      next unless TRANSCRIPT_TYPES.includes?(feature.type)
      begin
        tx = transcript(block, feature)
        gene = block.parents(feature).find { |parent| GENE_TYPES.includes?(parent.type) }
        gene_id = gene.try(&.id) || feature.id || feature.name
        gene_of[tx.id] = gene_id if gene_id
        if gene.nil? && (name = feature.name)
          symbols[gene_id || tx.id] = name
        end
        transcripts << tx
      rescue error : ArgumentError
        raise error unless lenient
        Log.for("bio.gene_model").warn(exception: error) { "#{error.message}; skipping the transcript" }
      end
    end
    Annotation.from_transcripts(transcripts, gene_of, symbols, lengths)
  end

  # :ditto:
  def self.from_gff3(reader : GFF3::Reader, *, lenient : Bool = false, lengths : Hash(String, Int64) = {} of String => Int64) : Annotation
    transcripts = [] of Transcript
    gene_of = {} of String => String
    symbols = {} of String => String
    reader.each_block do |block|
      part = from_gff3(block, lenient: lenient)
      part.transcripts.each { |tx| transcripts << tx }
      part.genes.each do |gene|
        gene.symbol.try { |symbol| symbols[gene.id] = symbol }
        gene.transcripts.each { |tx| gene_of[tx.id] = gene.id }
      end
    end
    Annotation.from_transcripts(transcripts, gene_of, symbols, lengths)
  end

  private def self.transcript(block : GFF3::Block, feature : GFF3::Feature) : Transcript
    id = feature.id || raise ArgumentError.new("A #{feature.type} at #{feature.seqid}:#{feature.bounds.start} has no ID")
    strand = feature.strand
    unless strand && (strand.forward? || strand.reverse?)
      raise ArgumentError.new("Transcript #{id} has no single + or - strand")
    end
    children = block.children(feature)
    exons = children.select { |c| c.type == "exon" }.flat_map(&.spans)
    cds_features = children.select { |c| c.type == "CDS" }
    cds_spans = cds_features.flat_map(&.spans)
    if exons.empty?
      utrs = children.select { |c| UTR_TYPES.includes?(c.type) }.flat_map(&.spans)
      exons = CodingGroup.merge_touching((cds_spans + utrs).sort_by(&.start), strand)
    end
    raise ArgumentError.new("Transcript #{id} has no exons") if exons.empty?
    cds = nil
    phase = 0
    unless cds_spans.empty?
      cds = Span.new(cds_spans.min_of(&.start), cds_spans.max_of(&.stop), strand: strand)
      records = cds_features.flat_map(&.records.to_a)
      first = strand.reverse? ? records.max_by(&.span.start) : records.min_by(&.span.start)
      phase = first.phase || 0
    end
    Transcript.new(id, feature.seqid, strand, exons, cds: cds, phase: phase, name: feature.name)
  end
end
