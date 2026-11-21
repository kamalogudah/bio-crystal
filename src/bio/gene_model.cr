require "./errors"
require "./coordinates"
require "./sequence"
require "./read_only"

module Bio
  # Chromosome → gene → transcript → exon / intron / CDS hierarchy with
  # strand-aware splicing, translation, and coordinate mapping.
  #
  # ```
  # # Forward-strand gene: exons 11..20 and 31..50 (one-based), CDS 14..45.
  # tx = Bio::GeneModel::Transcript.new("tx1", "chr1", Bio::Strand::Forward,
  #   [Bio::Span.new(10, 20), Bio::Span.new(30, 50)], cds: Bio::Span.new(13, 45))
  # tx.mrna_size               # => 30
  # tx.genomic_to_mrna?(30)    # => 10 (first base of exon 2)
  # tx.genomic_to_mrna?(25)    # => nil (intron)
  # tx.genomic_to_cds?(13)     # => 0
  # tx.genomic_to_protein?(16) # => 1
  # tx.protein_to_genomic(1)   # => three spans, one per codon base
  # tx.utr5.map(&.to_range)    # => [10...13]
  # tx.introns.map(&.to_range) # => [20...30]
  # ```
  #
  # ## Coordinates
  #
  # Every position and span is **zero-based and half-open**, as everywhere in
  # bio-crystal; file parsers convert where they read. Positions of the
  # chromosome are *genomic*; positions of the spliced transcript, counted
  # from its 5' end whichever strand it is on, are *mRNA* positions (the
  # same numbers are cDNA positions: no poly(A) tail is modeled); positions
  # of the coding sequence are *CDS* positions, counted from the first base of
  # the CDS feature; protein positions are residue indices.
  #
  # ## Mapping rules
  #
  # * A mapping returns `nil` (the `?` methods) or raises
  #   `Bio::GeneModel::CoordinateError` (the others) for a position that has
  #   no counterpart: outside the transcript, in an intron, in a UTR when
  #   mapping to the CDS, or in a codon the protein does not have.
  # * On the reverse strand mRNA position 0 is the highest genomic base of the
  #   last exon; exons are spliced in transcription order and complemented.
  # * `phase` is the GFF3 phase of the first CDS segment: the bases at the
  #   start of the CDS that finish a codon begun upstream (a 5'-partial CDS).
  #   They have no protein position; the first residue is codon `phase...phase+3`.
  #   Bases after the last complete codon (3'-partial) have none either.
  # * A codon that crosses an exon junction maps to up to three genomic spans.
  module GeneModel
    # A position or interval that does not map. `reason` says why.
    class CoordinateError < Bio::Error
      getter reason : Region?

      def initialize(message : String, @reason : Region? = nil)
        super(message)
      end
    end

    # Where a genomic position lies relative to a transcript.
    enum Region
      # Outside the transcript (before its start or after its end).
      Outside
      # Between two exons.
      Intron
      # Exon, before the CDS in transcription order.
      Utr5
      # Exon, inside the CDS.
      Cds
      # Exon, after the CDS in transcription order.
      Utr3
      # Exon of a transcript that has no CDS.
      Noncoding
    end

    # A spliced transcript on one chromosome.
    class Transcript
      getter id : String
      getter name : String?
      getter chrom : String
      getter strand : Strand

      # Exons in ascending genomic order, each carrying the transcript strand.
      getter exons : Slice(Span)

      # The coding sequence's genomic bounds (outer ends, including any stop
      # codon), or `nil` for a noncoding transcript.
      getter cds : Span?

      # Bases at the start of the CDS (in transcription order) that finish a
      # codon begun upstream. `0` for a complete CDS.
      getter phase : Int32

      # NCBI codon table number used by `#protein`.
      getter table : Int32

      # Free-form attributes carried from the source record.
      getter attributes : Hash(String, String)

      # :nodoc:
      @tx_order : Array(Int32) # genomic index of each exon, in transcription order
      @offsets : Array(Int64)  # mRNA offset of each exon (by genomic index)
      @mrna_size : Int64
      @cds_start : Int64 = 0_i64 # CDS start/stop as mRNA positions
      @cds_stop : Int64 = 0_i64

      # Creates a transcript.
      #
      # *exons* may be given in any order; they are sorted and must not
      # overlap. *cds* must start and end inside exons.
      #
      # Raises `ArgumentError` for no exons, an unstranded strand, overlapping
      # exons, an empty exon, a CDS not inside the exons, a *phase* outside
      # `0..2`, or a *phase* without a CDS.
      def initialize(@id : String, @chrom : String, @strand : Strand, exons : Enumerable(Span), *,
                     @cds : Span? = nil, @phase : Int32 = 0, @name : String? = nil, @table : Int32 = 1,
                     @attributes : Hash(String, String) = {} of String => String)
        unless @strand.forward? || @strand.reverse?
          raise ArgumentError.new("Transcript #{@id} needs a Forward or Reverse strand, not #{@strand}")
        end
        raise ArgumentError.new("Phase must be 0, 1, or 2, not #{@phase}") unless 0 <= @phase <= 2
        sorted = exons.map(&.copy_with(strand: @strand, accession: nil)).sort_by!(&.start)
        raise ArgumentError.new("Transcript #{@id} has no exons") if sorted.empty?
        sorted.each_with_index do |exon, i|
          raise ArgumentError.new("Transcript #{@id} has an empty exon at #{exon.start}") if exon.empty?
          if i > 0 && exon.start < sorted[i - 1].stop
            raise ArgumentError.new("Transcript #{@id} has overlapping exons #{sorted[i - 1].start}...#{sorted[i - 1].stop} and #{exon.start}...#{exon.stop}")
          end
        end
        @exons = Bio.read_only(sorted)
        @tx_order = @strand.forward? ? (0...sorted.size).to_a : (0...sorted.size).to_a.reverse!
        @offsets = Array(Int64).new(sorted.size, 0_i64)
        running = 0_i64
        @tx_order.each do |index|
          @offsets[index] = running
          running += sorted[index].size
        end
        @mrna_size = running
        if cds = @cds
          @cds = cds = cds.copy_with(strand: @strand, accession: nil)
          raise ArgumentError.new("Transcript #{@id} has an empty CDS") if cds.empty?
          first = genomic_to_mrna?(@strand.forward? ? cds.start : cds.stop - 1)
          last = genomic_to_mrna?(@strand.forward? ? cds.stop - 1 : cds.start)
          if first.nil? || last.nil?
            raise ArgumentError.new("Transcript #{@id} has a CDS #{cds.start}...#{cds.stop} that does not start and end in exons")
          end
          @cds_start = first
          @cds_stop = last + 1
        elsif @phase != 0
          raise ArgumentError.new("Transcript #{@id} has a phase but no CDS")
        end
      end

      # The smallest span covering every exon.
      def span : Span
        Span.new(@exons.first.start, @exons.last.stop, strand: @strand)
      end

      def coding? : Bool
        !@cds.nil?
      end

      # Length of the spliced transcript.
      def mrna_size : Int64
        @mrna_size
      end

      # Length of the CDS feature in bases (including a leading partial codon
      # and a trailing partial codon). `0` without a CDS.
      def cds_size : Int64
        @cds_stop - @cds_start
      end

      # Number of complete codons after `phase`; the protein length (a
      # terminal stop codon included).
      def codon_count : Int64
        return 0_i64 unless coding?
        Math.max(cds_size - @phase, 0_i64) // 3
      end

      # `true` if the CDS starts with a partial codon.
      def partial_5? : Bool
        @phase > 0
      end

      # `true` if the CDS ends with bases that do not make a whole codon.
      def partial_3? : Bool
        coding? && (cds_size - @phase) % 3 != 0
      end

      # Exons in transcription (5' to 3') order.
      def exons_in_order : Array(Span)
        @tx_order.map { |index| @exons[index] }
      end

      # The introns in ascending genomic order, each carrying the strand.
      def introns : Array(Span)
        (1...@exons.size).compact_map do |i|
          left = @exons[i - 1]
          right = @exons[i]
          Span.new(left.stop, right.start, strand: @strand) if right.start > left.stop
        end
      end

      # The CDS parts of the exons in ascending genomic order.
      def cds_spans : Array(Span)
        (cds = @cds) ? clip(cds.start, cds.stop) : [] of Span
      end

      # The 5' UTR spans, in ascending genomic order.
      def utr5 : Array(Span)
        return [] of Span unless cds = @cds
        @strand.forward? ? clip(0_i64, cds.start) : clip(cds.stop, Int64::MAX)
      end

      # The 3' UTR spans, in ascending genomic order.
      def utr3 : Array(Span)
        return [] of Span unless cds = @cds
        @strand.forward? ? clip(cds.stop, Int64::MAX) : clip(0_i64, cds.start)
      end

      # Classifies a genomic position.
      def region(position : Int) : Region
        pos = position.to_i64
        index = exon_index(pos)
        if index.nil?
          return Region::Outside if pos < @exons.first.start || pos >= @exons.last.stop
          return Region::Intron
        end
        return Region::Noncoding unless cds = @cds
        return Region::Cds if cds.includes?(pos)
        before = pos < cds.start
        (before == @strand.forward?) ? Region::Utr5 : Region::Utr3
      end

      # ## Mapping

      # The mRNA position of the genomic *position*, or `nil` in an intron or
      # outside the exons.
      def genomic_to_mrna?(position : Int) : Int64?
        pos = position.to_i64
        index = exon_index(pos) || return
        exon = @exons[index]
        within = @strand.forward? ? pos - exon.start : exon.stop - 1 - pos
        @offsets[index] + within
      end

      # :ditto:
      #
      # Raises `CoordinateError`.
      def genomic_to_mrna(position : Int) : Int64
        genomic_to_mrna?(position) || raise unmapped(position, "mRNA")
      end

      # The genomic position of the mRNA position *position*, or `nil` outside
      # `0...mrna_size`.
      def mrna_to_genomic?(position : Int) : Int64?
        return unless 0 <= position < @mrna_size
        index = exon_for_offset(position.to_i64)
        exon = @exons[index]
        within = position.to_i64 - @offsets[index]
        @strand.forward? ? exon.start + within : exon.stop - 1 - within
      end

      # :ditto:
      #
      # Raises `CoordinateError`.
      def mrna_to_genomic(position : Int) : Int64
        mrna_to_genomic?(position) || raise CoordinateError.new("mRNA position #{position} is outside 0...#{@mrna_size} of #{@id}", Region::Outside)
      end

      # The CDS position of an mRNA position, or `nil` outside the CDS.
      def mrna_to_cds?(position : Int) : Int64?
        return unless coding? && @cds_start <= position < @cds_stop
        position.to_i64 - @cds_start
      end

      # The mRNA position of a CDS position, or `nil` outside the CDS.
      def cds_to_mrna?(position : Int) : Int64?
        return unless coding? && 0 <= position < cds_size
        @cds_start + position
      end

      # The CDS position of a genomic position, or `nil` unless it is a CDS base.
      def genomic_to_cds?(position : Int) : Int64?
        mrna = genomic_to_mrna?(position) || return
        mrna_to_cds?(mrna)
      end

      # :ditto:
      #
      # Raises `CoordinateError` naming the region the position is in.
      def genomic_to_cds(position : Int) : Int64
        genomic_to_cds?(position) || raise unmapped(position, "CDS")
      end

      # The genomic position of a CDS position, or `nil` outside the CDS.
      def cds_to_genomic?(position : Int) : Int64?
        mrna = cds_to_mrna?(position) || return
        mrna_to_genomic?(mrna)
      end

      # The protein position (residue index) of a CDS position, or `nil` in a
      # partial codon at either end or outside the CDS.
      def cds_to_protein?(position : Int) : Int64?
        return unless coding? && @phase <= position < @phase + 3 * codon_count
        (position.to_i64 - @phase) // 3
      end

      # The CDS positions `{start, stop}` of codon *residue*: `phase + 3 *
      # residue` and three bases further. `nil` if the protein has no such
      # residue.
      def protein_to_cds?(residue : Int) : {Int64, Int64}?
        return unless 0 <= residue < codon_count
        first = @phase.to_i64 + 3_i64 * residue
        {first, first + 3}
      end

      # The protein position of a genomic position, or `nil` unless it is in a
      # complete codon.
      def genomic_to_protein?(position : Int) : Int64?
        cds = genomic_to_cds?(position) || return
        cds_to_protein?(cds)
      end

      # :ditto:
      #
      # Raises `CoordinateError`.
      def genomic_to_protein(position : Int) : Int64
        genomic_to_protein?(position) || raise unmapped(position, "protein")
      end

      # The genomic spans of codon *residue*, in transcription order, one per
      # exon the codon touches (up to three), each carrying the strand.
      #
      # Raises `CoordinateError` for a residue the protein does not have.
      def protein_to_genomic(residue : Int) : Array(Span)
        range = protein_to_cds?(residue) ||
                raise CoordinateError.new("Residue #{residue} is outside the #{codon_count} codons of #{@id}", Region::Outside)
        mrna_range_to_genomic(@cds_start + range[0], @cds_start + range[1])
      end

      # The genomic spans that make up the mRNA interval *start*...*stop*, in
      # transcription order, split at exon junctions.
      #
      # Raises `CoordinateError` unless `0 <= start <= stop <= mrna_size`.
      def mrna_range_to_genomic(start : Int, stop : Int) : Array(Span)
        unless 0 <= start <= stop <= @mrna_size
          raise CoordinateError.new("mRNA interval #{start}...#{stop} is outside 0...#{@mrna_size} of #{@id}", Region::Outside)
        end
        spans = [] of Span
        return spans if start == stop
        position = start.to_i64
        while position < stop
          index = exon_for_offset(position)
          exon = @exons[index]
          within = position - @offsets[index]
          take = Math.min(exon.size - within, stop - position)
          if @strand.forward?
            spans << Span.new(exon.start + within, exon.start + within + take, strand: @strand)
          else
            spans << Span.new(exon.stop - within - take, exon.stop - within, strand: @strand)
          end
          position += take
        end
        spans
      end

      # ## Sequences

      # The spliced transcript (5' to 3') of *chromosome*.
      #
      # Raises `IndexError` if an exon ends past the chromosome.
      def mrna(chromosome : Sequence::NA | Sequence | String) : Sequence::NA
        GeneModel.na(chromosome).splice(exons_in_order)
      end

      # The CDS feature's bases (5' to 3'), including `phase` leading bases and
      # any trailing partial codon. Empty for a noncoding transcript.
      def cds_sequence(chromosome : Sequence::NA | Sequence | String) : Sequence::NA
        spans = cds_spans
        spans.reverse! if @strand.reverse?
        GeneModel.na(chromosome).splice(spans)
      end

      # The protein: the CDS read in frame after `phase`, partial codons
      # dropped, with the terminal stop (`*`) removed unless *stop* is `true`.
      # Empty for a noncoding transcript.
      def protein(chromosome : Sequence::NA | Sequence | String, *, stop : Bool = false) : Sequence::AA
        return Sequence::AA.new("") unless coding?
        na = cds_sequence(chromosome)
        residues = Sequence::NA.new(na.seq.byte_slice(@phase, na.size - @phase)).translate(1, @table).seq
        residues = residues.rchop('*') if !stop && residues.ends_with?('*')
        Sequence::AA.new(residues)
      end

      private def clip(low : Int64, high : Int64) : Array(Span)
        result = [] of Span
        @exons.each do |exon|
          start = Math.max(exon.start, low)
          stop = Math.min(exon.stop, high)
          result << Span.new(start, stop, strand: @strand) if start < stop
        end
        result
      end

      # Index into `@exons` of the exon holding *pos*, by binary search.
      private def exon_index(pos : Int64) : Int32?
        low = 0
        high = @exons.size - 1
        while low <= high
          mid = (low + high) // 2
          exon = @exons[mid]
          if pos < exon.start
            high = mid - 1
          elsif pos >= exon.stop
            low = mid + 1
          else
            return mid
          end
        end
        nil
      end

      # Index into `@exons` of the exon holding the mRNA offset *offset*.
      private def exon_for_offset(offset : Int64) : Int32
        low = 0
        high = @tx_order.size - 1
        while low < high
          mid = (low + high + 1) // 2
          if @offsets[@tx_order[mid]] <= offset
            low = mid
          else
            high = mid - 1
          end
        end
        @tx_order[low]
      end

      private def unmapped(position : Int, to : String) : CoordinateError
        region = region(position)
        CoordinateError.new("Genomic position #{position} of #{@id} is #{describe(region)} and has no #{to} position", region)
      end

      private def describe(region : Region) : String
        case region
        in .outside?   then "outside the transcript"
        in .intron?    then "in an intron"
        in .utr5?      then "in the 5' UTR"
        in .utr3?      then "in the 3' UTR"
        in .noncoding? then "in a noncoding transcript"
        in .cds?       then "in a partial codon"
        end
      end
    end

    # A gene: transcripts that share a locus.
    class Gene
      getter id : String
      getter symbol : String?
      getter chrom : String
      getter strand : Strand
      getter transcripts : Slice(Transcript)
      getter attributes : Hash(String, String)

      # Raises `ArgumentError` for no transcripts, or one on another
      # chromosome or strand.
      def initialize(@id : String, transcripts : Enumerable(Transcript), *, @symbol : String? = nil,
                     @attributes : Hash(String, String) = {} of String => String)
        list = transcripts.to_a
        raise ArgumentError.new("Gene #{@id} has no transcripts") if list.empty?
        @chrom = list.first.chrom
        @strand = list.first.strand
        list.each do |tx|
          unless tx.chrom == @chrom && tx.strand == @strand
            raise ArgumentError.new("Transcript #{tx.id} (#{tx.chrom}#{tx.strand.symbol}) does not match gene #{@id} (#{@chrom}#{@strand.symbol})")
          end
        end
        @transcripts = Bio.read_only(list)
      end

      # The smallest span covering every transcript.
      def span : Span
        Span.new(@transcripts.min_of(&.span.start), @transcripts.max_of(&.span.stop), strand: @strand)
      end

      # The transcript with the longest CDS, else the longest mRNA; ties go to
      # the earlier one.
      def canonical : Transcript
        @transcripts.max_by { |tx| {tx.cds_size, tx.mrna_size} }
      end

      def []?(id : String) : Transcript?
        @transcripts.find { |tx| tx.id == id }
      end

      # Raises `KeyError`.
      def [](id : String) : Transcript
        self[id]? || raise KeyError.new("Gene #{@id} has no transcript #{id}")
      end
    end

    # A chromosome (or contig) and its genes, sorted by start.
    class Chromosome
      getter name : String
      getter length : Int64?
      getter genes : Slice(Gene)

      # Raises `ArgumentError` for a gene on another chromosome or past
      # *length*.
      def initialize(@name : String, genes : Enumerable(Gene), @length : Int64? = nil)
        list = genes.to_a.sort_by! { |gene| {gene.span.start, gene.id} }
        list.each do |gene|
          raise ArgumentError.new("Gene #{gene.id} is on #{gene.chrom}, not #{@name}") unless gene.chrom == @name
          if (length = @length) && gene.span.stop > length
            raise ArgumentError.new("Gene #{gene.id} ends at #{gene.span.stop}, past #{@name} of #{length} bases")
          end
        end
        @genes = Bio.read_only(list)
      end

      # Genes overlapping the genomic *position*.
      def genes_at(position : Int) : Array(Gene)
        @genes.select(&.span.includes?(position))
      end

      # Genes overlapping *span* (half-open).
      def genes_overlapping(span : Span) : Array(Gene)
        @genes.select { |gene| gene.span.start < span.stop && span.start < gene.span.stop }
      end

      def []?(id : String) : Gene?
        @genes.find { |gene| gene.id == id }
      end

      # Raises `KeyError`.
      def [](id : String) : Gene
        self[id]? || raise KeyError.new("#{@name} has no gene #{id}")
      end

      def transcripts : Array(Transcript)
        @genes.flat_map(&.transcripts.to_a)
      end
    end

    # Chromosomes built from a set of transcripts.
    class Annotation
      getter chromosomes : Hash(String, Chromosome)

      # Groups *transcripts* into genes by *gene_ids* (a transcript id → gene id
      # map; a transcript not in it is its own gene) and genes into
      # chromosomes, in order of first appearance.
      #
      # *lengths* gives chromosome sizes, by name.
      def self.from_transcripts(transcripts : Enumerable(Transcript), gene_ids : Hash(String, String) = {} of String => String,
                                symbols : Hash(String, String) = {} of String => String,
                                lengths : Hash(String, Int64) = {} of String => Int64) : Annotation
        by_gene = {} of {String, String, Strand} => Array(Transcript)
        transcripts.each do |tx|
          gene_id = gene_ids[tx.id]? || tx.id
          (by_gene[{tx.chrom, gene_id, tx.strand}] ||= [] of Transcript) << tx
        end
        genes = {} of String => Array(Gene)
        by_gene.each do |(chrom, gene_id, _), list|
          (genes[chrom] ||= [] of Gene) << Gene.new(gene_id, list, symbol: symbols[gene_id]?)
        end
        chromosomes = {} of String => Chromosome
        genes.each { |chrom, list| chromosomes[chrom] = Chromosome.new(chrom, list, lengths[chrom]?) }
        new(chromosomes)
      end

      def initialize(@chromosomes : Hash(String, Chromosome))
      end

      def [](name : String) : Chromosome
        @chromosomes[name]
      end

      def []?(name : String) : Chromosome?
        @chromosomes[name]?
      end

      def genes : Array(Gene)
        @chromosomes.values.flat_map(&.genes.to_a)
      end

      def transcripts : Array(Transcript)
        @chromosomes.values.flat_map(&.transcripts)
      end

      def transcript?(id : String) : Transcript?
        transcripts.find { |tx| tx.id == id }
      end
    end

    # :nodoc:
    def self.na(source : Sequence::NA | Sequence | String) : Sequence::NA
      case source
      in Sequence::NA then source
      in Sequence     then Sequence::NA.new(source.seq)
      in String       then Sequence::NA.new(source)
      end
    end
  end
end
