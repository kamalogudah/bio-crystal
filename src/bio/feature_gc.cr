require "./coordinates"
require "./location"
require "./feature"
require "./sequence"
require "./gene_model"

module Bio
  # GC statistics of features, spans, and transcript parts.
  #
  # ```
  # chrom = Bio::Sequence::NA.new("aagcgcttatgcatgcaaaa")
  # stats = Bio::FeatureGC.of(chrom, Bio::Span.new(2, 8))
  # stats.length                                                                 # => 6
  # stats.gc                                                                     # => 5
  # stats.gc_fraction                                                            # => 0.8333333333333334
  # Bio::FeatureGC.of(chrom, Bio::Feature.new("CDS", "join(1..4,9..12)")).length # => 8
  # ```
  #
  # ## Counting
  #
  # A base is counted case-insensitively: `g` and `c` as GC; `a`, `t`, and
  # `u` as AT; anything else (`n`, IUPAC ambiguity codes, gaps) as `other`.
  # `gc_fraction` is `gc / (gc + at)`, `nil` when nothing is counted, so it
  # agrees with `Bio::Sequence::NA#gc_content`. Spliced features (`join`,
  # `complement`) are counted over their residues in biological order;
  # `complement` swaps G and C with each other, so the count does not change.
  #
  # `gc3` is the GC fraction of the third base of each complete codon, over
  # the CDS read in frame after the `phase`.
  module FeatureGC
    struct Stats
      getter length : Int64
      getter gc : Int64
      getter at : Int64
      getter other : Int64

      def initialize(@length, @gc, @at, @other)
      end

      def gc_fraction : Float64?
        total = @gc + @at
        total == 0 ? nil : @gc.to_f / total
      end

      def gc_percent : Float64?
        gc_fraction.try { |f| f * 100 }
      end

      # Sums of two sets of counts.
      def +(other : Stats) : Stats
        Stats.new(@length + other.length, @gc + other.gc, @at + other.at, @other + other.other)
      end

      # The counts of *residues*.
      def self.count(residues : String) : Stats
        gc = at = other = 0_i64
        residues.each_byte do |byte|
          case byte | 0x20_u8
          when 'g'.ord, 'c'.ord          then gc += 1
          when 'a'.ord, 't'.ord, 'u'.ord then at += 1
          else                                other += 1
          end
        end
        new(residues.bytesize.to_i64, gc, at, other)
      end

      def self.empty : Stats
        new(0_i64, 0_i64, 0_i64, 0_i64)
      end
    end

    # The statistics of *spans* of *sequence*, in the order given.
    #
    # Raises `IndexError` for a span past the sequence, and `ArgumentError`
    # for a remote span.
    def self.of(sequence : Sequence::NA | Sequence | String, spans : Enumerable(Span)) : Stats
      Stats.count(GeneModel.na(sequence).splice(spans).seq)
    end

    # :ditto:
    def self.of(sequence : Sequence::NA | Sequence | String, span : Span) : Stats
      of(sequence, {span})
    end

    # :ditto:
    def self.of(sequence : Sequence::NA | Sequence | String, locations : Locations) : Stats
      of(sequence, locations.spans)
    end

    # :ditto: The feature's `position` is parsed.
    def self.of(sequence : Sequence::NA | Sequence | String, feature : Feature) : Stats
      of(sequence, feature.locations)
    end

    # The statistics of every feature of *record*, with the feature.
    def self.each_feature(record : Sequence, & : Feature, Stats ->) : Nil
      record.features.each { |feature| yield feature, of(record, feature) }
    end

    # GC at the third codon positions of *transcript*'s CDS in *chromosome*,
    # or `nil` for a noncoding transcript.
    def self.gc3(transcript : GeneModel::Transcript, chromosome : Sequence::NA | Sequence | String) : Stats?
      return unless transcript.coding?
      cds = transcript.cds_sequence(chromosome).seq
      codons = (cds.bytesize - transcript.phase) // 3
      thirds = String.build(codons) do |io|
        codons.times { |i| io << cds.byte_at(transcript.phase + 3 * i + 2).unsafe_chr }
      end
      Stats.count(thirds)
    end

    # The statistics of each part of a transcript.
    struct TranscriptReport
      getter exons : Stats
      getter introns : Stats
      getter cds : Stats?
      getter utr5 : Stats?
      getter utr3 : Stats?
      getter gc3 : Stats?
      getter mrna : Stats

      def initialize(@exons, @introns, @cds, @utr5, @utr3, @gc3, @mrna)
      end
    end

    def self.report(transcript : GeneModel::Transcript, chromosome : Sequence::NA | Sequence | String) : TranscriptReport
      na = GeneModel.na(chromosome)
      stats = ->(spans : Array(Span)) { spans.empty? ? Stats.empty : of(na, spans) }
      coding = transcript.coding?
      TranscriptReport.new(
        exons: stats.call(transcript.exons.to_a),
        introns: stats.call(transcript.introns),
        cds: coding ? stats.call(transcript.cds_spans) : nil,
        utr5: coding ? stats.call(transcript.utr5) : nil,
        utr3: coding ? stats.call(transcript.utr3) : nil,
        gc3: gc3(transcript, na),
        mrna: Stats.count(transcript.mrna(na).seq))
    end
  end
end
