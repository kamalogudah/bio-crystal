require "../db/rebase"
require "./single_strand"

module Bio
  module RestrictionEnzyme
    # A restriction enzyme: a recognition site on both strands and where it
    # cuts each one.
    #
    # ```
    # ecori = Bio::RestrictionEnzyme::DoubleStranded.new("g^aattc")
    # ecori.primary.with_cut_symbols    # => "g^aattc"
    # ecori.complement.with_cut_symbols # => "cttaa^g"
    # ecori.cut_locations.to_a          # => [{0, 4}]
    # ecori.sticky?                     # => true
    #
    # bbvi = Bio::RestrictionEnzyme::DoubleStranded.new("gcagc", {13, 17})
    # bbvi.primary.with_cut_symbols # => "gcagcnnnnnnnn^n"
    # ```
    #
    # An enzyme is built from a pattern with cut symbols, which assumes the
    # complementary strand is cut symmetrically, as for a palindromic site;
    # from a pattern and cut pairs in enzyme notation (see `SingleStrand`),
    # `{primary, complement}`, one per double-stranded cut; or from a
    # `Bio::REBASE::Enzyme`. `Bio::RestrictionEnzyme.new` does the same and
    # also looks enzymes up by name in a `Bio::REBASE`.
    #
    # Both strands are written in the same columns: the complement is the
    # base-by-base complement of the primary strand, read 3' to 5'.
    #
    # ## Differences from BioRuby
    #
    # * Names are looked up in a `Bio::REBASE` read from local files
    #   (`Bio::RestrictionEnzyme.new(rebase, "EcoRI")`); no enzyme list is
    #   bundled.
    # * Every cut pair needs a cut on each strand; a pair with one missing
    #   raises `ArgumentError` (BioRuby failed later with `NoMethodError`).
    # * A REBASE entry with a different number of cuts on each strand raises
    #   `ArgumentError` (BioRuby: `IndexError`).
    class DoubleStranded
      # A cut on the primary and the complementary strand, as zero-based
      # indexes into the aligned strands; `nil` for no cut. Negative values
      # raise `ArgumentError`, as does a pair with no cut.
      struct CutLocationPair
        getter primary : Int32?
        getter complement : Int32?

        def initialize(@primary : Int32?, @complement : Int32? = nil)
          if {@primary, @complement}.any? { |cut| cut && cut < 0 }
            raise ArgumentError.new("Array indexes cannot be negative: #{to_a}")
          end
          raise ArgumentError.new("Neither strand has a cut") if @primary.nil? && @complement.nil?
        end

        # The pair `range.begin`, `range.end`.
        def self.new(range : ::Range(Int32, Int32)) : self
          new(range.begin, range.end)
        end

        # The pair in an array of one or two elements.
        def self.new(pair : Array(Int32) | Array(Int32?)) : self
          raise ArgumentError.new("A cut pair has one or two elements, not #{pair.size}") unless pair.size.in?(1, 2)
          new(pair[0], pair[1]?)
        end

        # `[primary, complement]`.
        def to_a : Array(Int32?)
          [@primary, @complement]
        end
      end

      # A cut on the primary and the complementary strand in enzyme notation
      # (see `SingleStrand`); `nil` for no cut. A cut at 0 raises
      # `ArgumentError`, as does a pair with no cut.
      struct CutLocationPairInEnzymeNotation
        getter primary : Int32?
        getter complement : Int32?

        def initialize(@primary : Int32?, @complement : Int32? = nil)
          if @primary == 0 || @complement == 0
            raise ArgumentError.new("Cut location 0 has no meaning in enzyme notation: #{to_a}")
          end
          raise ArgumentError.new("Neither strand has a cut") if @primary.nil? && @complement.nil?
        end

        # The pair `range.begin`, `range.end`.
        def self.new(range : ::Range(Int32, Int32)) : self
          new(range.begin, range.end)
        end

        # The pair in an array of one or two elements.
        def self.new(pair : Array(Int32) | Array(Int32?)) : self
          raise ArgumentError.new("A cut pair has one or two elements, not #{pair.size}") unless pair.size.in?(1, 2)
          new(pair[0], pair[1]?)
        end

        # :ditto:
        def self.new(pair : Tuple) : self
          raise ArgumentError.new("A cut pair has one or two elements, not #{pair.size}") unless pair.size.in?(1, 2)
          new(pair[0].as(Int32?), pair[1]?.as(Int32?))
        end

        # `[primary, complement]`.
        def to_a : Array(Int32?)
          [@primary, @complement]
        end
      end

      # The cut pairs of an enzyme as zero-based indexes into its aligned
      # strands.
      struct CutLocations
        include Indexable(CutLocationPair)

        @pairs : Array(CutLocationPair)

        def initialize(pairs : Enumerable(CutLocationPair))
          @pairs = pairs.to_a
        end

        def self.new(*pairs : CutLocationPair) : self
          new(pairs.to_a)
        end

        def size : Int32
          @pairs.size
        end

        def unsafe_fetch(index : Int) : CutLocationPair
          @pairs.unsafe_fetch(index)
        end

        # The primary cut of each pair.
        def primary : Array(Int32?)
          @pairs.map(&.primary)
        end

        # The complementary cut of each pair.
        def complement : Array(Int32?)
          @pairs.map(&.complement)
        end

        # Each pair as `{primary, complement}`.
        def to_a : Array({Int32?, Int32?})
          @pairs.map { |pair| {pair.primary, pair.complement} }
        end
      end

      # The cut pairs of an enzyme in enzyme notation.
      struct CutLocationsInEnzymeNotation
        include Indexable(CutLocationPairInEnzymeNotation)

        @pairs : Array(CutLocationPairInEnzymeNotation)

        def initialize(pairs : Enumerable(CutLocationPairInEnzymeNotation))
          @pairs = pairs.to_a
        end

        def self.new(*pairs : CutLocationPairInEnzymeNotation) : self
          new(pairs.to_a)
        end

        def size : Int32
          @pairs.size
        end

        def unsafe_fetch(index : Int) : CutLocationPairInEnzymeNotation
          @pairs.unsafe_fetch(index)
        end

        # The primary cut of each pair.
        def primary : Array(Int32?)
          @pairs.map(&.primary)
        end

        # The complementary cut of each pair.
        def complement : Array(Int32?)
          @pairs.map(&.complement)
        end

        # Each pair as `{primary, complement}`.
        def to_a : Array({Int32?, Int32?})
          @pairs.map { |pair| {pair.primary, pair.complement} }
        end

        # The primary cuts as indexes into the aligned strands, which start
        # at the leftmost cut on either strand.
        def primary_to_array_index : Array(Int32?)
          to_array_index(primary)
        end

        # The complementary cuts as indexes into the aligned strands.
        def complement_to_array_index : Array(Int32?)
          to_array_index(complement)
        end

        # The pairs as indexes into the aligned strands.
        def to_array_index : CutLocations
          pairs = primary_to_array_index.zip(complement_to_array_index).map do |(primary, complement)|
            CutLocationPair.new(primary, complement)
          end
          CutLocations.new(pairs)
        end

        private def to_array_index(cuts : Array(Int32?)) : Array(Int32?)
          minimum = (primary + complement).compact.min?
          return [] of Int32? unless minimum
          shift = minimum < 0 ? minimum.abs : 0
          cuts.map { |cut| cut.try { |value| (value < 0 ? value : value - 1) + shift } }
        end
      end

      # Lines up two strands of a recognition site, padding them with `n` to
      # the same length.
      #
      # ```
      # aligned = Bio::RestrictionEnzyme::DoubleStranded::AlignedStrands.align("gattacannn", "nnctaatgt")
      # aligned.primary    # => "nngattacannn"
      # aligned.complement # => "nnctaatgtnnn"
      # ```
      module AlignedStrands
        # Two aligned strands.
        record Result, primary : String, complement : String

        # Pads *a* and *b* with the larger padding of the two on each side.
        # Raises `ArgumentError` if they differ in length without padding.
        def self.align(a : String | SingleStrand, b : String | SingleStrand) : Result
          a, b = a.to_s, b.to_s
          validate(a, b)
          left = {StringFormatting.left_padding(a), StringFormatting.left_padding(b)}.max_by(&.size)
          right = {StringFormatting.right_padding(a), StringFormatting.right_padding(b)}.max_by(&.size)
          Result.new(left + StringFormatting.strip_padding(a) + right,
            left + StringFormatting.strip_padding(b) + right)
        end

        # Like `.align`, with cut symbols after the indexes *a_cuts* of *a*
        # and *b_cuts* of *b*, and spaces between uncut bases.
        def self.align_with_cuts(a : String | SingleStrand, b : String | SingleStrand,
                                 a_cuts : Enumerable(Int32), b_cuts : Enumerable(Int32)) : Result
          a, b = a.to_s, b.to_s
          validate(a, b)
          a_left, a_right = StringFormatting.left_padding(a), StringFormatting.right_padding(a)
          b_left, b_right = StringFormatting.left_padding(b), StringFormatting.right_padding(b)
          left_diff = a_left.size - b_left.size
          right_diff = a_right.size - b_right.size
          if right_diff > 0
            b_right += "n" * right_diff
          else
            a_right += "n" * right_diff.abs
          end
          a_adjust = b_adjust = 0
          if left_diff > 0
            b_left += "n" * left_diff
            b_adjust = left_diff
          else
            a_left += "n" * left_diff.abs
            a_adjust = left_diff.abs
          end
          a = a_left + StringFormatting.strip_padding(a) + a_right
          b = b_left + StringFormatting.strip_padding(b) + b_right
          Result.new(StringFormatting.add_spacing(insert_cuts(a, a_cuts, a_adjust)),
            StringFormatting.add_spacing(insert_cuts(b, b_cuts, b_adjust)))
        end

        private def self.insert_cuts(strand : String, cuts : Enumerable(Int32), adjust : Int32) : String
          chars = strand.chars
          cuts.to_a.sort!.reverse_each { |cut| chars.insert(cut + 1 + adjust, CUT_SYMBOL) }
          chars.join
        end

        private def self.validate(a : String, b : String) : Nil
          stripped_a, stripped_b = StringFormatting.strip_padding(a), StringFormatting.strip_padding(b)
          return if stripped_a.size == stripped_b.size
          raise ArgumentError.new("Strands #{stripped_a.inspect} and #{stripped_b.inspect} differ in length")
        end
      end

      # The enzyme name, or `nil` for one built from a pattern.
      getter name : String?
      # The primary (5' to 3') strand.
      getter primary : SingleStrand
      # The complementary strand, in the primary strand's columns.
      getter complement : SingleStrandComplement
      # The cut pairs as indexes into `#aligned_strands`.
      getter cut_locations : CutLocations
      # The cut pairs in enzyme notation.
      getter cut_locations_in_enzyme_notation : CutLocationsInEnzymeNotation

      # An enzyme cutting *pattern* at *pairs*, or at the cut symbols written
      # into *pattern*.
      #
      # Raises `ArgumentError` for an invalid pattern, both cut symbols and
      # *pairs*, a pair without a cut on each strand, or a repeated cut.
      def initialize(pattern : String | Sequence::NA, pairs : Enumerable(CutLocationPairInEnzymeNotation),
                     *, @name : String? = nil)
        text = pattern.to_s.downcase
        if text.includes?(CUT_SYMBOL)
          raise ArgumentError.new("Pattern #{text.inspect} has cut symbols and cut pairs") unless pairs.empty?
          primary_cuts = SingleStrand::CutLocationsInEnzymeNotation.new(StringFormatting.strip_padding(text))
          text = StringFormatting.strip_cuts_and_padding(text)
          length = text.size
          pairs = primary_cuts.map do |cut|
            CutLocationPairInEnzymeNotation.new(cut, cut >= length || cut < 1 ? length - cut - 1 : length - cut)
          end
        end
        @cut_locations_in_enzyme_notation = CutLocationsInEnzymeNotation.new(pairs)
        @cut_locations = @cut_locations_in_enzyme_notation.to_array_index
        primary_cuts = @cut_locations_in_enzyme_notation.primary
        complement_cuts = @cut_locations_in_enzyme_notation.complement
        if primary_cuts.includes?(nil) || complement_cuts.includes?(nil)
          raise ArgumentError.new("Each cut pair needs a cut on both strands: #{@cut_locations_in_enzyme_notation.to_a}")
        end
        @primary = SingleStrand.new(text, primary_cuts.compact)
        @complement = SingleStrandComplement.new(Sequence::NA.new(text).forward_complement, complement_cuts.compact)
        @index_pairs = @cut_locations.compact_map do |pair|
          primary, complement = pair.primary, pair.complement
          {primary, complement} if primary && complement
        end
      end

      # :nodoc:
      # `#cut_locations` as `{primary, complement}` tuples; every pair has
      # both cuts.
      getter index_pairs : Array({Int32, Int32})

      # An enzyme cutting *pattern* at the cut pairs *pairs*: each a
      # `CutLocationPairInEnzymeNotation`, a `{primary, complement}` tuple, a
      # two-element array, or a range.
      def self.new(pattern : String | Sequence::NA, *pairs, name : String? = nil) : self
        list = [] of CutLocationPairInEnzymeNotation
        pairs.each do |pair|
          list << (pair.is_a?(CutLocationPairInEnzymeNotation) ? pair : CutLocationPairInEnzymeNotation.new(pair))
        end
        new(pattern, list, name: name)
      end

      # The enzyme of a REBASE entry: its pattern and cuts, pairing the
      # first cuts on each strand and then the second. Raises
      # `ArgumentError` if the strands have different numbers of cuts.
      def self.new(enzyme : REBASE::Enzyme) : self
        primary = enzyme.primary_strand_cuts
        complement = enzyme.complementary_strand_cuts
        unless primary.size == complement.size
          raise ArgumentError.new("#{enzyme.name} cuts the strands a different number of times: #{primary}, #{complement}")
        end
        pairs = primary.zip(complement).map { |(p, c)| CutLocationPairInEnzymeNotation.new(p, c) }
        new(enzyme.pattern, pairs, name: enzyme.name)
      end

      # The two strands padded to the same length.
      def aligned_strands : AlignedStrands::Result
        AlignedStrands.align(@primary.pattern, @complement.pattern)
      end

      # The aligned strands with cut symbols and spaces.
      #
      # ```
      # Bio::RestrictionEnzyme::DoubleStranded.new("g^aattc").aligned_strands_with_cuts
      # # => Result(primary: "g^a a t t c", complement: "c t t a a^g")
      # ```
      def aligned_strands_with_cuts : AlignedStrands::Result
        AlignedStrands.align_with_cuts(@primary.pattern, @complement.pattern, @primary.cut_locations,
          @complement.cut_locations)
      end

      # Returns `true` if the cuts on the two strands are in the same columns,
      # leaving blunt ends. An enzyme without cuts counts as blunt, as in
      # BioRuby.
      def blunt? : Bool
        aligned = aligned_strands_with_cuts
        aligned.primary.split(CUT_SYMBOL).map(&.size) == aligned.complement.split(CUT_SYMBOL).map(&.size)
      end

      # Returns `true` unless `#blunt?`.
      def sticky? : Bool
        !blunt?
      end

      # Returns `true` if the aligned recognition site is its own reverse
      # complement, so it reads the same on both strands.
      def palindromic? : Bool
        site = aligned_strands.primary
        Sequence::NA.new(site).reverse_complement.seq == site
      end

      # Writes the name, or the primary strand with cut symbols.
      def to_s(io : IO) : Nil
        io << (@name || @primary.with_cut_symbols)
      end

      def inspect(io : IO) : Nil
        io << "#<Bio::RestrictionEnzyme::DoubleStranded "
        io << @name << ' ' if @name
        io << @primary.with_cut_symbols << " / " << @complement.with_cut_symbols << '>'
      end
    end
  end
end
