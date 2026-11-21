require "../data/na"
require "../sequence/na"
require "./string_formatting"

module Bio
  module RestrictionEnzyme
    # One strand of a recognition site with its cuts, read 5' to 3'.
    #
    # Cuts are given in *enzyme notation*: a cut at `n > 0` is after the
    # `n`th base of the pattern, and a cut at `-n` is `n` bases before the
    # first base (there is no cut 0). They can also be written into the
    # pattern with `^`.
    #
    # ```
    # strand = Bio::RestrictionEnzyme::SingleStrand.new("gata", -2, 1, 3)
    # strand.pattern                                                      # => "nngata"
    # strand.with_cut_symbols                                             # => "n^ng^at^a"
    # strand.cut_locations_in_enzyme_notation                             # => [-2, 1, 3]
    # strand.cut_locations                                                # => [0, 2, 4]
    # Bio::RestrictionEnzyme::SingleStrand.new("ga^rr^act").cut_locations # => [1, 3]
    # ```
    #
    # `#pattern` pads the stripped pattern with `n` so that every cut falls
    # between two of its bases; `#cut_locations` are zero-based indexes into
    # it, each the base just before a cut.
    #
    # ## Differences from BioRuby
    #
    # BioRuby's `SingleStrand` is a `Bio::Sequence::NA` (a `String`); this
    # one holds `#pattern` and is not a string. The pattern is checked: it
    # must be IUPAC nucleotide codes (BioRuby also took `x`), with no two cut
    # symbols together and no cut list next to cut symbols.
    class SingleStrand
      # A sorted list of distinct cuts in enzyme notation.
      #
      # ```
      # cuts = Bio::RestrictionEnzyme::SingleStrand::CutLocationsInEnzymeNotation.new(7, 1, 3)
      # cuts.to_a           # => [1, 3, 7]
      # cuts.to_array_index # => [0, 2, 6]
      # ```
      struct CutLocationsInEnzymeNotation
        include Indexable(Int32)

        @cuts : Array(Int32)

        # Raises `ArgumentError` for a cut at 0 or a repeated cut.
        def initialize(cuts : Enumerable(Int32))
          list = cuts.to_a
          raise ArgumentError.new("Cut locations contain a duplicate: #{list}") unless list.uniq.size == list.size
          raise ArgumentError.new("Cut location 0 has no meaning in enzyme notation: #{list}") if list.includes?(0)
          @cuts = list.sort
        end

        def self.new(*cuts : Int32) : self
          list = [] of Int32
          cuts.each { |cut| list << cut }
          new(list)
        end

        # Reads the cuts from a pattern written with cut symbols, such as
        # `"n^ng^arraxt^n"`. Raises `ArgumentError` if it has no bases but
        # `n`.
        def self.new(pattern : String) : self
          bases = pattern.delete(CUT_SYMBOL)
          first = bases.each_char.index { |char| char != 'n' } || raise ArgumentError.new("Pattern has no bases: #{pattern.inspect}")
          position = -first
          cuts = [] of Int32
          pattern.each_char do |char|
            if char == CUT_SYMBOL
              cuts << (position <= 0 ? position - 1 : position)
            else
              position += 1
            end
          end
          new(cuts)
        end

        def size : Int32
          @cuts.size
        end

        def unsafe_fetch(index : Int) : Int32
          @cuts.unsafe_fetch(index)
        end

        # The first cut, or `nil` without cuts.
        def min : Int32?
          @cuts.first?
        end

        # The last cut, or `nil` without cuts.
        def max : Int32?
          @cuts.last?
        end

        # The cuts as zero-based indexes into the padded pattern: the base
        # before each cut.
        def to_array_index : Array(Int32)
          low = min || return [] of Int32
          if low < 0
            @cuts.map { |cut| (cut < 0 ? cut : cut - 1) + low.abs }
          else
            @cuts.map { |cut| cut - 1 }
          end
        end
      end

      # The pattern without padding or cut symbols, in lower case.
      getter stripped : String
      # The pattern padded with `n` to reach every cut.
      getter pattern : String
      # The cuts in enzyme notation.
      getter cut_locations_in_enzyme_notation : CutLocationsInEnzymeNotation
      # The cuts as zero-based indexes into `#pattern`.
      getter cut_locations : Array(Int32)

      # A strand of *sequence* (case-insensitive, with optional `n` padding)
      # with the cuts *cuts*.
      #
      # Raises `ArgumentError` if *sequence* holds a character that is not a
      # nucleotide code or cut symbol, two cut symbols together, or both cut
      # symbols and *cuts*.
      def initialize(sequence : String | Sequence::NA, cuts : CutLocationsInEnzymeNotation | Enumerable(Int32))
        text = sequence.to_s.downcase
        validate(text)
        if text.includes?(CUT_SYMBOL)
          unless cuts.empty?
            raise ArgumentError.new("Pattern #{text.inspect} has cut symbols and cut locations #{cuts.to_a}")
          end
          @cut_locations_in_enzyme_notation = CutLocationsInEnzymeNotation.new(StringFormatting.strip_padding(text))
        else
          @cut_locations_in_enzyme_notation =
            cuts.is_a?(CutLocationsInEnzymeNotation) ? cuts : CutLocationsInEnzymeNotation.new(cuts)
        end
        @stripped = StringFormatting.strip_cuts_and_padding(text)
        @pattern = padded
        @cut_locations = @cut_locations_in_enzyme_notation.to_array_index
      end

      # A strand with the cuts written into *sequence*, or none.
      def self.new(sequence : String | Sequence::NA) : self
        new(sequence, [] of Int32)
      end

      # A strand with the cuts *cuts*.
      def self.new(sequence : String | Sequence::NA, *cuts : Int32) : self
        list = [] of Int32
        cuts.each { |cut| list << cut }
        new(sequence, list)
      end

      # The direction the strand is read in: `{5, 3}`.
      def orientation : {Int32, Int32}
        {5, 3}
      end

      # Returns `true` if the stripped pattern is its own reverse complement.
      def palindromic? : Bool
        Sequence::NA.new(@stripped).reverse_complement.seq == @stripped
      end

      # `#pattern` with a cut symbol at each cut: `"n^ng^at^a"`.
      def with_cut_symbols : String
        String.build(@pattern.bytesize + @cut_locations.size) do |io|
          @pattern.each_char_with_index do |char, index|
            io << char
            io << CUT_SYMBOL if @cut_locations.includes?(index)
          end
        end
      end

      # `#with_cut_symbols` with spaces between uncut bases: `"n^n g^a t^a"`.
      def with_spaces : String
        StringFormatting.add_spacing(with_cut_symbols)
      end

      # A regular expression matching `#pattern`, with ambiguity codes as
      # character classes.
      def to_re : Regex
        NucleicAcid.to_re(@pattern)
      end

      # Writes `#pattern`.
      def to_s(io : IO) : Nil
        io << @pattern
      end

      def inspect(io : IO) : Nil
        io << "#<" << self.class.name << ' ' << with_cut_symbols << '>'
      end

      def ==(other : SingleStrand) : Bool
        self.class == other.class && @pattern == other.pattern &&
          @cut_locations_in_enzyme_notation == other.cut_locations_in_enzyme_notation
      end

      private def padded : String
        low = @cut_locations_in_enzyme_notation.min
        high = @cut_locations_in_enzyme_notation.max
        return @stripped unless low && high
        left = low < 0 ? "n" * low.abs : ""
        right = high >= @stripped.size ? "n" * (high - @stripped.size + 1) : ""
        left + @stripped + right
      end

      private def validate(text : String) : Nil
        if text.includes?("#{CUT_SYMBOL}#{CUT_SYMBOL}")
          raise ArgumentError.new("Pattern #{text.inspect} has two cut symbols together")
        end
        text.each_char do |char|
          next if char == CUT_SYMBOL || NucleicAcid.valid?(char)
          raise ArgumentError.new("Pattern #{text.inspect} has #{char.inspect}, which is not a nucleotide code")
        end
        raise ArgumentError.new("Pattern has no bases") if text.delete(CUT_SYMBOL).empty?
      end
    end

    # The complementary strand of a recognition site: a `SingleStrand` read
    # 3' to 5', in the same columns as the primary strand.
    class SingleStrandComplement < SingleStrand
      # The direction the strand is read in: `{3, 5}`.
      def orientation : {Int32, Int32}
        {3, 5}
      end
    end
  end
end
