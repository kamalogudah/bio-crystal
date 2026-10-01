require "../data/aa"
require "./common"

module Bio
  class Sequence
    # An amino acid sequence, ported from BioRuby's `Bio::Sequence::AA`.
    #
    # ```
    # aa = Bio::Sequence::AA.new("mkv\nlaa")
    # aa.seq               # => "MKVLAA"
    # aa.codes             # => ["Met", "Lys", "Val", "Leu", "Ala", "Ala"]
    # aa.names.first       # => "methionine"
    # aa.molecular_weight  # => 631.825
    # aa.to_re =~ "MKVLAA" # => 0
    # ```
    #
    # The constructor removes spaces, tabs, and line breaks and upper-cases
    # the residues, as BioRuby does; it does not reject other symbols. The
    # `Common` operations (`subseq`, `window_search`, `composition`, ...)
    # apply too.
    #
    # BioRuby's `AA` is a mutable `String` subclass. This one is an immutable
    # value wrapping a `String`: it is not a `String`, every method returns a
    # new value, and there are no `!` methods. `#seq` and `#to_s` give the
    # residues.
    struct AA
      include Common

      # The normalized residues.
      getter seq : String

      def initialize(seq : String)
        @seq = Common.normalize(seq, upcase: true)
      end

      def_equals_and_hash @seq

      # Returns *count* residues from the zero-based *start*. Raises
      # `IndexError` if *start* is outside the sequence.
      def [](start : Int, count : Int) : AA
        AA.new(@seq.byte_slice(start, count))
      end

      # Returns the weight of the peptide (see `Bio::AminoAcid.weight(String)`).
      # Raises `ArgumentError` for a residue without a weight, such as `X`,
      # `B`, or the stop `*`.
      def molecular_weight : Float64
        AminoAcid.weight(@seq)
      end

      # Returns a `Regex` that matches the peptides this sequence stands for,
      # expanding `B`, `Z`, `J`, and `X` (see `Bio::AminoAcid.to_re`).
      def to_re : Regex
        AminoAcid.to_re(@seq)
      end

      # Returns the three-letter code of each residue: `["Met", "Lys"]` for
      # `"MK"`. Raises `ArgumentError` for a symbol that is not an amino acid,
      # including `*`; BioRuby gives `nil` for it.
      def codes : Array(String)
        @seq.each_char.map { |char| AminoAcid.to_3(char) }.to_a
      end

      # Returns the name of each residue: `["methionine", "lysine"]` for
      # `"MK"`. Raises like `#codes`.
      def names : Array(String)
        @seq.each_char.map { |char| AminoAcid.name(char) }.to_a
      end

      private def derived(residues : String) : AA
        AA.new(residues)
      end

      private def reverse_complement_residues(residues : String) : String
        raise ArgumentError.new("An amino acid sequence has no reverse strand")
      end
    end
  end
end
