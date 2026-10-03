require "../data/na"
require "../data/codon_table"
require "./common"
require "./aa"

module Bio
  class Sequence
    # A nucleic acid sequence (DNA or RNA), ported from BioRuby's
    # `Bio::Sequence::NA`.
    #
    # ```
    # na = Bio::Sequence::NA.new("ATGCAT GCAAAA")
    # na.seq                    # => "atgcatgcaaaa"
    # na.reverse_complement.seq # => "ttttgcatgcat"
    # na.translate.seq          # => "MHAK"
    # na.translate(2).seq       # => "CMQ"
    # na.translate(4).seq       # => "FCMH" (frame 1 of the reverse strand)
    # na.gc_percent             # => 33
    # na.rna.seq                # => "augcaugcaaaa"
    # ```
    #
    # The constructor removes spaces, tabs, and line breaks and lower-cases
    # the residues, as BioRuby does; it does not reject other symbols, and
    # `#illegal_bases` lists them. A sequence holding `u` is RNA: complements
    # then pair `a` with `u`. The `Common` operations (`subseq`,
    # `window_search`, `composition`, `splice`, ...) apply too.
    #
    # ## Differences from BioRuby
    #
    # * BioRuby's `NA` is a mutable `String` subclass. This one is an
    #   immutable value wrapping a `String`: it is not a `String`, every
    #   method returns a new value, and there are no `!` methods
    #   (`complement!`, `dna!`, ...). `#seq` and `#to_s` give the residues.
    # * As in BioRuby, `#complement` is the **reverse** complement; the
    #   base-by-base complement is `#forward_complement`.
    # * `#translate` raises for a frame other than 1 to 6 or -1 to -3, where
    #   BioRuby reads it as frame 1. Ambiguous codons whose bases all give
    #   one residue translate to it (`ctn` is `L`); BioRuby gives the unknown
    #   residue for every codon outside its table.
    # * `#gc_content` and the other ratios are `Float64`, not `Rational`.
    struct NA
      include Common

      # The normalized residues.
      getter seq : String

      def initialize(seq : String)
        @seq = Common.normalize(seq, upcase: false)
      end

      def_equals_and_hash @seq

      # Returns *count* residues from the zero-based *start*. Raises
      # `IndexError` if *start* is outside the sequence.
      def [](start : Int, count : Int) : NA
        NA.new(@seq.byte_slice(start, count))
      end

      # Returns `true` if the sequence holds `u`, so complements pair `a` with
      # `u` and `#molecular_weight` uses ribose.
      def rna? : Bool
        NA.rna?(@seq)
      end

      # Returns the complement of each base, in place order: `"atgr"` gives
      # `"tacy"`. Ambiguity codes complement to their IUPAC partners (see
      # `Bio::NucleicAcid.complement`); gaps and other symbols are kept.
      def forward_complement : NA
        NA.new(NA.complement(@seq, rna?, reverse: false))
      end

      # Returns the reverse complement: the other strand, read 5' to 3'.
      # `reverse_complement.reverse_complement` is the original sequence
      # unless it mixes `t` and `u`.
      def reverse_complement : NA
        NA.new(NA.complement(@seq, rna?, reverse: true))
      end

      # The reverse complement, as in BioRuby. See `#forward_complement` for
      # the base-by-base complement.
      def complement : NA
        reverse_complement
      end

      # Translates the sequence into amino acids with the genetic code
      # *table* (a `Bio::CodonTable` or an NCBI code number).
      #
      # *frame* 1, 2, or 3 starts at the first, second, or third base; 4, 5,
      # and 6 (or -1, -2, and -3) do the same on the reverse complement.
      # Trailing bases that do not fill a codon are ignored. Codons that do
      # not give one residue (such as `nnn`, or a codon with a gap) become
      # *unknown*. Stops become `*`.
      #
      # Raises `ArgumentError` for another frame or a non-ASCII *unknown*,
      # and `KeyError` for an unknown code number.
      #
      # ```
      # na = Bio::Sequence::NA.new("tgaaaa")
      # na.translate.seq                                         # => "*K"
      # na.translate(1, 2).seq                                   # => "WK"
      # na.translate(1, Bio::CodonTable[1].with("tga", 'U')).seq # => "UK"
      # ```
      def translate(frame : Int = 1, table : CodonTable | Int = 1, unknown : Char = 'X') : AA
        AA.new(NA.translate(@seq, frame, table, unknown))
      end

      # Counts each codon of frame 1, ignoring trailing bases.
      #
      # ```
      # Bio::Sequence::NA.new("atgatgc").codon_usage # => {"atg" => 2}
      # ```
      def codon_usage : Hash(String, Int32)
        usage = Hash(String, Int32).new(0)
        (size // 3).times { |i| usage[@seq.byte_slice(3 * i, 3)] += 1 }
        usage
      end

      # Returns the share of `g` and `c` among `a`, `c`, `g`, `t`, and `u`, as
      # a whole percentage rounded down (BioRuby returns an `Integer` too).
      # Ambiguity codes and other symbols are not counted. An empty count
      # gives 0.
      def gc_percent : Int32
        gc, at = gc_and_at
        total = gc + at
        total == 0 ? 0 : (100 * gc // total).to_i32
      end

      # Returns the share of `g` and `c` among `a`, `c`, `g`, `t`, and `u`,
      # from 0.0 to 1.0. Other symbols are not counted. An empty count gives
      # 0.0.
      def gc_content : Float64
        gc, at = gc_and_at
        ratio(gc, gc + at)
      end

      # Returns the share of `a`, `t`, and `u` among `a`, `c`, `g`, `t`, and
      # `u`, from 0.0 to 1.0; 0.0 for an empty count.
      def at_content : Float64
        gc, at = gc_and_at
        ratio(at, gc + at)
      end

      # Returns `(g - c) / (g + c)`, from -1.0 to 1.0; 0.0 without `g` or `c`.
      def gc_skew : Float64
        counts = byte_counts
        g, c = counts['g'.ord], counts['c'.ord]
        ratio(g - c, g + c)
      end

      # Returns `(a - t) / (a + t)`, counting `u` as `t`, from -1.0 to 1.0;
      # 0.0 without `a`, `t`, or `u`.
      def at_skew : Float64
        counts = byte_counts
        a, t = counts['a'.ord], counts['t'.ord] + counts['u'.ord]
        ratio(a - t, a + t)
      end

      # Returns the symbols other than `a`, `c`, `g`, `t`, and `u`, sorted and
      # without repeats. Ambiguity codes such as `n` are listed too.
      def illegal_bases : Array(Char)
        composition.keys.reject(&.in?('a', 'c', 'g', 't', 'u')).sort!
      end

      # Returns the weight of the single-stranded molecule, as DNA, or as RNA
      # when `#rna?` (see `Bio::NucleicAcid.weight(String)`). Raises
      # `ArgumentError` for an ambiguity code or other symbol.
      def molecular_weight : Float64
        NucleicAcid.weight(@seq, rna: rna?)
      end

      # Returns a `Regex` that matches the sequences this one stands for,
      # expanding ambiguity codes (see `Bio::NucleicAcid.to_re`). Raises
      # `ArgumentError` for a symbol that is not a nucleotide code.
      def to_re : Regex
        rna? ? NucleicAcid.to_re(dna.seq, rna: true) : NucleicAcid.to_re(@seq)
      end

      # Returns the name of each base: `["Adenine", "Purine"]` for `"ar"`.
      # Raises `ArgumentError` for a symbol that is not a nucleotide code.
      def names : Array(String)
        @seq.each_char.map { |char| NucleicAcid.name(char) }.to_a
      end

      # Returns the sequence with `u` replaced by `t`.
      def dna : NA
        NA.new(@seq.tr("u", "t"))
      end

      # Returns the sequence with `t` replaced by `u`.
      def rna : NA
        NA.new(@seq.tr("t", "u"))
      end

      private def derived(residues : String) : NA
        NA.new(residues)
      end

      private def reverse_complement_residues(residues : String) : String
        NA.complement(residues, rna?, reverse: true)
      end

      private def gc_and_at : {Int32, Int32}
        counts = byte_counts
        gc = counts['g'.ord] + counts['c'.ord]
        at = counts['a'.ord] + counts['t'.ord] + counts['u'.ord]
        {gc, at}
      end

      private def ratio(part : Int32, whole : Int32) : Float64
        whole == 0 ? 0.0 : part / whole
      end

      # Complement byte of each byte, keeping case; bytes that are not
      # nucleotide codes map to themselves.
      private def self.complement_table(rna : Bool) : StaticArray(UInt8, 256)
        table = StaticArray(UInt8, 256).new(&.to_u8)
        128.times do |byte|
          char = byte.unsafe_chr
          table[byte] = NucleicAcid.complement(char, rna).ord.to_u8 if NucleicAcid.valid?(char)
        end
        table
      end

      private DNA_COMPLEMENT = complement_table(rna: false)
      private RNA_COMPLEMENT = complement_table(rna: true)

      # :nodoc:
      # Returns `true` if *residues* holds `u` or `U`.
      def self.rna?(residues : String) : Bool
        residues.to_slice.any? { |byte| byte == 'u'.ord || byte == 'U'.ord }
      end

      # :nodoc:
      # Complements every nucleotide code in *residues*, keeping case and
      # other bytes, and reverses the result if *reverse*.
      def self.complement(residues : String, rna : Bool, *, reverse : Bool) : String
        table = rna ? RNA_COMPLEMENT : DNA_COMPLEMENT
        # Reversing bytes would split multi-byte characters, so reverse by
        # character first; the table leaves non-ASCII bytes unchanged.
        flip = reverse
        if reverse && !Common.ascii?(residues)
          residues = residues.reverse
          flip = false
        end
        source = residues.to_slice
        size = source.size
        String.new(size) do |buffer|
          if flip
            size.times { |i| buffer[i] = table[source.unsafe_fetch(size - 1 - i)] }
          else
            size.times { |i| buffer[i] = table[source.unsafe_fetch(i)] }
          end
          {size, 0}
        end
      end

      # :nodoc:
      # Translates *residues* in *frame* (see `#translate`), case-insensitively.
      def self.translate(residues : String, frame : Int, table : CodonTable | Int, unknown : Char) : String
        offset = case frame
                 when 1, 2, 3    then frame - 1
                 when 4, 5, 6    then frame - 4
                 when -1, -2, -3 then -1 - frame
                 else
                   raise ArgumentError.new("Invalid reading frame #{frame}: use 1 to 6 or -1 to -3")
                 end
        raise ArgumentError.new("Unknown residue must be ASCII: #{unknown.inspect}") unless unknown.ascii?
        codons = table.is_a?(CodonTable) ? table : CodonTable[table]
        residues = complement(residues, rna?(residues), reverse: true) unless 1 <= frame <= 3
        source = residues.to_slice
        count = Math.max(source.size - offset, 0) // 3
        unknown_byte = unknown.ord.to_u8
        String.new(count) do |buffer|
          count.times do |i|
            at = offset + 3 * i
            residue = codons.residue_byte(source.unsafe_fetch(at), source.unsafe_fetch(at + 1),
              source.unsafe_fetch(at + 2))
            buffer[i] = residue == 0 ? unknown_byte : residue
          end
          {count, count}
        end
      end
    end
  end
end
