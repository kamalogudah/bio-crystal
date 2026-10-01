module Bio
  # Nucleotide data: IUPAC ambiguity codes, names, complements, and weights.
  #
  # Ported from BioRuby's `Bio::NucleicAcid`. All lookups are module methods on
  # immutable data, so they can be called from any fiber. Input codes are
  # case-insensitive and `U` is read as `T`. Results are lower case, as in
  # BioRuby, except `#complement`, which keeps the case of its argument.
  #
  # ```
  # Bio::NucleicAcid.name('r')                 # => "Purine"
  # Bio::NucleicAcid.bases('N')                # => "acgt"
  # Bio::NucleicAcid.ambiguity_code("ct")      # => 'y'
  # Bio::NucleicAcid.complement('R')           # => 'Y'
  # Bio::NucleicAcid.to_re("tgyca") =~ "TGCCA" # => 0
  # Bio::NucleicAcid.weight('a')               # => 135.15
  # ```
  #
  # | Code | Bases | Name |
  # | --- | --- | --- |
  # | `A`, `C`, `G`, `T` / `U` | itself | Adenine, Cytosine, Guanine, Thymine / Uracil |
  # | `R` / `Y` | `AG` / `CT` | Purine / Pyrimidine |
  # | `S` / `W` | `CG` / `AT` | Strong / Weak |
  # | `K` / `M` | `GT` / `AC` | Keto / Amino |
  # | `B`, `D`, `H`, `V` | all but `A`, `C`, `G`, `T` | not A, not C, not G, not T |
  # | `N` | `ACGT` | Any |
  #
  # Codes follow Cornish-Bowden (NC-IUB, Nucleic Acids Res. 13:3021, 1985) and
  # Faisst and Meyer (Nucleic Acids Res. 20:3-26, 1992). Gaps and other symbols
  # are not nucleotide codes: methods raise `ArgumentError` for them, and the
  # `?` variants return `nil`.
  module NucleicAcid
    extend self

    # Weight of water, subtracted once per bond when residues are joined.
    WATER_WEIGHT = 18.015

    # Weight of a hydrogen atom.
    HYDROGEN_WEIGHT = 1.00794

    # Weight of the deoxyribose phosphate in a DNA nucleotide.
    DEOXYRIBOSE_PHOSPHATE_WEIGHT = 196.11

    # Weight of the ribose phosphate in an RNA nucleotide.
    RIBOSE_PHOSPHATE_WEIGHT = 212.11

    # Codes indexed by base set: bit 0 is A, bit 1 C, bit 2 G, and bit 3 T.
    private CODES = "-acmgrsvtwyhkdbn"

    # `to_re` character class of each ambiguity code: the code and every code
    # whose bases it covers, written as in BioRuby.
    private RE_CLASSES = {
      'y' => "[tcy]", 'r' => "[agr]", 'w' => "[atw]", 's' => "[gcs]", 'k' => "[tgk]", 'm' => "[acm]",
      'b' => "[tgcyskb]", 'd' => "[atgrwkd]", 'h' => "[atcwmyh]", 'v' => "[agcmrsv]",
      'n' => "[atgcyrwskmbdhvn]",
    }

    # Base set of every byte: `CODES` in both cases, plus `U` for `T`.
    private BITS = begin
      table = StaticArray(UInt8, 256).new(0_u8)
      CODES.each_char_with_index do |code, set|
        next if set == 0
        table[code.ord] = table[code.upcase.ord] = set.to_u8
      end
      table['u'.ord] = table['U'.ord] = 0b1000_u8
      table
    end

    private NAMES = {
      'a' => "Adenine", 'c' => "Cytosine", 'g' => "Guanine", 't' => "Thymine", 'u' => "Uracil",
      'r' => "Purine", 'y' => "Pyrimidine", 's' => "Strong", 'w' => "Weak", 'k' => "Keto",
      'm' => "Amino", 'b' => "not A", 'd' => "not C", 'h' => "not G", 'v' => "not T", 'n' => "Any",
    }

    # :nodoc:
    def bits(byte : UInt8) : UInt8
      # The set of bases *byte* stands for as bits (A = 1, C = 2, G = 4, T and
      # U = 8), or 0 if *byte* is not a nucleotide code.
      BITS[byte]
    end

    # Returns `true` if *code* is an IUPAC nucleotide code, in either case.
    def valid?(code : Char) : Bool
      code.ascii? && bits(code.ord.to_u8) != 0
    end

    # Returns the name of *code*, for example `"Adenine"` for `'a'` or
    # `"Purine"` for `'R'`. Raises `ArgumentError` if *code* is not a nucleotide
    # code.
    def name(code : Char) : String
      name?(code) || raise invalid(code)
    end

    # Like `#name`, but returns `nil` for an invalid code.
    def name?(code : Char) : String?
      NAMES[code.downcase]?
    end

    # Returns the bases that *code* stands for, in `acgt` order: `"ag"` for
    # `'R'`, `"acgt"` for `'n'`. With *rna* `true`, `u` replaces `t`. Raises
    # `ArgumentError` if *code* is not a nucleotide code.
    def bases(code : Char, rna : Bool = false) : String
      bases?(code, rna) || raise invalid(code)
    end

    # Like `#bases`, but returns `nil` for an invalid code.
    def bases?(code : Char, rna : Bool = false) : String?
      return unless valid?(code)
      set = bits(code.ord.to_u8)
      String.build(4) do |io|
        io << 'a' if set.bit(0) == 1
        io << 'c' if set.bit(1) == 1
        io << 'g' if set.bit(2) == 1
        io << (rna ? 'u' : 't') if set.bit(3) == 1
      end
    end

    # Returns the single code that stands for every base in *bases*, which may
    # itself contain ambiguity codes: `"ag"` gives `'r'`, `"cgt"` gives `'b'`,
    # and `"ry"` gives `'n'`. With *rna* `true`, a lone `T`/`U` gives `'u'`.
    # Raises `ArgumentError` if *bases* is empty or holds an invalid code.
    def ambiguity_code(bases : String, rna : Bool = false) : Char
      raise ArgumentError.new("No bases given") if bases.empty?
      set = 0_u8
      bases.each_char do |char|
        raise invalid(char) unless valid?(char)
        set |= bits(char.ord.to_u8)
      end
      code_for(set, rna)
    end

    # Returns the complementary code of *code*, keeping its case: `'A'` gives
    # `'T'`, `'r'` gives `'y'`, `'N'` gives `'N'`. With *rna* `true`, the
    # complement of `A` is `U`. Raises `ArgumentError` for an invalid code.
    def complement(code : Char, rna : Bool = false) : Char
      raise invalid(code) unless valid?(code)
      set = bits(code.ord.to_u8)
      # Swap A <-> T (bits 0 and 3) and C <-> G (bits 1 and 2).
      swapped = ((set & 1) << 3) | ((set & 2) << 1) | ((set & 4) >> 1) | ((set & 8) >> 3)
      result = code_for(swapped, rna)
      code.uppercase? ? result.upcase : result
    end

    # Returns a `Regex` that matches the sequences *pattern* stands for.
    #
    # Each ambiguity code becomes a character class of the bases and codes it
    # covers, so `y` matches `c`, `t`, or `y`. Concrete bases match themselves.
    # With *rna* `true`, `u` replaces `t`. The pattern is lower case and the
    # regex ignores case. Raises `ArgumentError` if *pattern* holds a symbol
    # that is not a nucleotide code.
    #
    # ```
    # Bio::NucleicAcid.to_re("yrn").source # => "[tcy][agr][atgcyrwskmbdhvn]"
    # ```
    def to_re(pattern : String, rna : Bool = false) : Regex
      source = String.build(pattern.bytesize) do |io|
        pattern.each_char do |char|
          raise invalid(char) unless valid?(char)
          code = char.downcase
          part = RE_CLASSES[code]? || code.to_s
          io << (rna ? part.tr("t", "u") : part)
        end
      end
      Regex.new(source, Regex::Options::IGNORE_CASE)
    end

    # Returns the weight of the free nucleotide *base* (one of `A`, `C`, `G`,
    # `T`, `U`). Raises `ArgumentError` for any other code, including
    # ambiguity codes.
    def weight(base : Char) : Float64
      weight?(base) || raise ArgumentError.new("No weight for nucleotide #{base.inspect}")
    end

    # Like `#weight(Char)`, but returns `nil` for a code without a weight.
    def weight?(base : Char) : Float64?
      case base.downcase
      when 'a' then 135.15
      when 'c' then 111.12
      when 'g' then 151.15
      when 't' then 126.13
      when 'u' then 112.10
      end
    end

    # Returns the weight of the single-stranded polymer *seq*: each base plus a
    # deoxyribose phosphate (or ribose phosphate with *rna* `true`) minus two
    # hydrogens, less one water per bond. An empty *seq* weighs 0.0.
    #
    # Unlike BioRuby, a one-base `String` is weighed as a polymer too; pass a
    # `Char` for the free base. Raises `ArgumentError` if *seq* holds anything
    # other than `A`, `C`, `G`, `T`, or `U`.
    def weight(seq : String, rna : Bool = false) : Float64
      return 0.0 if seq.empty?
      phosphate = rna ? RIBOSE_PHOSPHATE_WEIGHT : DEOXYRIBOSE_PHOSPHATE_WEIGHT
      total = 0.0
      seq.each_char do |char|
        total += weight(char) + phosphate - HYDROGEN_WEIGHT * 2
      end
      total - WATER_WEIGHT * (seq.size - 1)
    end

    private def code_for(set : UInt8, rna : Bool) : Char
      code = CODES[set]
      rna && code == 't' ? 'u' : code
    end

    private def invalid(char : Char) : ArgumentError
      ArgumentError.new("Invalid nucleotide code #{char.inspect}")
    end
  end
end
