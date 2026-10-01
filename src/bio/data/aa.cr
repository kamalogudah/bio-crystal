require "./na"

module Bio
  # Amino acid data: one- and three-letter codes, names, and weights.
  #
  # Ported from BioRuby's `Bio::AminoAcid`. All lookups are module methods on
  # immutable data, so they can be called from any fiber. Every lookup accepts
  # a one-letter code, a three-letter code, or a name, in any case; results
  # use the canonical case (`'A'`, `"Ala"`, `"alanine"`).
  #
  # ```
  # Bio::AminoAcid.to_3('W')           # => "Trp"
  # Bio::AminoAcid.to_1("tryptophan")  # => 'W'
  # Bio::AminoAcid.name("Trp")         # => "tryptophan"
  # Bio::AminoAcid.weight('W')         # => 204.23
  # Bio::AminoAcid.to_re("BX") =~ "NK" # => 0
  # ```
  #
  # The table holds the 20 standard amino acids plus selenocysteine (`U`,
  # `Sec`), pyrrolysine (`O`, `Pyl`), and the ambiguity codes `B` (`Asx`, D or
  # N), `Z` (`Glx`, E or Q), `J` (`Xle`, I or L), and `X` (`Xaa`, unknown).
  # The stop symbol `*` that `Bio::CodonTable` produces is not an amino acid
  # and has no entry. Methods raise `ArgumentError` for anything not in the
  # table; the `?` variants return `nil`.
  module AminoAcid
    extend self

    # One-letter code, three-letter code, name, and weight of the free amino
    # acid (`nil` for codes without one).
    private record Entry, code : Char, three : String, name : String, weight : Float64?

    # Weights are AAindex FASG760101 (Fasman, Handbook of Biochemistry and
    # Molecular Biology, 3rd ed., 1976), as in BioRuby.
    private ENTRIES = {
      Entry.new('A', "Ala", "alanine", 89.09),
      Entry.new('C', "Cys", "cysteine", 121.15),
      Entry.new('D', "Asp", "aspartic acid", 133.10),
      Entry.new('E', "Glu", "glutamic acid", 147.13),
      Entry.new('F', "Phe", "phenylalanine", 165.19),
      Entry.new('G', "Gly", "glycine", 75.07),
      Entry.new('H', "His", "histidine", 155.16),
      Entry.new('I', "Ile", "isoleucine", 131.17),
      Entry.new('K', "Lys", "lysine", 146.19),
      Entry.new('L', "Leu", "leucine", 131.17),
      Entry.new('M', "Met", "methionine", 149.21),
      Entry.new('N', "Asn", "asparagine", 132.12),
      Entry.new('P', "Pro", "proline", 115.13),
      Entry.new('Q', "Gln", "glutamine", 146.15),
      Entry.new('R', "Arg", "arginine", 174.20),
      Entry.new('S', "Ser", "serine", 105.09),
      Entry.new('T', "Thr", "threonine", 119.12),
      Entry.new('V', "Val", "valine", 117.15),
      Entry.new('W', "Trp", "tryptophan", 204.23),
      Entry.new('Y', "Tyr", "tyrosine", 181.19),
      Entry.new('U', "Sec", "selenocysteine", 168.06),
      Entry.new('O', "Pyl", "pyrrolysine", nil),
      Entry.new('B', "Asx", "asparagine or aspartic acid", nil),
      Entry.new('Z', "Glx", "glutamine or glutamic acid", nil),
      Entry.new('J', "Xle", "leucine or isoleucine", nil),
      Entry.new('X', "Xaa", "unknown", nil),
    }

    # Codes that an ambiguity code matches in `#to_re`, besides itself.
    private AMBIGUOUS = {'B' => "DN", 'Z' => "EQ", 'J' => "IL", 'X' => "ACDEFGHIKLMNPQRSTVWYUO"}

    # Every entry under its one-letter code, lower-cased three-letter code,
    # and name.
    private INDEX = begin
      index = {} of String => Entry
      ENTRIES.each do |entry|
        index[entry.code.to_s] = index[entry.three.downcase] = index[entry.name] = entry
      end
      index
    end

    # Returns `true` if *code* is a one-letter code in the table, in either case.
    def valid?(code : Char) : Bool
      !entry?(code).nil?
    end

    # Returns the one-letter code of *code*: `'A'` for `'a'`, `"ALA"`, or
    # `"alanine"`.
    def to_1(code : Char | String) : Char
      lookup(code).code
    end

    # Like `#to_1`, but returns `nil` for an unknown code.
    def to_1?(code : Char | String) : Char?
      entry?(code).try(&.code)
    end

    # Returns the three-letter code of *code*: `"Ala"` for `'A'`, `"ala"`, or
    # `"alanine"`.
    def to_3(code : Char | String) : String
      lookup(code).three
    end

    # Like `#to_3`, but returns `nil` for an unknown code.
    def to_3?(code : Char | String) : String?
      entry?(code).try(&.three)
    end

    # Returns the lower-case name of *code*: `"alanine"` for `'A'` or `"Ala"`.
    def name(code : Char | String) : String
      lookup(code).name
    end

    # Like `#name`, but returns `nil` for an unknown code.
    def name?(code : Char | String) : String?
      entry?(code).try(&.name)
    end

    # Returns the weight of the free amino acid *code*. Raises `ArgumentError`
    # for an unknown code and for `O` and the ambiguity codes, which have no
    # weight.
    def weight(code : Char) : Float64
      lookup(code).weight || raise ArgumentError.new("No weight for amino acid #{code.inspect}")
    end

    # Like `#weight(Char)`, but returns `nil` for a code without a weight.
    def weight?(code : Char) : Float64?
      entry?(code).try(&.weight)
    end

    # Returns the weight of the peptide *seq*: the sum of its residues less one
    # water per peptide bond. An empty *seq* weighs 0.0. Raises
    # `ArgumentError` if a residue has no weight.
    def weight(seq : String) : Float64
      return 0.0 if seq.empty?
      total = 0.0
      seq.each_char { |char| total += weight(char) }
      total - NucleicAcid::WATER_WEIGHT * (seq.size - 1)
    end

    # Returns a `Regex` that matches the peptides *pattern* stands for.
    #
    # `B`, `Z`, `J`, and `X` become character classes of the codes they cover
    # (`B` matches `D`, `N`, or `B`); other codes and `*` match themselves.
    # The pattern is upper case and the regex ignores case. Raises
    # `ArgumentError` for a symbol that is not in the table.
    #
    # ```
    # Bio::AminoAcid.to_re("MBZ").source # => "M[DNB][EQZ]"
    # ```
    def to_re(pattern : String) : Regex
      source = String.build(pattern.bytesize) do |io|
        pattern.each_char do |char|
          if char == '*'
            io << "\\*"
            next
          end
          code = lookup(char).code
          if members = AMBIGUOUS[code]?
            io << '[' << members << code << ']'
          else
            io << code
          end
        end
      end
      Regex.new(source, Regex::Options::IGNORE_CASE)
    end

    private def lookup(code : Char | String) : Entry
      entry?(code) || raise ArgumentError.new("Unknown amino acid #{code.inspect}")
    end

    private def entry?(code : Char) : Entry?
      code.ascii_letter? ? INDEX[code.upcase.to_s]? : nil
    end

    private def entry?(code : String) : Entry?
      key = code.size == 1 ? code.upcase : code.downcase
      INDEX[key]?
    end
  end
end
