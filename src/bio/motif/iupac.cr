module Bio::Motif
  # IUPAC nucleotide codes and the ambiguity sets used by consensus
  # sequences and scanning. `U` is read as `T`.
  # :nodoc:
  module IUPAC
    # Letters of ACGT each code stands for, upper case.
    NUCLEOTIDE = {
      'A' => "A", 'C' => "C", 'G' => "G", 'T' => "T", 'U' => "T",
      'R' => "AG", 'Y' => "CT", 'S' => "CG", 'W' => "AT", 'K' => "GT", 'M' => "AC",
      'B' => "CGT", 'D' => "AGT", 'H' => "ACT", 'V' => "ACG", 'N' => "ACGT",
    }

    # Letters of the protein alphabet each ambiguity code stands for.
    PROTEIN = {'B' => "DN", 'Z' => "EQ", 'J' => "IL", 'X' => "ACDEFGHIKLMNPQRSTVWY"}

    # The code for a set of ACGT letters given as a 4-bit mask (A=1, C=2,
    # G=4, T=8), indexed by the mask.
    CODE_BY_MASK = ['N', 'A', 'C', 'M', 'G', 'R', 'S', 'V', 'T', 'W', 'Y', 'H', 'K', 'D', 'B', 'N']

    COMPLEMENT_PAIRS = {
      'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'U' => 'A',
      'R' => 'Y', 'Y' => 'R', 'K' => 'M', 'M' => 'K', 'B' => 'V', 'V' => 'B', 'D' => 'H', 'H' => 'D',
      'S' => 'S', 'W' => 'W', 'N' => 'N',
    }

    # Byte to the byte of its complement (either case maps to upper case).
    # Bytes that are not nucleotide codes map to themselves.
    COMPLEMENT = begin
      table = StaticArray(UInt8, 256).new { |i| i.to_u8 }
      COMPLEMENT_PAIRS.each do |from, to|
        table[from.ord] = to.ord.to_u8
        table[from.downcase.ord] = to.ord.to_u8
      end
      table
    end

    # The reverse complement of *residues*, upper-cased.
    def self.reverse_complement(residues : Bytes) : String
      size = residues.size
      String.new(size) do |buffer|
        size.times { |i| buffer[i] = COMPLEMENT[residues[size - 1 - i]] }
        {size, 0}
      end
    end
  end
end
