require "digest/crc32"
require "base64"
require "digest/sha1"
require "./sequence"

module Bio
  # Dependency-free sequence calculations. Ambiguous nucleotide codes are
  # interpreted as the uniform distribution over their IUPAC expansions.
  module SeqUtils
    extend self

    BASES = {
      'A' => "A", 'C' => "C", 'G' => "G", 'T' => "T", 'U' => "T",
      'R' => "AG", 'Y' => "CT", 'S' => "CG", 'W' => "AT",
      'K' => "GT", 'M' => "AC", 'B' => "CGT", 'D' => "AGT",
      'H' => "ACT", 'V' => "ACG", 'N' => "ACGT",
    }

    # Monoisotopic free amino acid residue masses in daltons.
    MONO_AA = {
      'A' => 89.04768, 'R' => 174.11168, 'N' => 132.05349, 'D' => 133.03751,
      'C' => 121.01975, 'E' => 147.05316, 'Q' => 146.06914, 'G' => 75.03203,
      'H' => 155.06948, 'I' => 131.09463, 'L' => 131.09463, 'K' => 146.10553,
      'M' => 149.05105, 'F' => 165.07898, 'P' => 115.06333, 'S' => 105.04259,
      'T' => 119.05824, 'W' => 204.08988, 'Y' => 181.07390, 'V' => 117.07898,
    }

    MONO_NA = {
      :dna => {'A' => 313.0576, 'C' => 289.0464, 'G' => 329.0525, 'T' => 304.0460},
      :rna => {'A' => 329.0525, 'C' => 305.0413, 'G' => 345.0474, 'U' => 306.0253},
    }

    # SantaLucia unified DNA nearest-neighbor ΔH (kcal/mol) and ΔS
    # (cal/(mol K)); reverse-complement pairs share parameters.
    NN = {
      "AA" => {-7.9, -22.2}, "AT" => {-7.2, -20.4}, "TA" => {-7.2, -21.3},
      "CA" => {-8.5, -22.7}, "GT" => {-8.4, -22.4}, "CT" => {-7.8, -21.0},
      "GA" => {-8.2, -22.2}, "CG" => {-10.6, -27.2}, "GC" => {-9.8, -24.4},
      "GG" => {-8.0, -19.9},
    }

    # Kyte-Doolittle hydropathy scale.
    HYDROPATHY = {'A' => 1.8, 'R' => -4.5, 'N' => -3.5, 'D' => -3.5,
                  'C' => 2.5, 'Q' => -3.5, 'E' => -3.5, 'G' => -0.4, 'H' => -3.2,
                  'I' => 4.5, 'L' => 3.8, 'K' => -3.9, 'M' => 1.9, 'F' => 2.8,
                  'P' => -1.6, 'S' => -0.8, 'T' => -0.7, 'W' => -0.9, 'Y' => -1.3,
                  'V' => 4.2}

    # Expected GC fraction (0..1); each IUPAC ambiguity contributes the mean
    # of its possible concrete bases. Gaps and invalid symbols raise.
    def gc_fraction(sequence : String) : Float64
      return 0.0 if sequence.empty?
      gc = 0.0
      sequence.each_char do |base|
        expansion = BASES[base.upcase]? || raise ArgumentError.new("invalid nucleotide: #{base}")
        gc += (expansion.count('G') + expansion.count('C')) / expansion.size
      end
      gc / sequence.size
    end

    # Returns translations for frames +1,+2,+3,-1,-2,-3 in that order.
    def six_frame_translation(sequence : String, table : CodonTable | Int = 1) : Array(String)
      na = Sequence::NA.new(sequence)
      (1..3).map { |frame| na.translate(frame, table).seq } +
        (4..6).map { |frame| na.translate(frame, table).seq }
    end

    # CRC-32/ISO-HDLC of the exact input bytes, as eight lowercase hex digits.
    def crc32(sequence : String) : String
      Digest::CRC32.checksum(sequence).to_s(16).rjust(8, '0')
    end

    # CRC-64/ISO (reflected polynomial 0xD800000000000000, init/xorout 0),
    # returned as sixteen lowercase hex digits. Input bytes are case-sensitive.
    def crc64(sequence : String) : String
      crc = 0_u64
      sequence.each_byte do |byte|
        crc ^= byte.to_u64
        8.times do
          crc = (crc & 1) != 0 ? (crc >> 1) ^ 0xD800_0000_0000_0000_u64 : crc >> 1
        end
      end
      crc.to_s(16).rjust(16, '0')
    end

    # GCG checksum: sum ((position - 1) mod 57 + 1) × uppercase ASCII byte,
    # modulo 10000.
    def gcg_checksum(sequence : String) : Int32
      sum = 0
      sequence.upcase.bytes.each_with_index { |byte, i| sum += (i % 57 + 1) * byte }
      sum % 10_000
    end

    # SEGUID (SHA-1 of uppercase sequence, Base64 without padding).
    def seguid(sequence : String) : String
      Base64.strict_encode(Digest::SHA1.digest(sequence.upcase)).rstrip('=')
    end

    # Molecular weight using the existing residue tables. DNA/RNA use the
    # average mass model provided by NucleicAcid; proteins use AminoAcid.
    # Ambiguous symbols raise ArgumentError. Double-strand mode adds the
    # reverse-complement strand mass (or a second identical protein strand).
    def molecular_weight(sequence : String, molecule : Symbol = :dna, double_stranded : Bool = false,
                         monoisotopic : Bool = false) : Float64
      residues = sequence.upcase
      weight = case molecule
               when :dna, :rna
                 na = Sequence::NA.new(residues)
                 raise ArgumentError.new("double-stranded RNA is unsupported") if molecule == :rna && double_stranded
                 if monoisotopic
                   return 0.0 if na.empty?
                   masses = MONO_NA[molecule]
                   strand = molecule == :dna ? na.seq.upcase.tr("U", "T") : na.seq.upcase.tr("T", "U")
                   single = strand.chars.sum { |base| masses[base] || raise ArgumentError.new("invalid nucleotide: #{base}") } + 18.010565
                   if double_stranded
                     complement = na.reverse_complement.seq.upcase
                     single + complement.chars.sum { |base| masses[base] || raise ArgumentError.new("invalid nucleotide: #{base}") } + 18.010565
                   else
                     single
                   end
                 elsif double_stranded
                   strand = na.seq.upcase.tr("U", "T")
                   NucleicAcid.weight(strand, rna: false) + NucleicAcid.weight(na.reverse_complement.seq.upcase, rna: false)
                 else
                   strand = molecule == :dna ? na.seq.upcase.tr("U", "T") : na.seq.upcase.tr("T", "U")
                   NucleicAcid.weight(strand, rna: molecule == :rna)
                 end
               when :protein
                 raise ArgumentError.new("double_stranded applies only to nucleic acids") if double_stranded
                 if monoisotopic
                   return 0.0 if residues.empty?
                   total = 0.0
                   residues.each_char { |aa| total += MONO_AA[aa]? || raise ArgumentError.new("unsupported amino acid: #{aa}") }
                   total - 18.010565 * (residues.size - 1)
                 else
                   AminoAcid.weight(residues)
                 end
               else
                 raise ArgumentError.new("molecule must be :dna, :rna, or :protein")
               end
      weight
    end

    # Wallace rule for short oligos. Ambiguous bases are evaluated at expected
    # GC fraction; empty input returns 0 °C.
    def melting_temperature(sequence : String, method : Symbol = :wallace,
                            sodium_molar : Float64 = 0.05,
                            strand_molar : Float64 = 2.5e-7) : Float64
      return 0.0 if sequence.empty?
      unless sodium_molar.finite? && sodium_molar >= 1e-6 && sodium_molar <= 1.0
        raise ArgumentError.new("salt concentration must be between 1e-6 and 1.0 mol/L")
      end
      raise ArgumentError.new("strand concentration must be positive and finite") unless strand_molar > 0 && strand_molar.finite?
      gc = gc_fraction(sequence)
      case method
      when :wallace
        2.0 * sequence.size * (1.0 - gc) + 4.0 * sequence.size * gc
      when :santalucia
        normalized = sequence.upcase.tr("U", "T")
        raise ArgumentError.new("nearest-neighbor method requires unambiguous DNA") unless normalized.each_char.all? { |base| "ACGT".includes?(base) }
        enthalpy = 0.0
        entropy = -5.7 # terminal initiation contribution
        normalized.chars.each_cons(2) do |pair|
          values = NN[pair.join]?
          unless values
            rc_pair = Sequence::NA.new(pair.join).reverse_complement.seq.upcase
            values = NN[rc_pair]?
          end
          h, s = values || raise ArgumentError.new("unsupported nearest-neighbor pair")
          enthalpy += h
          entropy += s
        end
        {normalized[0], normalized[-1]}.each do |terminal|
          if terminal == 'A' || terminal == 'T'
            enthalpy += 2.2
            entropy += 6.9
          end
        end
        # SantaLucia monovalent salt entropy correction: 0.368 × (N-1) ln[Na+].
        entropy += 0.368 * (normalized.size - 1) * Math.log(sodium_molar)
        (1000.0 * enthalpy / (entropy + 1.987 * Math.log(strand_molar / 4.0))) - 273.15
      when :santalucia_salt
        # GC-dependent empirical salt adjustment (°C) applied to Wallace estimate.
        wallace = 2.0 * sequence.size * (1.0 - gc) + 4.0 * sequence.size * gc
        wallace + 16.6 * Math.log10(sodium_molar)
      else
        raise ArgumentError.new("method must be :wallace, :santalucia, or :santalucia_salt")
      end
    end

    # Protein composition (counts of the 20 canonical amino acids).
    def amino_acid_composition(sequence : String) : Hash(Char, Int32)
      counts = Hash(Char, Int32).new(0)
      sequence.each_char do |aa|
        residue = aa.upcase
        raise ArgumentError.new("ambiguous or invalid amino acid: #{aa}") unless HYDROPATHY.has_key?(residue)
        counts[residue] += 1
      end
      counts
    end

    # ProtParam GRAVY, in Kyte-Doolittle units. Empty sequence is 0.0.
    def gravy(sequence : String) : Float64
      counts = amino_acid_composition(sequence)
      return 0.0 if sequence.empty?
      counts.sum { |aa, n| HYDROPATHY[aa] * n } / sequence.size
    end

    # Aromaticity as (Phe + Trp + Tyr) / sequence length.
    def aromaticity(sequence : String) : Float64
      counts = amino_acid_composition(sequence)
      sequence.empty? ? 0.0 : (counts['F'] + counts['W'] + counts['Y']) / sequence.size
    end

    # ProtParam aliphatic index (mole-percent units).
    def aliphatic_index(sequence : String) : Float64
      counts = amino_acid_composition(sequence)
      return 0.0 if sequence.empty?
      100.0 * (counts['A'] + 2.9 * counts['V'] + 3.9 * (counts['I'] + counts['L'])) / sequence.size
    end

    # Molar extinction coefficient at 280 nm (M^-1 cm^-1), returned as
    # {all cysteines reduced, cysteines paired as cystine}.
    def extinction_coefficient(sequence : String) : Tuple(Int32, Int32)
      counts = amino_acid_composition(sequence)
      reduced = 5_500 * counts['W'] + 1_490 * counts['Y']
      {reduced, reduced + 125 * (counts['C'] // 2)}
    end

    # Net charge calculated by Henderson-Hasselbalch using ProtParam pKa
    # values; empty sequence has zero charge.
    def charge_at_ph(sequence : String, ph : Float64) : Float64
      raise ArgumentError.new("pH must be finite") unless ph.finite?
      counts = amino_acid_composition(sequence)
      return 0.0 if sequence.empty?
      positive = 1.0 / (1.0 + 10.0 ** (ph - 9.69)) +
                 counts['K'] / (1.0 + 10.0 ** (ph - 10.5)) +
                 counts['R'] / (1.0 + 10.0 ** (ph - 12.0)) +
                 counts['H'] / (1.0 + 10.0 ** (ph - 6.0))
      negative = 1.0 / (1.0 + 10.0 ** (2.34 - ph)) +
                 counts['D'] / (1.0 + 10.0 ** (3.86 - ph)) +
                 counts['E'] / (1.0 + 10.0 ** (4.25 - ph)) +
                 counts['C'] / (1.0 + 10.0 ** (8.33 - ph)) +
                 counts['Y'] / (1.0 + 10.0 ** (10.07 - ph))
      positive - negative
    end

    # Theoretical isoelectric point, found by bisection on pH 0..14.
    def isoelectric_point(sequence : String, tolerance : Float64 = 1e-6) : Float64
      raise ArgumentError.new("tolerance must be positive and finite") unless tolerance > 0 && tolerance.finite?
      return 0.0 if sequence.empty?
      low, high = 0.0, 14.0
      while high - low > tolerance
        mid = (low + high) / 2.0
        if charge_at_ph(sequence, mid) > 0
          low = mid
        else
          high = mid
        end
      end
      (low + high) / 2.0
    end

    # Codon adaptation index from a reference coding-sequence collection.
    # Stop codons are ignored; partial terminal codons are ignored. Relative
    # adaptiveness is each codon's count divided by the maximum synonymous
    # count. A zero count yields CAI 0.0.
    def codon_adaptation_index(sequence : String, reference : Enumerable(String), table : CodonTable | Int = 1) : Float64
      codons = Hash(String, Int32).new(0)
      reference.each do |ref|
        normalized = Sequence::NA.new(ref).seq
        (normalized.size // 3).times do |i|
          codon = normalized.byte_slice(i * 3, 3).upcase
          codons[codon] += 1 if table_residue(table, codon) != '*'
        end
      end
      target = Sequence::NA.new(sequence).seq
      weights = [] of Float64
      (target.size // 3).times do |i|
        codon = target.byte_slice(i * 3, 3).upcase
        residue = table_residue(table, codon)
        next if residue == '*'
        codon_table = table.is_a?(CodonTable) ? table : CodonTable[table]
        synonymous = codon_table.select { |_other, aa| aa == residue }.map(&.[0].upcase)
        maximum = synonymous.map { |other| codons[other] }.max? || 0
        return 0.0 if maximum == 0 || codons[codon] == 0
        weights << codons[codon] / maximum
      end
      weights.empty? ? 0.0 : Math.exp(weights.sum { |w| Math.log(w) } / weights.size)
    end

    private def table_residue(table : CodonTable | Int, codon : String) : Char
      (table.is_a?(CodonTable) ? table : CodonTable[table]).translate(codon)
    end

    # Linguistic complexity over all substrings up to *window* bases.
    # Empty input and a zero window have complexity 0.
    def local_complexity(sequence : String, window : Int = 100) : Float64
      raise ArgumentError.new("window must be non-negative") if window < 0
      chars = sequence.upcase.chars
      return 0.0 if chars.empty? || window == 0
      chars = chars[0, window] if chars.size > window
      observed = 0
      possible = 0
      alphabet_size = chars.uniq.size
      1.upto(chars.size) do |length|
        words = Set(String).new
        (0..(chars.size - length)).each do |start|
          word = chars[start, length].join
          words << word
        end
        observed += words.size
        possible += {chars.size - length + 1, alphabet_size ** length}.min
      end
      possible == 0 ? 0.0 : observed / possible
    end
  end
end
