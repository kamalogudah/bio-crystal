module Bio::Motif
  # Background letter frequencies: the probability of each letter in the
  # sequence a motif is scored against.
  #
  # Frequencies are normalized to sum to 1 and must be positive and finite
  # (a letter with background 0 would give every site containing it an
  # infinite log-odds score). Letters are upper case; lookups are not
  # case-sensitive.
  #
  # ```
  # Bio::Motif::Background.uniform("ACGT")['A'] # => 0.25
  # Bio::Motif::Background.gc(0.6)['G']         # => 0.3
  # ```
  class Background
    # Frequency by upper-case letter, in the order given. Do not modify.
    getter frequencies : Hash(Char, Float64)

    # The letters, in order, as `"ACGT"`.
    getter alphabet : String

    # Raises `ArgumentError` for no letters, a non-positive or non-finite
    # frequency, or a repeated letter.
    def initialize(frequencies : Hash(Char, Float64))
      raise ArgumentError.new("A background needs at least one letter") if frequencies.empty?
      total = 0.0
      table = {} of Char => Float64
      frequencies.each do |letter, value|
        key = letter.upcase
        raise ArgumentError.new("Background letter #{letter.inspect} is repeated") if table.has_key?(key)
        unless value.finite? && value > 0
          raise ArgumentError.new("Background frequency of #{letter.inspect} must be positive and finite, not #{value}")
        end
        table[key] = value
        total += value
      end
      @frequencies = table.transform_values { |value| value / total }
      @alphabet = String.build { |io| @frequencies.each_key { |letter| io << letter } }
    end

    # Equal frequencies for the letters of *alphabet*.
    def self.uniform(alphabet : String) : Background
      new(alphabet.chars.to_h { |letter| {letter, 1.0} })
    end

    # A nucleotide background with the given G+C fraction: G and C get
    # `gc / 2` each, A and T `(1 - gc) / 2`. Raises `ArgumentError` outside
    # the open interval 0..1.
    def self.gc(content : Float64) : Background
      raise ArgumentError.new("GC content must be between 0 and 1 (exclusive), not #{content}") unless 0 < content < 1
      new({'A' => (1 - content) / 2, 'C' => content / 2, 'G' => content / 2, 'T' => (1 - content) / 2})
    end

    # Letter counts of *sequence* over *alphabet*, each plus *pseudocount*,
    # as frequencies. Letters outside the alphabet are not counted.
    # Raises `ArgumentError` if a letter would have no count and no pseudocount.
    def self.from_sequence(sequence : String, alphabet : String = "ACGT", pseudocount : Float64 = 1.0) : Background
      counts = alphabet.chars.to_h { |letter| {letter.upcase, pseudocount} }
      sequence.each_char do |char|
        key = char.upcase
        key = 'T' if key == 'U' && !counts.has_key?('U')
        counts[key] += 1 if counts.has_key?(key)
      end
      new(counts)
    end

    # The frequency of *letter*. Raises `KeyError` for a letter not in the
    # background.
    def [](letter : Char) : Float64
      @frequencies[letter.upcase]
    end

    # The frequency of *letter*, or `nil`.
    def []?(letter : Char) : Float64?
      @frequencies[letter.upcase]?
    end

    def ==(other : Background) : Bool
      @frequencies == other.frequencies
    end

    def hash(hasher)
      @frequencies.hash(hasher)
    end
  end
end
