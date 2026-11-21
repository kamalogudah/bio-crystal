require "../errors"
require "../alignment"
require "./background"
require "./iupac"

module Bio::Motif
  # A position frequency matrix: how often each letter was seen at each
  # position of a motif's sites. This is the form motifs are published and
  # exchanged in; `#to_pwm` and `#to_pssm` turn it into probabilities and
  # log-odds scores.
  #
  # Counts are `Float64`, so a matrix of frequencies (a MEME
  # letter-probability matrix) is a PFM whose columns sum to 1. Column
  # totals may differ from one position to the next. A PFM does not change
  # once made: its arrays belong to it, so do not modify them.
  #
  # ```
  # pfm = Bio::Motif::PFM.from_sites(["ACG", "ACG", "AGT", "CCT"])
  # pfm.count('A', 0)                 # => 3.0
  # pfm.consensus                     # => "ACG"
  # pfm.to_pssm.score("ACG").round(4) # => 4.1699
  # ```
  class PFM
    # Letters of the columns, in order, upper case: `"ACGT"` for DNA.
    getter alphabet : String

    # Counts by position, then by letter in `alphabet` order.
    getter counts : Array(Array(Float64))

    # Display name, empty if none (JASPAR's second header field, TRANSFAC's `ID`).
    getter name : String

    # Matrix identifier (`MA0004.1`, TRANSFAC `AC`), or `nil`.
    getter id : String?

    # Other fields the source gave, by name (TRANSFAC two-letter codes, MEME
    # `nsites`, `evalue`, `url`), each possibly repeated.
    getter attributes : Hash(String, Array(String))

    # Raises `ArgumentError` for no positions, an alphabet that is empty,
    # repeats a letter, or does not match the rows, or a count that is
    # negative or not finite.
    def initialize(counts : Array(Array(Float64)), @alphabet : String = "ACGT", *, @name : String = "",
                   @id : String? = nil, @attributes : Hash(String, Array(String)) = {} of String => Array(String))
      raise ArgumentError.new("A motif needs at least one position") if counts.empty?
      raise ArgumentError.new("A motif needs an alphabet") if @alphabet.empty?
      @alphabet = @alphabet.upcase
      raise ArgumentError.new("Alphabet #{@alphabet.inspect} repeats a letter") if @alphabet.chars.uniq.size != @alphabet.size
      counts.each_with_index do |row, position|
        if row.size != @alphabet.size
          raise ArgumentError.new("Position #{position + 1} has #{row.size} counts for the #{@alphabet.size} letters of #{@alphabet.inspect}")
        end
        row.each do |value|
          raise ArgumentError.new("Counts must be finite and not negative, not #{value} at position #{position + 1}") unless value.finite? && value >= 0
        end
      end
      @counts = counts.map(&.dup)
    end

    # A PFM from *rows*, one per letter, each the counts at every position
    # (the layout of JASPAR files). Raises `ArgumentError` if the rows differ
    # in length or number from *alphabet*.
    def self.from_letter_rows(rows : Array(Array(Float64)), alphabet : String = "ACGT", *, name : String = "",
                              id : String? = nil, attributes : Hash(String, Array(String)) = {} of String => Array(String)) : PFM
      raise ArgumentError.new("#{rows.size} rows for the #{alphabet.size} letters of #{alphabet.inspect}") if rows.size != alphabet.size
      width = rows.first?.try(&.size) || 0
      raise ArgumentError.new("Rows have different lengths") unless rows.all? { |row| row.size == width }
      new(Array.new(width) { |position| rows.map { |row| row[position] } }, alphabet, name: name, id: id, attributes: attributes)
    end

    # Counts the letters of aligned or equal-length *sites* at each
    # position. Case is ignored and, for ACGT, `U` counts as `T`. Raises
    # `ArgumentError` for no sites, sites of different lengths, or a letter
    # outside *alphabet* (an ambiguity code or a gap included).
    def self.from_sites(sites : Enumerable(String), alphabet : String = "ACGT", *, name : String = "",
                        id : String? = nil) : PFM
      sites = sites.to_a
      raise ArgumentError.new("No sites") if sites.empty?
      width = sites.first.size
      alphabet = alphabet.upcase
      counts = Array.new(width) { Array.new(alphabet.size, 0.0) }
      sites.each_with_index do |site, number|
        raise ArgumentError.new("Site #{number + 1} has #{site.size} letters, expected #{width}") if site.size != width
        site.each_char_with_index do |char, position|
          key = char.upcase
          key = 'T' if key == 'U' && !alphabet.includes?('U')
          index = alphabet.index(key) || raise ArgumentError.new("Letter #{char.inspect} in site #{number + 1} is not in #{alphabet.inspect}")
          counts[position][index] += 1
        end
      end
      new(counts, alphabet, name: name, id: id)
    end

    # Counts the columns of *alignment* (the sites of a motif aligned
    # without gaps). Same rules as `.from_sites`.
    def self.from_alignment(alignment : Bio::Alignment, alphabet : String = "ACGT", *, name : String = "", id : String? = nil) : PFM
      from_sites(alignment.sequences, alphabet, name: name, id: id)
    end

    # Number of positions.
    def width : Int32
      @counts.size
    end

    # Same as `#width`.
    def size : Int32
      width
    end

    # The count of *letter* at the zero-based *position*. Raises `KeyError`
    # for a letter not in the alphabet and `IndexError` for a bad position.
    def count(letter : Char, position : Int) : Float64
      index = @alphabet.index(letter.upcase) || raise KeyError.new("Letter #{letter.inspect} is not in #{@alphabet.inspect}")
      @counts[position][index]
    end

    # The counts of *letter* at every position.
    def row(letter : Char) : Array(Float64)
      index = @alphabet.index(letter.upcase) || raise KeyError.new("Letter #{letter.inspect} is not in #{@alphabet.inspect}")
      @counts.map { |column| column[index] }
    end

    # Sum of the counts at *position*.
    def total(position : Int) : Float64
      @counts[position].sum
    end

    # True if the alphabet is `ACGT`, so that `#reverse_complement` and
    # strand-aware scanning apply.
    def nucleotide? : Bool
      @alphabet == "ACGT"
    end

    # The frequency of each letter at *position*. Raises `ArgumentError` if
    # the position has no counts.
    def frequencies(position : Int) : Array(Float64)
      total = total(position)
      raise ArgumentError.new("Position #{position + 1} has no counts") if total <= 0
      @counts[position].map { |value| value / total }
    end

    # The most frequent letter at each position; a tie goes to the letter
    # first in the alphabet.
    def consensus : String
      String.build do |io|
        @counts.each { |column| io << @alphabet[column.index!(column.max)] }
      end
    end

    # The least frequent letter at each position; a tie goes to the letter
    # first in the alphabet.
    def anticonsensus : String
      String.build do |io|
        @counts.each { |column| io << @alphabet[column.index!(column.min)] }
      end
    end

    # The consensus with IUPAC ambiguity codes: at each position, the code
    # for every letter whose frequency is at least *min_frequency*. A letter
    # at 90% is itself (`A`), a 55%/45% split is `M` (A or C), and a column
    # with no letter that frequent is `N`. Only for ACGT motifs.
    #
    # The rule is this library's, not Cavener's or another program's:
    # published degenerate consensus rules differ and give different
    # strings for the same matrix. Raises `ArgumentError` for other
    # alphabets, a *min_frequency* outside 0..1 (exclusive of 0), or a
    # position with no counts.
    def degenerate_consensus(min_frequency : Float64 = 0.2) : String
      raise ArgumentError.new("Degenerate consensus needs an ACGT motif, not #{@alphabet.inspect}") unless nucleotide?
      raise ArgumentError.new("min_frequency must be in (0, 1], not #{min_frequency}") unless 0 < min_frequency <= 1
      String.build do |io|
        width.times do |position|
          mask = 0
          frequencies(position).each_with_index { |frequency, index| mask |= (1 << index) if frequency >= min_frequency - 1e-12 }
          io << IUPAC::CODE_BY_MASK[mask]
        end
      end
    end

    # Information content in bits of each position: the relative entropy
    # of the (pseudocount-adjusted) frequencies to *background*,
    # `sum(p * log2(p / background))`. Raises `ArgumentError` for a
    # background whose letters differ from the alphabet.
    def information_content(background : Background = Background.uniform(@alphabet), pseudocounts : Float64 | Hash(Char, Float64) = 0.0) : Array(Float64)
      pwm = to_pwm(pseudocounts, background)
      pwm.probabilities.map do |column|
        sum = 0.0
        column.each_with_index do |p, index|
          sum += p * Math.log2(p / background[@alphabet[index]]) if p > 0
        end
        sum
      end
    end

    # The sum of `#information_content`.
    def total_information(background : Background = Background.uniform(@alphabet), pseudocounts : Float64 | Hash(Char, Float64) = 0.0) : Float64
      information_content(background, pseudocounts).sum
    end

    # The probability matrix: each count plus its pseudocount, divided by the
    # position's total plus the pseudocounts.
    #
    # A `Float64` *pseudocounts* is the **total** added to every position,
    # shared among the letters in proportion to *background*
    # (`p = (count + pseudocounts * background) / (total + pseudocounts)`),
    # so `sqrt(N)` is a usual choice for N sites. A `Hash` gives each
    # letter's pseudocount itself (missing letters get 0). Raises
    # `ArgumentError` for a negative pseudocount, a background that does not
    # have exactly the alphabet's letters, or a position that has no
    # probability mass.
    def to_pwm(pseudocounts : Float64 | Hash(Char, Float64) = 0.0, background : Background = Background.uniform(@alphabet)) : PWM
      if background.alphabet.chars.sort != @alphabet.chars.sort
        raise ArgumentError.new("Background letters #{background.alphabet.inspect} differ from the alphabet #{@alphabet.inspect}")
      end
      extra = @alphabet.chars.map do |letter|
        case pseudocounts
        in Float64 then pseudocounts * background[letter]
        in Hash    then pseudocounts[letter]? || pseudocounts[letter.downcase]? || 0.0
        end
      end
      extra.each { |value| raise ArgumentError.new("Pseudocounts must be finite and not negative") unless value.finite? && value >= 0 }
      added = extra.sum
      rows = @counts.each_with_index.map do |column, position|
        total = column.sum + added
        raise ArgumentError.new("Position #{position + 1} has no counts and no pseudocounts") if total <= 0
        column.map_with_index { |value, index| (value + extra[index]) / total }
      end.to_a
      PWM.new(rows, @alphabet, background, name: @name, id: @id)
    end

    # The log-odds matrix of `#to_pwm`.
    def to_pssm(pseudocounts : Float64 | Hash(Char, Float64) = 0.0, background : Background = Background.uniform(@alphabet)) : PSSM
      to_pwm(pseudocounts, background).to_pssm
    end

    # The matrix of the opposite strand: positions reversed and A/T, C/G
    # exchanged. Raises `ArgumentError` unless the alphabet is ACGT.
    def reverse_complement : PFM
      raise ArgumentError.new("Reverse complement needs an ACGT motif, not #{@alphabet.inspect}") unless nucleotide?
      PFM.new(@counts.reverse.map { |column| column.reverse }, @alphabet, name: @name, id: @id, attributes: @attributes)
    end

    # The same motif under another name and identifier.
    def with(*, name : String = @name, id : String? = @id, attributes : Hash(String, Array(String)) = @attributes) : PFM
      PFM.new(@counts, @alphabet, name: name, id: id, attributes: attributes)
    end

    # True if the alphabet and every count match; names and attributes are not compared.
    def ==(other : PFM) : Bool
      @alphabet == other.alphabet && @counts == other.counts
    end

    def hash(hasher)
      hasher = @alphabet.hash(hasher)
      @counts.hash(hasher)
    end

    def inspect(io : IO) : Nil
      io << "#<Bio::Motif::PFM " << (@id || @name.presence || "unnamed") << " width=" << width << " " << consensus << '>'
    end
  end
end
