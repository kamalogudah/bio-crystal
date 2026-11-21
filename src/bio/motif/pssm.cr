require "../coordinates"
require "./background"
require "./iupac"
require "./distribution"

module Bio::Motif
  # How scanning treats a window that holds an ambiguity code (IUPAC `N`, `R`,
  # `Y`, ... in DNA; `B`, `Z`, `J`, `X` in proteins) or any letter that is
  # not in the motif's alphabet.
  enum Ambiguity
    # The window is not scored and cannot be a hit. The default.
    Skip
    # The code scores as its worst compatible letter.
    Min
    # The code scores as its best compatible letter.
    Max
    # The code scores as the background-weighted mean of its compatible letters.
    Mean
  end

  # Which strands of a sequence to scan.
  enum Strands
    Forward
    Reverse
    Both
  end

  # A motif's probabilities for each letter at each position, with the
  # background they are measured against. Made by `PFM#to_pwm`.
  class PWM
    getter alphabet : String

    # Probabilities by position, then by letter in `alphabet` order. Do not modify.
    getter probabilities : Array(Array(Float64))
    getter background : Background
    getter name : String
    getter id : String?

    def initialize(@probabilities : Array(Array(Float64)), @alphabet : String, @background : Background, *,
                   @name : String = "", @id : String? = nil)
    end

    def width : Int32
      @probabilities.size
    end

    # The probability of *letter* at the zero-based *position*.
    def [](letter : Char, position : Int) : Float64
      @probabilities[position][@alphabet.index(letter.upcase) || raise KeyError.new("Letter #{letter.inspect} is not in #{@alphabet.inspect}")]
    end

    # The log-odds matrix, `log2(probability / background)`. A letter with
    # probability 0 scores `-Infinity`.
    def to_pssm : PSSM
      scores = @probabilities.map do |column|
        column.map_with_index do |p, index|
          p > 0 ? Math.log2(p / @background[@alphabet[index]]) : -Float64::INFINITY
        end
      end
      PSSM.new(scores, @alphabet, @background, probabilities: @probabilities, name: @name, id: @id)
    end
  end

  # One match of a PSSM to a sequence.
  #
  # `span` is on the sequence as given: zero-based, half-open, leftmost
  # position first, with `Bio::Strand::Forward` or `Bio::Strand::Reverse`.
  # A reverse-strand hit means the motif matches the reverse complement of
  # the sequence at `span`, so `site` (the letters of the motif's own
  # orientation, upper case) is that reverse complement, while `span` still
  # runs from the lower to the higher coordinate.
  record Hit, span : Bio::Span, score : Float64, site : String do
    def strand : Bio::Strand
      span.strand
    end

    # Zero-based start.
    def start : Int64
      span.start
    end

    # Zero-based exclusive end.
    def stop : Int64
      span.stop
    end

    # The one-based, inclusive `{first, last}` as in GFF and MEME.
    def one_based : {Int64, Int64}
      span.to_one_based
    end
  end

  # A position-specific scoring matrix: the log-odds score of each letter at
  # each position. The score of a site is the sum over positions, in bits.
  #
  # ```
  # pssm = Bio::Motif::PFM.from_sites(["ACG", "ACG", "AGT", "CCT"]).to_pssm(1.0)
  # pssm.score("ACG")
  # pssm.scan("TTACGTT", pssm.score_for_relative(0.8)).map(&.span)
  # ```
  class PSSM
    getter alphabet : String

    # Scores by position, then by letter in `alphabet` order. Do not modify.
    getter scores : Array(Array(Float64))
    getter background : Background

    # The motif's probabilities, when the PSSM came from a `PWM` (needed for
    # false negative rates), else `nil`.
    getter probabilities : Array(Array(Float64))?
    getter name : String
    getter id : String?

    # Raises `ArgumentError` for no positions, rows that do not match the
    # alphabet, a score of `NaN` or `+Infinity`, or a background that does not
    # match the alphabet.
    def initialize(scores : Array(Array(Float64)), @alphabet : String, @background : Background, *,
                   @probabilities : Array(Array(Float64))? = nil, @name : String = "", @id : String? = nil)
      raise ArgumentError.new("A PSSM needs at least one position") if scores.empty?
      raise ArgumentError.new("Background letters #{@background.alphabet.inspect} differ from the alphabet #{@alphabet.inspect}") if @background.alphabet.chars.sort != @alphabet.chars.sort
      scores.each_with_index do |row, position|
        raise ArgumentError.new("Position #{position + 1} has #{row.size} scores for #{@alphabet.size} letters") if row.size != @alphabet.size
        row.each { |value| raise ArgumentError.new("Scores must not be NaN or +Infinity (position #{position + 1})") if value.nan? || value == Float64::INFINITY }
      end
      @scores = scores.map(&.dup)
    end

    def width : Int32
      @scores.size
    end

    def nucleotide? : Bool
      @alphabet == "ACGT"
    end

    # The score of *letter* at the zero-based *position*.
    def [](letter : Char, position : Int) : Float64
      @scores[position][@alphabet.index(letter.upcase) || raise KeyError.new("Letter #{letter.inspect} is not in #{@alphabet.inspect}")]
    end

    # The highest possible score.
    def max_score : Float64
      @scores.sum(&.max)
    end

    # The lowest possible score; `-Infinity` if a position has only
    # impossible letters or any letter scores `-Infinity`.
    def min_score : Float64
      @scores.sum(&.min)
    end

    # Mean score of sites drawn from the background. `-Infinity` if any
    # letter scores `-Infinity` (use pseudocounts).
    def mean : Float64
      @scores.sum { |row| expected(row) { |s| s } }
    end

    # Standard deviation of the score of sites drawn from the background
    # (positions independent). `NaN` if any letter scores `-Infinity`.
    def std : Float64
      variance = @scores.sum do |row|
        mean = expected(row) { |s| s }
        expected(row) { |s| s * s } - mean * mean
      end
      return variance if variance.nan?
      Math.sqrt({variance, 0.0}.max)
    end

    # `(score - min) / (max - min)`: 0 for the worst site, 1 for the best
    # (the "relative score" of JASPAR-based tools). Raises `ArgumentError`
    # if every site scores alike or the minimum is `-Infinity`.
    def relative_score(score : Float64) : Float64
      (score - finite_min) / (max_score - finite_min)
    end

    # The score whose `#relative_score` is *relative*.
    def score_for_relative(relative : Float64) : Float64
      low = finite_min
      low + relative * (max_score - low)
    end

    # The score of *site*, which must be as long as the motif is wide. Case is
    # ignored and `U` is `T` for ACGT motifs. A site with a letter that
    # does not score under *ambiguity* gives `NaN`. Raises `ArgumentError`
    # for a site of the wrong length.
    def score(site : String, ambiguity : Ambiguity = Ambiguity::Skip) : Float64
      raise ArgumentError.new("Site has #{site.size} letters, the motif is #{width} wide") if site.size != width
      bytes = site.to_slice
      raise ArgumentError.new("Site is not ASCII") unless site.ascii_only?
      table = forward_table(ambiguity)
      total = 0.0
      width.times { |position| total += table[position * 256 + bytes[position]] }
      total
    end

    # The scores of the window at every start of *sequence* (a window that
    # does not score is `NaN`), for the forward strand, or for the reverse
    # strand (the motif's reverse complement against the same window, ACGT
    # motifs only). Empty if the sequence is shorter than the motif.
    def scores_along(sequence : String, strand : Bio::Strand = Bio::Strand::Forward, ambiguity : Ambiguity = Ambiguity::Skip) : Array(Float64)
      raise ArgumentError.new("Strand must be Forward or Reverse") unless strand.forward? || strand.reverse?
      table = strand.forward? ? forward_table(ambiguity) : reverse_table(ambiguity)
      bytes = sequence.to_slice
      count = bytes.size - width + 1
      return [] of Float64 if count <= 0
      Array.new(count) { |start| window_score(table, bytes, start) }
    end

    # Yields each window of *sequence* scoring at least *threshold* (so
    # `Infinity` finds none and `-Infinity` every scorable window), by
    # position and, at a position, forward before reverse.
    #
    # *strands* defaults to both for ACGT motifs and forward only otherwise;
    # asking for the reverse strand of a protein motif raises `ArgumentError`.
    # A site that scores on both strands is reported on both (a palindrome
    # is two hits at one span). A non-ASCII sequence raises `ArgumentError`.
    def each_hit(sequence : String, threshold : Float64, *, strands : Strands? = nil,
                 ambiguity : Ambiguity = Ambiguity::Skip, & : Hit ->) : Nil
      strands ||= nucleotide? ? Strands::Both : Strands::Forward
      if !strands.forward? && !nucleotide?
        raise ArgumentError.new("Only ACGT motifs have a reverse strand, not #{@alphabet.inspect}")
      end
      raise ArgumentError.new("Sequence is not ASCII") unless sequence.ascii_only?
      bytes = sequence.to_slice
      last = bytes.size - width
      return if last < 0
      forward = strands.reverse? ? nil : forward_table(ambiguity)
      reverse = strands.forward? ? nil : reverse_table(ambiguity)
      (0..last).each do |start|
        if forward && (forward_score = window_score(forward, bytes, start)) >= threshold
          site = String.new(bytes[start, width]).upcase
          site = site.tr("U", "T") if nucleotide?
          yield Hit.new(Bio::Span.new(start, start + width, strand: Bio::Strand::Forward), forward_score, site)
        end
        if reverse && (reverse_score = window_score(reverse, bytes, start)) >= threshold
          yield Hit.new(Bio::Span.new(start, start + width, strand: Bio::Strand::Reverse), reverse_score,
            IUPAC.reverse_complement(bytes[start, width]))
        end
      end
    end

    # `#each_hit` collected into an array.
    def scan(sequence : String, threshold : Float64, *, strands : Strands? = nil, ambiguity : Ambiguity = Ambiguity::Skip) : Array(Hit)
      hits = [] of Hit
      each_hit(sequence, threshold, strands: strands, ambiguity: ambiguity) { |hit| hits << hit }
      hits
    end

    # The distribution of scores of sites drawn from the background.
    def background_distribution(precision : Float64 = 0.001) : ScoreDistribution
      ScoreDistribution.new(@scores, @scores.map { |row| row.map_with_index { |_, i| @background[@alphabet[i]] } }, precision)
    end

    # The distribution of scores of sites drawn from the motif's own
    # probabilities. Raises `ArgumentError` for a PSSM not made from a `PWM`.
    def motif_distribution(precision : Float64 = 0.001) : ScoreDistribution
      ScoreDistribution.new(@scores, probabilities || raise(ArgumentError.new("This PSSM has no motif probabilities")), precision)
    end

    # The lowest score whose false positive rate, the chance that a
    # background site scores at least that, is at most *fpr* (0..1);
    # `Infinity` if even the best site is too likely. See `ScoreDistribution`
    # for the rounding of *precision*.
    def threshold_fpr(fpr : Float64, precision : Float64 = 0.001) : Float64
      check_rate(fpr, "fpr")
      background_distribution(precision).lowest_with_tail_at_most(fpr)
    end

    # The highest score whose false negative rate, the chance that a site
    # drawn from the motif scores below it, is at most *fnr* (0..1);
    # `-Infinity` if none is. Needs `#probabilities`.
    def threshold_fnr(fnr : Float64, precision : Float64 = 0.001) : Float64
      check_rate(fnr, "fnr")
      motif_distribution(precision).highest_with_head_at_most(fnr)
    end

    # The highest score at which the false negative rate is at most
    # *rate_proportion* times the false positive rate: with 1.0, the point
    # where the two curves cross. Needs `#probabilities`.
    def threshold_balanced(rate_proportion : Float64 = 1.0, precision : Float64 = 0.001) : Float64
      raise ArgumentError.new("rate_proportion must be positive") unless rate_proportion > 0
      background = background_distribution(precision)
      motif = motif_distribution(precision)
      (background.scores_descending | motif.scores_descending).sort.reverse_each do |score|
        return score if motif.below(score) <= rate_proportion * background.at_least(score) + 1e-12
      end
      -Float64::INFINITY
    end

    # The matrix of the opposite strand: positions reversed and A/T, C/G
    # exchanged. Raises `ArgumentError` unless the alphabet is ACGT.
    def reverse_complement : PSSM
      raise ArgumentError.new("Reverse complement needs an ACGT motif, not #{@alphabet.inspect}") unless nucleotide?
      PSSM.new(@scores.reverse.map { |row| complement_row(row) }, @alphabet, @background,
        probabilities: @probabilities.try(&.reverse.map { |row| complement_row(row) }), name: @name, id: @id)
    end

    private def complement_row(row : Array(Float64)) : Array(Float64)
      [row[3], row[2], row[1], row[0]]
    end

    private def expected(row : Array(Float64), & : Float64 -> Float64) : Float64
      total = 0.0
      row.each_with_index { |score, index| total += @background[@alphabet[index]] * yield(score) }
      total
    end

    private def finite_min : Float64
      low = min_score
      raise ArgumentError.new("The lowest score is not finite; add pseudocounts") unless low.finite?
      raise ArgumentError.new("Every site scores alike") if max_score == low
      low
    end

    private def check_rate(rate : Float64, what : String) : Nil
      raise ArgumentError.new("#{what} must be between 0 and 1, not #{rate}") unless 0.0 <= rate <= 1.0
    end

    private def window_score(table : Array(Float64), bytes : Bytes, start : Int32) : Float64
      total = 0.0
      width.times { |position| total += table.unsafe_fetch(position * 256 + bytes.unsafe_fetch(start + position)) }
      total
    end

    # The score of every byte at every position, `NaN` where the policy
    # gives no score.
    @forward_tables = {} of Ambiguity => Array(Float64)
    @reverse_tables = {} of Ambiguity => Array(Float64)

    private def forward_table(ambiguity : Ambiguity) : Array(Float64)
      @forward_tables[ambiguity] ||= build_forward_table(ambiguity)
    end

    # Reverse-strand table: for the window letter at position `k`, the score
    # at motif position `width - 1 - k` of its complement.
    private def reverse_table(ambiguity : Ambiguity) : Array(Float64)
      @reverse_tables[ambiguity] ||= begin
        raise ArgumentError.new("Only ACGT motifs have a reverse strand") unless nucleotide?
        forward = forward_table(ambiguity)
        Array.new(width * 256) do |index|
          k, byte = index.divmod(256)
          forward[(width - 1 - k) * 256 + IUPAC::COMPLEMENT[byte]]
        end
      end
    end

    private def build_forward_table(ambiguity : Ambiguity) : Array(Float64)
      table = Array.new(width * 256, Float64::NAN)
      256.times do |byte|
        letter = byte < 128 ? byte.chr.upcase : nil
        next unless letter
        letter = 'T' if letter == 'U' && nucleotide?
        direct = @alphabet.index(letter)
        compatible = direct ? [direct] : ambiguity_indices(letter)
        next if compatible.empty?
        width.times do |position|
          row = @scores[position]
          table[position * 256 + byte] = if direct
                                           row[direct]
                                         else
                                           case ambiguity
                                           in .skip? then Float64::NAN
                                           in .min?  then compatible.min_of { |i| row[i] }
                                           in .max?  then compatible.max_of { |i| row[i] }
                                           in .mean?
                                             weight = compatible.sum { |i| @background[@alphabet[i]] }
                                             compatible.sum { |i| @background[@alphabet[i]] * row[i] } / weight
                                           end
                                         end
        end
      end
      table
    end

    private def ambiguity_indices(letter : Char) : Array(Int32)
      codes = nucleotide? ? IUPAC::NUCLEOTIDE[letter]? : IUPAC::PROTEIN[letter]?
      return [] of Int32 unless codes
      codes.chars.compact_map { |c| @alphabet.index(c) }
    end
  end
end
