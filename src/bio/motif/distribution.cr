module Bio::Motif
  # The exact distribution of a PSSM's scores when each position's letter is
  # drawn independently with given probabilities: the background (for false
  # positive rates) or the motif's own probabilities (for false negative
  # rates).
  #
  # Scores are rounded to multiples of `precision` and the distribution is
  # computed position by position, so it is exact for scores that are
  # multiples of `precision` and otherwise off by at most
  # `width * precision / 2` in score. A letter with score `-Infinity` never
  # reaches a finite threshold; its probability is simply missing from the
  # distribution (`#mass` is then below 1).
  class ScoreDistribution
    # The size of one step of score.
    getter precision : Float64

    # Probability of all finite scores together.
    getter mass : Float64

    # Largest number of score steps a distribution may span.
    MAX_STEPS = 20_000_000

    @lowest : Int64
    @probabilities : Array(Float64)
    @survival : Array(Float64)

    # Raises `ArgumentError` for a non-positive *precision* or a score range of
    # more than `MAX_STEPS` steps, and if *scores* and *weights* differ in shape.
    def initialize(scores : Array(Array(Float64)), weights : Array(Array(Float64)), @precision : Float64 = 0.001)
      raise ArgumentError.new("precision must be positive and finite") unless @precision > 0 && @precision.finite?
      raise ArgumentError.new("scores and weights differ in shape") unless scores.size == weights.size && scores.zip(weights).all? { |s, w| s.size == w.size }
      lowest = 0_i64
      current = [1.0]
      scores.each_with_index do |column, position|
        steps = column.map { |score| score.finite? ? (score / @precision).round.to_i64 : nil }
        finite = steps.compact
        if finite.empty?
          current = [] of Float64
          break
        end
        low, high = finite.min, finite.max
        size = current.size + (high - low)
        raise ArgumentError.new("Score range of #{size} steps at position #{position + 1} exceeds #{MAX_STEPS}; use a larger precision") if size > MAX_STEPS
        following = Array.new(size, 0.0)
        steps.each_with_index do |step, letter|
          next unless step
          weight = weights[position][letter]
          next if weight <= 0
          offset = step - low
          current.each_with_index { |probability, index| following[index + offset] += probability * weight if probability > 0 }
        end
        lowest += low
        current = following
      end
      @lowest = lowest
      @probabilities = current
      @mass = current.sum
      @survival = Array.new(current.size, 0.0)
      running = 0.0
      (current.size - 1).downto(0) do |index|
        running += current[index]
        @survival[index] = running
      end
    end

    # Lowest and highest score with a nonzero probability, or `nil` if every score is infinite.
    def range : {Float64, Float64}?
      first = @probabilities.index { |p| p > 0 }
      last = @probabilities.rindex { |p| p > 0 }
      return unless first && last
      {(@lowest + first) * @precision, (@lowest + last) * @precision}
    end

    # The probability of a score of at least *threshold*.
    def at_least(threshold : Float64) : Float64
      return 0.0 if threshold.nan?
      return 0.0 if threshold == Float64::INFINITY
      return @mass if threshold == -Float64::INFINITY
      step = (threshold / @precision).round.to_i64 - @lowest
      return @mass if step <= 0
      return 0.0 if step >= @survival.size
      @survival[step]
    end

    # The probability of a score below *threshold*, counting scores of `-Infinity`.
    def below(threshold : Float64) : Float64
      1.0 - at_least(threshold)
    end

    # The lowest score *s* with a probability above 0 for which the
    # probability of scoring at least *s* is at most *rate*, or `Infinity`
    # if no score qualifies.
    def lowest_with_tail_at_most(rate : Float64) : Float64
      @probabilities.each_with_index do |probability, index|
        return (@lowest + index) * @precision if probability > 0 && @survival[index] <= rate + 1e-12
      end
      Float64::INFINITY
    end

    # The highest score *s* with a probability above 0 for which the
    # probability of scoring below *s* is at most *rate*, or `-Infinity`
    # if no score qualifies.
    def highest_with_head_at_most(rate : Float64) : Float64
      (@probabilities.size - 1).downto(0) do |index|
        next unless @probabilities[index] > 0
        return (@lowest + index) * @precision if 1.0 - @survival[index] <= rate + 1e-12
      end
      -Float64::INFINITY
    end

    # Steps of score that have probability in either distribution, highest first
    # (used to line two distributions up).
    # :nodoc:
    def scores_descending : Array(Float64)
      result = [] of Float64
      (@probabilities.size - 1).downto(0) { |index| result << (@lowest + index) * @precision if @probabilities[index] > 0 }
      result
    end
  end
end
