module Bio
  class Sequence
    # The scale of `Bio::Sequence#quality_scores`. The scale is never guessed
    # from the values; see `Bio::Sequence::QualityScore` for conversions.
    enum QualityScoreType
      # Phred: `-10 log10(p)` for error probability `p`.
      Phred
      # Solexa: `-10 log10(p / (1 - p))`.
      Solexa
    end

    # Conversions between Phred and Solexa quality scores and error
    # probabilities, ported from BioRuby's `Bio::Sequence::QualityScore`.
    #
    # ```
    # Bio::Sequence::QualityScore::Phred.error_probability(20)        # => 0.01
    # Bio::Sequence::QualityScore::Phred.from_error_probability(0.01) # => 20
    # Bio::Sequence::QualityScore::Phred.to_solexa(10)                # => 10 (9.54 rounded)
    # Bio::Sequence::QualityScore::Solexa.to_phred(-5)                # => 1  (1.19 rounded)
    #
    # Bio::Sequence::QualityScore.convert([0, 10, 40], from: :phred, to: :solexa)
    # # => [-3077, 10, 40]
    # ```
    #
    # ## What is stored
    #
    # `Bio::Sequence#quality_scores` holds decoded integer scores, one per
    # residue, on the scale named by `Bio::Sequence#quality_score_type`. A
    # record never holds FASTQ characters, and the scale is never inferred
    # from the values: a parser sets it from the encoding it was told to read.
    #
    # ## How scores map to FASTQ characters
    #
    # Each FASTQ variant writes a score as one ASCII character, `score +
    # offset`. FASTQ support (Phase 2) decodes to and encodes from the stored
    # scores with these offsets:
    #
    # | FASTQ variant | Scale | Character | Scores | Characters |
    # | --- | --- | --- | --- | --- |
    # | Sanger, Illumina 1.8+ | `Phred` | score + 33 | 0 to 93 | `!` to `~` |
    # | Solexa, Illumina 1.0 | `Solexa` | score + 64 | -5 to 62 | `;` to `~` |
    # | Illumina 1.3 to 1.7 | `Phred` | score + 64 | 0 to 62 | `@` to `~` |
    #
    # The variant is always an explicit reader and writer option. A record
    # whose characters all lie between `@` and `~` is valid in all three, so
    # the variant is never guessed, not even from a single record. The
    # conversions here do not clamp to these ranges; the FASTQ writer decides
    # what to do with a score its variant cannot hold.
    #
    # ## Rounding and range
    #
    # * Scores are `Int32`. A converted score is rounded to the nearest
    #   integer, halves away from zero, as BioRuby (Ruby's `Float#round`)
    #   does.
    # * Phred scores cannot be negative (an error probability is at most 1),
    #   so a negative Phred score raises `ArgumentError`. Solexa scores may be
    #   any integer.
    # * A probability outside 0 to 1, or NaN, raises `ArgumentError`.
    # * A probability of 0, and on the Solexa scale also 1, has no finite
    #   score. As in BioRuby, these are treated as `Float64::MIN_POSITIVE`,
    #   so they give the largest scores the conversions return: 3077 and
    #   -3077. Phred 0 (probability 1) likewise gives Solexa -3077.
    #
    # ## Differences from BioRuby
    #
    # BioRuby's `Phred` and `Solexa` modules are mixed into its FASTQ classes
    # and work on arrays (`q2p`, `p2q`, `convert_scores_to_solexa`, ...).
    # Here the scale modules convert one value, and `QualityScore.convert`,
    # `QualityScore.error_probabilities`, and
    # `QualityScore.from_error_probabilities` convert lists between named
    # scales. BioRuby turns negative Phred scores into probability 1 and
    # probabilities above 1 into negative scores, and returns `-Infinity` for
    # Solexa probability 1; these raise or clamp as listed above.
    module QualityScore
      # The probability that the most extreme scores stand for; see
      # "Rounding and range".
      private SMALLEST = Float64::MIN_POSITIVE

      # `10 / ln(10)`: turns a natural logarithm into decibels.
      private DECIBELS = 10 / Math.log(10.0)

      # Phred quality scores: `Q = -10 log10(p)`.
      module Phred
        # Returns the error probability of Phred *score*: `10 ** (-score /
        # 10)`.
        #
        # Raises `ArgumentError` if *score* is negative.
        def self.error_probability(score : Int32) : Float64
          QualityScore.check_phred(score)
          10.0 ** (-score / 10.0)
        end

        # Returns the Phred score of error probability *probability*,
        # rounded. A probability of 0 gives 3077.
        #
        # Raises `ArgumentError` unless *probability* is between 0 and 1.
        def self.from_error_probability(probability : Float64) : Int32
          QualityScore.check_probability(probability)
          QualityScore.rounded(-10 * Math.log10({probability, SMALLEST}.max))
        end

        # Returns the Solexa score with the same error probability as Phred
        # *score*, rounded: `10 log10(10 ** (score / 10) - 1)`. Phred 0
        # (probability 1) gives -3077.
        #
        # Raises `ArgumentError` if *score* is negative.
        def self.to_solexa(score : Int32) : Int32
          QualityScore.check_phred(score)
          return QualityScore.rounded(10 * Math.log10(SMALLEST)) if score == 0
          # score + 10 log10(1 - 10 ** (-score / 10)), which cannot overflow.
          QualityScore.rounded(score + DECIBELS * Math.log(-Math.expm1(-score / DECIBELS)))
        end
      end

      # Solexa quality scores: `Q = -10 log10(p / (1 - p))`.
      module Solexa
        # Returns the error probability of Solexa *score*: `1 / (1 + 10 **
        # (score / 10))`.
        def self.error_probability(score : Int32) : Float64
          1.0 / (1.0 + 10.0 ** (score / 10.0))
        end

        # Returns the Solexa score of error probability *probability*,
        # rounded. A probability of 0 gives 3077, and 1 gives -3077.
        #
        # Raises `ArgumentError` unless *probability* is between 0 and 1.
        def self.from_error_probability(probability : Float64) : Int32
          QualityScore.check_probability(probability)
          odds = (probability / (1.0 - probability)).clamp(SMALLEST, 1.0 / SMALLEST)
          QualityScore.rounded(-10 * Math.log10(odds))
        end

        # Returns the Phred score with the same error probability as Solexa
        # *score*, rounded: `10 log10(10 ** (score / 10) + 1)`. The result
        # is never negative.
        def self.to_phred(score : Int32) : Int32
          # Factor out the larger term so that neither form can overflow.
          if score >= 0
            QualityScore.rounded(score + DECIBELS * Math.log1p(10.0 ** (-score / 10.0)))
          else
            QualityScore.rounded(DECIBELS * Math.log1p(10.0 ** (score / 10.0)))
          end
        end
      end

      # Returns *scores* converted from scale *from* to scale *to*, rounded.
      # Converting to the same scale returns the scores unchanged (but still
      # checks that Phred scores are not negative).
      #
      # Raises `ArgumentError` for a negative Phred score.
      def self.convert(scores : Enumerable(Int32), *, from : QualityScoreType,
                       to : QualityScoreType) : Array(Int32)
        case {from, to}
        when {QualityScoreType::Phred, QualityScoreType::Solexa}
          collect(scores) { |score| Phred.to_solexa(score) }
        when {QualityScoreType::Solexa, QualityScoreType::Phred}
          collect(scores) { |score| Solexa.to_phred(score) }
        else
          collect(scores) { |score| from.phred? ? check_phred(score) : score }
        end
      end

      # Returns the error probability of each score on scale *type*.
      #
      # Raises `ArgumentError` for a negative Phred score.
      def self.error_probabilities(scores : Enumerable(Int32), type : QualityScoreType) : Array(Float64)
        if type.phred?
          collect(scores) { |score| Phred.error_probability(score) }
        else
          collect(scores) { |score| Solexa.error_probability(score) }
        end
      end

      # Returns the score on scale *type* of each error probability, rounded.
      #
      # Raises `ArgumentError` for a probability outside 0 to 1.
      def self.from_error_probabilities(probabilities : Enumerable(Float64),
                                        type : QualityScoreType) : Array(Int32)
        if type.phred?
          collect(probabilities) { |probability| Phred.from_error_probability(probability) }
        else
          collect(probabilities) { |probability| Solexa.from_error_probability(probability) }
        end
      end

      # Like `Enumerable#map`, but always an `Array`: `Slice#map` gives a
      # `Slice`.
      private def self.collect(items : Enumerable(T), & : T -> U) : Array(U) forall T, U
        result = [] of U
        items.each { |item| result << yield item }
        result
      end

      # :nodoc:
      def self.check_phred(score : Int32) : Int32
        raise ArgumentError.new("Phred score #{score} is negative") if score < 0
        score
      end

      # :nodoc:
      def self.check_probability(probability : Float64) : Nil
        unless 0.0 <= probability <= 1.0
          raise ArgumentError.new("Error probability #{probability} is not between 0 and 1")
        end
      end

      # :nodoc:
      def self.rounded(score : Float64) : Int32
        score.round(:ties_away).to_i32
      end
    end
  end
end
