require "../../spec_helper"

private alias QualityScore = Bio::Sequence::QualityScore
private alias Phred = Bio::Sequence::QualityScore::Phred
private alias Solexa = Bio::Sequence::QualityScore::Solexa
private alias QualityScoreType = Bio::Sequence::QualityScoreType

# Inputs and expected values restated from BioRuby's test_quality_score.rb.
private QUERY                    = (-20..100).to_a
private PHRED_TO_SOLEXA_1_TO_100 = [-6, -2, 0, 2, 3, 5, 6, 7, 8, 10] + (11..100).to_a
private SOLEXA_TO_PHRED          = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 2, 2, 3,
                                    3, 4, 4, 5, 5, 6, 7, 8, 9, 10, 10] + (11..100).to_a
private SOLEXA_QUERY = [-200, -175, -150, -125, -100, -75, -50, -25] + QUERY
private SOLEXA_P2Q   = [-150, -125, -100, -75, -50, -25] + QUERY

# Floats agree to the relative tolerance BioRuby's tests use.
private def be_close_to(expected : Float64)
  be_close(expected, expected.abs * Float64::EPSILON * 1024)
end

describe Bio::Sequence::QualityScore do
  describe "BioRuby test_quality_score.rb" do
    it "converts Phred 1 to 100 to Solexa" do
      (1..100).map { |score| Phred.to_solexa(score) }.should eq(PHRED_TO_SOLEXA_1_TO_100)
      QualityScore.convert(1..100, from: :phred, to: :solexa).should eq(PHRED_TO_SOLEXA_1_TO_100)
    end

    it "converts Solexa to Phred" do
      QUERY.map { |score| Solexa.to_phred(score) }.should eq(SOLEXA_TO_PHRED)
      QualityScore.convert(QUERY, from: :solexa, to: :phred).should eq(SOLEXA_TO_PHRED)
    end

    it "leaves scores unchanged when the scale does not change" do
      QualityScore.convert(QUERY, from: :solexa, to: :solexa).should eq(QUERY)
      QualityScore.convert(0..100, from: :phred, to: :phred).should eq((0..100).to_a)
    end

    it "converts Phred scores to error probabilities and back" do
      probabilities = QualityScore.error_probabilities(0..100, :phred)

      probabilities[0].should eq(1.0)
      probabilities[3].should be_close_to(0.501187233627272)
      probabilities[10].should be_close_to(0.1)
      probabilities[53].should be_close_to(5.01187233627273e-06)
      probabilities[100].should be_close_to(1.0e-10)
      probabilities.each_with_index { |probability, score| probability.should be_close_to(10.0 ** (-score / 10.0)) }
      QualityScore.from_error_probabilities(probabilities, :phred).should eq((0..100).to_a)
    end

    it "converts Solexa scores to error probabilities and back" do
      probabilities = QualityScore.error_probabilities(SOLEXA_QUERY, :solexa)

      expected = {-200 => 1.0, -150 => 0.999999999999999, -100 => 0.9999999999,
                  -25 => 0.99684769081674, -20 => 0.99009900990099, -5 => 0.759746926647958,
                  0 => 0.5, 10 => 0.0909090909090909, 30 => 0.000999000999000999,
                  100 => 9.999999999e-11}
      expected.each do |score, probability|
        probabilities[SOLEXA_QUERY.index!(score)].should be_close_to(probability)
      end

      scores = QualityScore.from_error_probabilities(probabilities, :solexa)
      scores[2..].should eq(SOLEXA_P2Q)
      scores[0].should be < -150
      scores[1].should be < -150
    end

    it "reads BioRuby's rounded Solexa probabilities back to the same scores" do
      upstream = [1.0, 1.0, 0.999999999999999, 0.999999999999684, 0.9999999999,
                  0.999999968377224, 0.999990000099999, 0.99684769081674]

      scores = QualityScore.from_error_probabilities(upstream, :solexa)
      scores[2..].should eq([-150, -125, -100, -75, -50, -25])
      scores[0, 2].should eq([-3077, -3077])
    end
  end

  describe "rounding" do
    it "rounds to the nearest score" do
      Phred.to_solexa(10).should eq(10) # 9.54
      Phred.to_solexa(3).should eq(0)   # -0.02
      Solexa.to_phred(-5).should eq(1)  # 1.19
      Solexa.to_phred(0).should eq(3)   # 3.01
      Phred.from_error_probability(0.5).should eq(3)
    end

    it "rounds on either side of a half" do
      # Phred 2.5 is probability 10 ** -0.25 = 0.56234...
      Phred.from_error_probability(0.5623).should eq(3)
      Phred.from_error_probability(0.5624).should eq(2)
      # Solexa -2.5 is probability 1 / (1 + 10 ** -0.25) = 0.64006...
      Solexa.from_error_probability(0.6400).should eq(-2)
      Solexa.from_error_probability(0.6401).should eq(-3)
    end

    it "rounds halves away from zero, as BioRuby does" do
      # No probability converts to an exact half, so check the rounding step.
      QualityScore.rounded(2.5).should eq(3)
      QualityScore.rounded(-2.5).should eq(-3)
      QualityScore.rounded(0.5).should eq(1)
    end
  end

  describe "range" do
    it "rejects negative Phred scores" do
      expect_raises(ArgumentError, "Phred score -1 is negative") { Phred.to_solexa(-1) }
      expect_raises(ArgumentError, /negative/) { Phred.error_probability(-1) }
      expect_raises(ArgumentError, /negative/) { QualityScore.convert([3, -1], from: :phred, to: :solexa) }
      expect_raises(ArgumentError, /negative/) { QualityScore.convert([-1], from: :phred, to: :phred) }
      expect_raises(ArgumentError, /negative/) { QualityScore.error_probabilities([-20], :phred) }
    end

    it "accepts any Solexa score" do
      Solexa.to_phred(Int32::MIN).should eq(0)
      Solexa.to_phred(Int32::MAX).should eq(Int32::MAX)
      Solexa.error_probability(Int32::MIN).should eq(1.0)
      Solexa.error_probability(Int32::MAX).should eq(0.0)
    end

    it "converts the largest Phred scores without overflow" do
      Phred.to_solexa(Int32::MAX).should eq(Int32::MAX)
      Phred.to_solexa(10_000).should eq(10_000)
      Phred.error_probability(Int32::MAX).should eq(0.0)
    end

    it "rejects probabilities outside 0 to 1" do
      [-0.1, 1.0000001, Float64::NAN, Float64::INFINITY, -Float64::INFINITY].each do |probability|
        expect_raises(ArgumentError, /not between 0 and 1/) { Phred.from_error_probability(probability) }
        expect_raises(ArgumentError, /not between 0 and 1/) { Solexa.from_error_probability(probability) }
      end
    end

    it "clamps probabilities without a finite score to +/-3077" do
      Phred.from_error_probability(0.0).should eq(3077)
      Phred.from_error_probability(1.0).should eq(0)
      Solexa.from_error_probability(0.0).should eq(3077)
      Solexa.from_error_probability(1.0).should eq(-3077)
      Phred.to_solexa(0).should eq(-3077)
    end

    it "stays monotonic below the smallest normal probability" do
      Phred.from_error_probability(Float64::MIN_POSITIVE).should eq(3077)
      Phred.from_error_probability(Float64::MIN_POSITIVE / 1e10).should eq(3077)
      Solexa.from_error_probability(Float64::MIN_POSITIVE / 1e10).should eq(3077)
      Solexa.from_error_probability(1.0 - Float64::EPSILON).should be > -3077
    end

    it "keeps conversions monotonic" do
      phred = (0..200).map { |score| Phred.to_solexa(score) }
      phred.each_cons_pair { |a, b| a.should be <= b }
      solexa = (-200..200).map { |score| Solexa.to_phred(score) }
      solexa.each_cons_pair { |a, b| a.should be <= b }
    end

    it "round-trips Phred scores used by FASTQ through Solexa and back" do
      # Below Phred 10 the Solexa scale is coarser, so only higher scores
      # survive the round trip exactly.
      (10..93).each { |score| Solexa.to_phred(Phred.to_solexa(score)).should eq(score) }
      (-5..62).each { |score| Phred.to_solexa(Solexa.to_phred(score)).should be_close(score, 3) }
    end

    it "converts empty lists" do
      QualityScore.convert([] of Int32, from: :phred, to: :solexa).should eq([] of Int32)
      QualityScore.error_probabilities([] of Int32, :solexa).should eq([] of Float64)
      QualityScore.from_error_probabilities([] of Float64, :phred).should eq([] of Int32)
    end

    it "returns arrays for read-only slices" do
      scores = Slice.new(3, read_only: true) { |i| i * 10 }

      QualityScore.convert(scores, from: :phred, to: :solexa).should eq([-3077, 10, 20])
      QualityScore.error_probabilities(scores, :phred).should be_a(Array(Float64))
    end
  end
end

describe Bio::Sequence do
  describe "quality scale" do
    read = Bio::Sequence.new("ACGT", entry_id: "r1", quality_scores: [40, 3, 20, 10],
      quality_score_type: QualityScoreType::Phred)

    it "gives error probabilities on the stored scale" do
      read.error_probabilities.try(&.map(&.round(4))).should eq([0.0001, 0.5012, 0.01, 0.1])

      solexa = read.copy_with(quality_score_type: QualityScoreType::Solexa)
      solexa.error_probabilities.try(&.first).should eq(1 / 10001.0)
    end

    it "is nil without quality scores" do
      Bio::Sequence.new("ACGT").error_probabilities.should be_nil
      Bio::Sequence.new("ACGT", quality_score_type: :phred).error_probabilities.should be_nil
    end

    it "never guesses the scale" do
      unscaled = Bio::Sequence.new("AC", quality_scores: [30, 30])

      expect_raises(ArgumentError, /no quality_score_type/) { unscaled.error_probabilities }
      expect_raises(ArgumentError, /no quality_score_type/) { unscaled.convert_quality_scores(:solexa) }
    end

    it "converts the scores of a record and records the new scale" do
      solexa = read.convert_quality_scores(:solexa)

      solexa.quality_scores.try(&.to_a).should eq([40, 0, 20, 10])
      solexa.quality_score_type.should eq(QualityScoreType::Solexa)
      solexa.seq.should eq("ACGT")
      solexa.entry_id.should eq("r1")
      solexa.quality_scores.try(&.read_only?).should be_true
      read.quality_scores.try(&.to_a).should eq([40, 3, 20, 10])

      solexa.convert_quality_scores(:phred).quality_scores.try(&.to_a).should eq([40, 3, 20, 10])
      read.convert_quality_scores(:phred).should eq(read)
    end

    it "only sets the scale of a record without scores" do
      converted = Bio::Sequence.new("AC").convert_quality_scores(:solexa)

      converted.quality_scores.should be_nil
      converted.quality_score_type.should eq(QualityScoreType::Solexa)
    end
  end
end
