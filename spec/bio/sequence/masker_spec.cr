require "../../spec_helper"

# A plain Enumerable, as BioRuby's test uses, to show that masking needs only
# `each`.
private class SimpleEnum
  include Enumerable(Int32)

  def initialize(@values : Array(Int32))
  end

  def each(& : Int32 ->) : Nil
    @values.each { |value| yield value }
  end
end

private RAW = "aaacgcattagcaccaccattaccaccacc"

private def every_tenth?(item : Int32) : Bool
  {0, 9}.includes?(item % 10)
end

describe Bio::Sequence::SequenceMasker do
  # The record from BioRuby's test_sequence_masker.rb: score i * 3, so error
  # probability 10 ** -(i * 3 / 10), at position i.
  seq = Bio::Sequence.new(RAW, entry_id: "m1", quality_scores: (0...30).map { |i| i * 3 },
    quality_score_type: :phred)

  describe "BioRuby test_sequence_masker.rb" do
    it "masks with an enumerator" do
      masked = seq.mask_with_enumerator(SimpleEnum.new((0..29).to_a), 'n') { |item| every_tenth?(item) }

      masked.seq.should eq("naacgcattnncaccaccannaccaccacn")
      seq.seq.should eq(RAW)
    end

    it "masks with a longer mask" do
      masked = seq.mask_with_enumerator(SimpleEnum.new((0..29).to_a), "-*-") { |item| every_tenth?(item) }

      masked.seq.should eq("-*-aacgcatt-*--*-caccacca-*--*-accaccac-*-")
      seq.seq.should eq(RAW)
    end

    it "deletes residues with an empty mask" do
      masked = seq.mask_with_enumerator(SimpleEnum.new((0..29).to_a), "") { |item| every_tenth?(item) }

      masked.seq.should eq("aacgcattcaccaccaaccaccac")
      seq.seq.should eq(RAW)
    end

    it "leaves positions past a shorter enumerator unmasked" do
      values = SimpleEnum.new((0..10).to_a)

      seq.mask_with_enumerator(values, 'n') { |item| item > 5 }.seq
        .should eq("aaacgcnnnnncaccaccattaccaccacc")
      seq.mask_with_enumerator(values, "") { |item| item > 5 }.seq
        .should eq("aaacgccaccaccattaccaccacc")
      seq.mask_with_enumerator(values, "-*-") { |item| item > 5 }.seq
        .should eq("aaacgc-*--*--*--*--*-caccaccattaccaccacc")
      seq.seq.should eq(RAW)
    end

    it "ignores values past the last residue" do
      values = SimpleEnum.new((0..200).to_a)

      seq.mask_with_enumerator(values, 'n') { |item| every_tenth?(item) }.seq
        .should eq("naacgcattnncaccaccannaccaccacn")
      seq.mask_with_enumerator(values, "") { |item| every_tenth?(item) }.seq
        .should eq("aacgcattcaccaccaaccaccac")
      seq.mask_with_enumerator(values, "-*-") { |item| every_tenth?(item) }.seq
        .should eq("-*-aacgcatt-*--*-caccacca-*--*-accaccac-*-")
      seq.seq.should eq(RAW)
    end

    it "masks scores below a threshold" do
      seq.mask_with_quality_score(30, 'n').seq.should eq("nnnnnnnnnngcaccaccattaccaccacc")
      seq.seq.should eq(RAW)
    end

    it "masks error probabilities above a threshold" do
      seq.mask_with_error_probability(0.001, 'n').seq.should eq("nnnnnnnnnngcaccaccattaccaccacc")
      seq.seq.should eq(RAW)
    end
  end

  describe "placement" do
    read = Bio::Sequence.new("ACGTA", entry_id: "r1", quality_scores: [5, 30, 30, 30, 5],
      quality_score_type: :phred, features: [Bio::Feature.new("misc_feature", "2..4")],
      topology: Bio::Topology::Circular)

    it "masks the first and last residues" do
      read.mask_with_quality_score(20, 'N').seq.should eq("NCGTN")
      read.mask_with_enumerator(0...5, 'N', &.==(0)).seq.should eq("NCGTA")
      read.mask_with_enumerator(0...5, 'N', &.==(4)).seq.should eq("ACGTN")
    end

    it "masks every residue or none" do
      read.mask_with_quality_score(31, 'N').seq.should eq("NNNNN")
      read.mask_with_quality_score(5, 'N').seq.should eq("ACGTA")
      read.mask_with_quality_score(Int32::MIN, 'N').should eq(read)
    end

    it "does not mask a score or probability equal to the threshold" do
      read.mask_with_quality_score(30, 'N').seq.should eq("NCGTN")
      read.mask_with_error_probability(0.001, 'N').seq.should eq("NCGTN")
      read.mask_with_error_probability(10.0 ** -0.5, 'N').seq.should eq("ACGTA")
    end

    it "compares raw scores whatever the scale" do
      solexa = read.copy_with(quality_score_type: :solexa)

      solexa.mask_with_quality_score(20, 'N').seq.should eq("NCGTN")
      unscaled = read.copy_with(quality_score_type: nil)
      unscaled.mask_with_quality_score(20, 'N').seq.should eq("NCGTN")
    end

    it "uses the error probability of the stored scale" do
      # Solexa 5 is p = 0.240 and Phred 5 is p = 0.316.
      read.mask_with_error_probability(0.3, 'N').seq.should eq("NCGTN")
      read.copy_with(quality_score_type: :solexa).mask_with_error_probability(0.3, 'N').seq
        .should eq("ACGTA")
    end

    it "keeps the mask's case and the other residues' case" do
      lower = read.copy_with(seq: "acgta")

      lower.mask_with_quality_score(20, 'N').seq.should eq("NcgtN")
      read.mask_with_quality_score(20, "x").seq.should eq("xCGTx")
    end

    it "keeps scores, features, and every other field with a one-character mask" do
      masked = read.mask_with_quality_score(20, 'N')

      masked.should eq(read.copy_with(seq: "NCGTN"))
      masked.quality_scores.try(&.to_a).should eq([5, 30, 30, 30, 5])
      masked.features.size.should eq(1)
      masked.circular?.should be_true
    end

    it "drops scores and features when the mask changes the length" do
      [read.mask_with_quality_score(20, ""), read.mask_with_quality_score(20, "NN")].each do |masked|
        masked.quality_scores.should be_nil
        masked.features.should be_empty
        masked.entry_id.should eq("r1")
        masked.quality_score_type.should eq(Bio::Sequence::QualityScoreType::Phred)
        masked.circular?.should be_true
      end
      read.mask_with_quality_score(20, "").seq.should eq("CGT")
      read.mask_with_quality_score(20, "NN").seq.should eq("NNCGTNN")
    end

    it "keeps everything when a longer mask masks nothing" do
      read.mask_with_quality_score(0, "NN").seq.should eq("ACGTA")
    end

    it "masks an empty record" do
      empty = Bio::Sequence.new("", quality_scores: [] of Int32, quality_score_type: :phred)

      empty.mask_with_quality_score(20, 'N').should eq(empty)
      empty.mask_with_error_probability(0.1, 'N').should eq(empty)
      empty.mask_with_enumerator([1, 2, 3], 'N') { true }.should eq(empty)
    end

    it "stops reading values at the last residue" do
      read.mask_with_enumerator((0..).each, 'N', &.odd?).seq.should eq("ANGNA")
      calls = 0
      read.mask_with_enumerator(0...100, 'N') { calls += 1; false }
      calls.should eq(5)
    end

    it "masks by any predicate" do
      read.mask_with_enumerator(read.seq.each_char, 'N') { |base| base == 'A' }.seq.should eq("NCGTN")
      read.mask_with_enumerator(0...read.size, '-', &.even?).seq.should eq("-C-T-")
    end
  end

  describe "errors" do
    it "rejects a mask that is not ASCII" do
      expect_raises(ArgumentError, /not ASCII/) { seq.mask_with_quality_score(20, 'é') }
      expect_raises(ArgumentError, /not ASCII/) { seq.mask_with_enumerator([1], "ñ") { true } }
    end

    it "requires quality scores to mask by quality" do
      plain = Bio::Sequence.new("ACGT", quality_score_type: :phred)

      expect_raises(ArgumentError, /no quality scores/) { plain.mask_with_quality_score(20, 'N') }
      expect_raises(ArgumentError, /no quality scores/) { plain.mask_with_error_probability(0.01, 'N') }
    end

    it "requires a scale to mask by error probability" do
      unscaled = Bio::Sequence.new("ACGT", quality_scores: [1, 2, 3, 4])

      expect_raises(ArgumentError, /no quality_score_type/) do
        unscaled.mask_with_error_probability(0.01, 'N')
      end
    end
  end
end
