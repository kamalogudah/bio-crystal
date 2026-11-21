require "../../spec_helper"

alias MPFM = Bio::Motif::PFM

# Counts A 4 C 2 G 1 T 1 at both positions: probabilities 1/2, 1/4, 1/8, 1/8
# against a uniform background, so the scores are the whole numbers 1, 0, -1, -1.
private def whole : Bio::Motif::PSSM
  MPFM.new([[4.0, 2.0, 1.0, 1.0], [4.0, 2.0, 1.0, 1.0]]).to_pssm
end

describe Bio::Motif::PSSM do
  describe "scores" do
    it "sums log-odds over positions: three sites worked by hand" do
      pssm = MPFM.from_sites(["ACG", "ACG", "AGT", "CCT"]).to_pssm
      # A 3/4 -> log2(3), C 3/4 -> log2(3), G 2/4 -> log2(2) = 1
      pssm.score("ACG").should be_close(2 * Math.log2(3) + 1, 1e-12)
      pssm.score("acg").should be_close(2 * Math.log2(3) + 1, 1e-12)
      pssm.score("CCT").should be_close(Math.log2(1) + Math.log2(3) + 1, 1e-12) # C 1/4 -> 0
      pssm.score("ACG").should be_close(4.169925001442312, 1e-12)
      pssm.score("ATG").should eq(-Float64::INFINITY) # no T at position 2
      pssm.max_score.should be_close(4.169925001442312, 1e-12)
      pssm.min_score.should eq(-Float64::INFINITY)
    end

    it "with pseudocounts spread by the background" do
      pssm = MPFM.from_sites(["ACG", "ACG", "AGT", "CCT"]).to_pssm(1.0)
      # position 1: A (3 + 0.25) / 5 = 0.65 -> log2(2.6); position 2: C (3 + .25)/5 -> log2(2.6);
      # position 3: G (2 + .25)/5 = 0.45 -> log2(1.8)
      pssm.score("ACG").should be_close(2 * Math.log2(2.6) + Math.log2(1.8), 1e-12)
      # an unseen letter: 0.25 / 5 = 0.05 -> log2(0.2)
      pssm.score("ATG").should be_close(Math.log2(2.6) + Math.log2(0.2) + Math.log2(1.8), 1e-12)
      pssm.min_score.should be_close(Math.log2(0.2) + Math.log2(0.2) + Math.log2(0.2), 1e-12)
    end

    it "uses a non-uniform background" do
      bg = Bio::Motif::Background.new({'A' => 0.4, 'C' => 0.1, 'G' => 0.1, 'T' => 0.4})
      pssm = MPFM.new([[8.0, 0.0, 2.0, 0.0]]).to_pssm(0.0, bg)
      pssm['A', 0].should be_close(Math.log2(0.8 / 0.4), 1e-12)
      pssm['G', 0].should be_close(Math.log2(0.2 / 0.1), 1e-12)
      pssm['C', 0].should eq(-Float64::INFINITY)
    end

    it "gives NaN for a site it cannot score and raises for the wrong length" do
      pssm = whole
      pssm.score("AN").nan?.should be_true
      pssm.score("A-").nan?.should be_true
      expect_raises(ArgumentError, /3 letters/) { pssm.score("ACG") }
      pssm.score("AA").should eq(2.0)
      pssm.score("AC").should eq(1.0)
    end

    it "reads U as T and ignores case" do
      MPFM.new([[1.0, 1.0, 1.0, 5.0]]).to_pssm.score("u").should eq(MPFM.new([[1.0, 1.0, 1.0, 5.0]]).to_pssm.score("T"))
    end

    it "has relative scores from 0 (worst) to 1 (best)" do
      pssm = whole
      pssm.relative_score(2.0).should eq(1.0)
      pssm.relative_score(-2.0).should eq(0.0)
      pssm.relative_score(0.0).should eq(0.5)
      pssm.score_for_relative(0.75).should eq(1.0)
      expect_raises(ArgumentError, /pseudocounts/) { MPFM.from_sites(["AC", "AG"]).to_pssm.relative_score(1.0) }
      expect_raises(ArgumentError, /alike/) { MPFM.new([[1.0, 1.0, 1.0, 1.0]]).to_pssm.relative_score(0.0) }
    end

    it "has the mean and standard deviation under the background" do
      pssm = whole
      # per position: mean 1/4 * 1 + 1/4 * 0 + 1/2 * -1 = -1/4; E[s^2] = 1/4 + 1/2 = 3/4
      pssm.mean.should be_close(-0.5, 1e-12)
      pssm.std.should be_close(Math.sqrt(2 * (0.75 - 0.0625)), 1e-12)
      pssm.max_score.should eq(2.0)
      pssm.min_score.should eq(-2.0)
      MPFM.from_sites(["AC", "AG"]).to_pssm.mean.should eq(-Float64::INFINITY)
      MPFM.from_sites(["AC", "AG"]).to_pssm.std.nan?.should be_true
    end

    it "rejects scores it cannot use" do
      bg = Bio::Motif::Background.uniform("ACGT")
      expect_raises(ArgumentError, /NaN/) { Bio::Motif::PSSM.new([[0.0, 0.0, 0.0, Float64::NAN]], "ACGT", bg) }
      expect_raises(ArgumentError, /Infinity/) { Bio::Motif::PSSM.new([[0.0, 0.0, 0.0, Float64::INFINITY]], "ACGT", bg) }
      expect_raises(ArgumentError, /at least one/) { Bio::Motif::PSSM.new([] of Array(Float64), "ACGT", bg) }
      expect_raises(ArgumentError, /differ/) { Bio::Motif::PSSM.new([[0.0, 0.0]], "AC", bg) }
    end

    it "reverse complements the matrix and its probabilities" do
      pfm = MPFM.from_sites(["ACG", "ACG", "AGT", "CCT"])
      pssm = pfm.to_pssm(1.0)
      rc = pssm.reverse_complement
      rc.score("CGT").should be_close(pssm.score("ACG"), 1e-12)
      rc.probabilities.should eq(pfm.reverse_complement.to_pwm(1.0).probabilities)
      rc.reverse_complement.scores.should eq(pssm.scores)
    end
  end

  describe "score distribution and thresholds" do
    # Background distribution of `whole`: letter scores 1 (1/4), 0 (1/4), -1 (1/2), so
    #   score  2: 1/16   1: 2/16   0: 5/16   -1: 4/16   -2: 4/16      (P >= t: 1/16, 3/16, 8/16, 12/16, 1)
    # Motif distribution (1/2, 1/4, 1/8, 1/8):
    #   score  2: 4/16   1: 4/16   0: 5/16   -1: 2/16   -2: 1/16      (P >= t: 4/16, 8/16, 13/16, 15/16, 1)
    it "computes the background distribution exactly for whole-number scores" do
      d = whole.background_distribution
      d.range.should eq({-2.0, 2.0})
      d.mass.should be_close(1.0, 1e-12)
      {2.0 => 1 / 16.0, 1.0 => 3 / 16.0, 0.0 => 8 / 16.0, -1.0 => 12 / 16.0, -2.0 => 1.0}.each do |t, p|
        d.at_least(t).should be_close(p, 1e-12)
      end
      d.at_least(2.5).should eq(0.0)
      d.at_least(-3.0).should be_close(1.0, 1e-12)
      d.at_least(Float64::INFINITY).should eq(0.0)
      d.at_least(-Float64::INFINITY).should be_close(1.0, 1e-12)
      d.below(0.0).should be_close(8 / 16.0, 1e-12)
    end

    it "computes the motif distribution" do
      d = whole.motif_distribution
      {2.0 => 4 / 16.0, 1.0 => 8 / 16.0, 0.0 => 13 / 16.0, -1.0 => 15 / 16.0, -2.0 => 1.0}.each do |t, p|
        d.at_least(t).should be_close(p, 1e-12)
      end
    end

    it "picks the lowest score whose false positive rate is within the limit" do
      pssm = whole
      pssm.threshold_fpr(1 / 16.0).should eq(2.0)
      pssm.threshold_fpr(0.1).should eq(2.0)
      pssm.threshold_fpr(3 / 16.0).should eq(1.0)
      pssm.threshold_fpr(0.5).should eq(0.0)
      pssm.threshold_fpr(0.75).should eq(-1.0)
      pssm.threshold_fpr(1.0).should eq(-2.0)
      pssm.threshold_fpr(0.01).should eq(Float64::INFINITY) # even the best site is likelier
      pssm.threshold_fpr(0.0).should eq(Float64::INFINITY)
    end

    it "picks the highest score whose false negative rate is within the limit" do
      pssm = whole
      pssm.threshold_fnr(0.0).should eq(-2.0)
      pssm.threshold_fnr(1 / 16.0).should eq(-1.0)
      pssm.threshold_fnr(0.1).should eq(-1.0)
      pssm.threshold_fnr(3 / 16.0).should eq(0.0)
      pssm.threshold_fnr(0.5).should eq(1.0)
      pssm.threshold_fnr(0.75).should eq(2.0)
      pssm.threshold_fnr(1.0).should eq(2.0)
    end

    it "balances the two rates" do
      pssm = whole
      # highest t with FNR(t) <= FPR(t): t = 0 (3/16 vs 8/16); at t = 1 it is 8/16 vs 3/16
      pssm.threshold_balanced.should eq(0.0)
      # with FNR <= FPR / 4: t = 0 gives 3/16 > 2/16, t = -1 gives 1/16 <= 3/16
      pssm.threshold_balanced(0.25).should eq(-1.0)
      pssm.threshold_balanced(4.0).should eq(1.0) # t = 1: 8/16 <= 12/16
    end

    it "keeps scores that are not whole numbers within half a precision step per position" do
      pssm = MPFM.from_sites(["ACG", "ACG", "AGT", "CCT"]).to_pssm(1.0)
      # the best site (ACG, 2 log2(2.6) + log2(1.8) = 3.6) has background probability 1/64 > 0.01
      pssm.threshold_fpr(0.01).should eq(Float64::INFINITY)
      exact = pssm.threshold_fpr(0.05, 0.0001)
      coarse = pssm.threshold_fpr(0.05, 0.1)
      exact.finite?.should be_true
      (exact - coarse).abs.should be <= 0.1 * 3 / 2 + 1e-9
      exact.should be <= pssm.max_score + 1e-3
    end

    it "treats -Infinity scores as never reaching a threshold" do
      pssm = MPFM.new([[2.0, 2.0, 0.0, 0.0]]).to_pssm # G and T impossible
      d = pssm.background_distribution
      d.mass.should be_close(0.5, 1e-12)
      d.at_least(-1.0).should be_close(0.5, 1e-12)
      # A and C each score log2(0.5 / 0.25) = 1 and are 1/2 of background sites together
      pssm.threshold_fpr(0.25).should eq(Float64::INFINITY)
      pssm.threshold_fpr(0.5).should eq(1.0)
    end

    it "needs probabilities for false negative rates and valid rates" do
      raw = Bio::Motif::PSSM.new([[1.0, 0.0, 0.0, 0.0]], "ACGT", Bio::Motif::Background.uniform("ACGT"))
      expect_raises(ArgumentError, /probabilities/) { raw.threshold_fnr(0.1) }
      expect_raises(ArgumentError, /fpr/) { whole.threshold_fpr(1.5) }
      expect_raises(ArgumentError, /fnr/) { whole.threshold_fnr(-0.1) }
      expect_raises(ArgumentError, /rate_proportion/) { whole.threshold_balanced(0.0) }
      expect_raises(ArgumentError, /precision/) { whole.background_distribution(0.0) }
      raw.threshold_fpr(0.25).should eq(1.0) # the raw PSSM still has a background distribution
    end

    it "refuses a score range too large to tabulate" do
      wide = Bio::Motif::PSSM.new(Array.new(5) { [1.0e6, 0.0, 0.0, -1.0e6] }, "ACGT", Bio::Motif::Background.uniform("ACGT"))
      expect_raises(ArgumentError, /exceeds/) { wide.background_distribution(0.001) }
      wide.background_distribution(1000.0).range.should eq({-5.0e6, 5.0e6})
    end
  end
end
