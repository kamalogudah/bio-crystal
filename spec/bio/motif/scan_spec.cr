require "../../spec_helper"

private def exact(site : String) : Bio::Motif::PSSM
  # four copies of one site: probability 1 for its letters, so each matching position scores
  # log2(1 / 0.25) = 2 and everything else -Infinity
  Bio::Motif::PFM.from_sites([site] * 4).to_pssm
end

# AC: position 1 A 6 C 2, position 2 C 8, pseudocounts of 4 (1 per letter):
#   position 1: A 7/12 -> log2(7/3), C 3/12 -> 0, G and T 1/12 -> log2(1/3)
#   position 2: C 9/12 -> log2(3), A, G, T 1/12 -> log2(1/3)
private def soft : Bio::Motif::PSSM
  Bio::Motif::PFM.new([[6.0, 2.0, 0.0, 0.0], [0.0, 8.0, 0.0, 0.0]]).to_pssm(4.0)
end

describe "Bio::Motif::PSSM scanning" do
  describe "coordinates" do
    it "reports forward hits as zero-based half-open spans" do
      hits = exact("GATTACA").scan("CCGATTACAAATGTAATCGG", 14.0, strands: Bio::Motif::Strands::Forward)
      hits.size.should eq(1)
      hit = hits.first
      hit.span.should eq(Bio::Span.new(2, 9, strand: Bio::Strand::Forward))
      hit.start.should eq(2)
      hit.stop.should eq(9)
      hit.one_based.should eq({3, 9})
      hit.strand.should eq(Bio::Strand::Forward)
      hit.score.should eq(14.0)
      hit.site.should eq("GATTACA")
    end

    it "reports reverse-strand hits on the sequence's own coordinates" do
      # CC GATTACA AA TGTAATC GG: TGTAATC (positions 11..17) is the reverse complement of GATTACA
      sequence = "CCGATTACAAATGTAATCGG"
      hits = exact("GATTACA").scan(sequence, 14.0)
      hits.map { |hit| {hit.span.start, hit.span.stop, hit.strand.symbol, hit.site} }.should eq([
        {2, 9, '+', "GATTACA"},
        {11, 18, '-', "GATTACA"},
      ])
      reverse = hits.last
      reverse.span.to_one_based.should eq({12, 18})
      sequence[reverse.span.to_range].should eq("TGTAATC")
      Bio::Sequence::NA.new(sequence[reverse.span.to_range]).reverse_complement.to_s.upcase.should eq(reverse.site)
    end

    it "finds on the reverse strand exactly what the forward strand finds in the reverse complement" do
      pssm = soft
      sequence = "ACACCAGTACGACCAACAGT"
      reverse_complement = Bio::Sequence::NA.new(sequence).reverse_complement.to_s
      size = sequence.size
      from_reverse = pssm.scan(sequence, -100.0, strands: Bio::Motif::Strands::Reverse)
      from_forward = pssm.scan(reverse_complement, -100.0, strands: Bio::Motif::Strands::Forward)
      from_reverse.size.should eq(size - 1)
      from_reverse.each do |hit|
        # a window at [start, stop) of the sequence is [size - stop, size - start) of its reverse complement
        twin = from_forward.find! { |other| other.start == size - hit.stop }
        twin.score.should be_close(hit.score, 1e-12)
        twin.site.should eq(hit.site)
      end
    end

    it "scores the reverse strand with the reverse-complemented matrix" do
      pssm = soft
      rc = pssm.reverse_complement
      pssm.scores_along("GTACC", Bio::Strand::Reverse).should eq(rc.scores_along("GTACC", Bio::Strand::Forward))
      # window "GT" on the reverse strand reads AC
      pssm.scores_along("GT", Bio::Strand::Reverse).first.should be_close(Math.log2(7.0), 1e-12)
    end

    it "reports both strands of a palindrome at one span, forward first" do
      hits = exact("GAATTC").scan("AGAATTCA", 12.0)
      hits.map { |hit| {hit.start, hit.stop, hit.strand} }.should eq([
        {1, 7, Bio::Strand::Forward}, {1, 7, Bio::Strand::Reverse},
      ])
      hits.map(&.site).should eq(["GAATTC", "GAATTC"])
    end

    it "orders hits by position, forward before reverse" do
      pssm = soft
      hits = pssm.scan("ACAC", -100.0)
      hits.map { |hit| {hit.start, hit.strand.symbol} }.should eq([{0, '+'}, {0, '-'}, {1, '+'}, {1, '-'}, {2, '+'}, {2, '-'}])
    end

    it "yields hits without building an array" do
      count = 0
      soft.each_hit("ACACAC", 1.0, strands: Bio::Motif::Strands::Forward) { |hit| count += 1 if hit.score >= 1.0 }
      count.should eq(3)
    end
  end

  describe "thresholds" do
    it "reports only windows scoring at least the threshold" do
      pssm = soft
      pssm.score("AC").should be_close(Math.log2(7.0), 1e-12)
      hits = pssm.scan("ACGCCAC", Math.log2(7.0), strands: Bio::Motif::Strands::Forward)
      hits.map(&.start).should eq([0, 5]) # AC at 0 and 5; the window CC scores log2(3) only
      pssm.scan("ACGCCAC", Math.log2(7.0) + 1e-9, strands: Bio::Motif::Strands::Forward).should be_empty
      pssm.scan("ACGCCAC", Float64::INFINITY).should be_empty
    end

    it "accepts the thresholds the distribution gives, and an infinite threshold finds nothing" do
      pssm = exact("ACGTAC")
      pssm.scan("TTACGTACTT", pssm.threshold_fpr(1e-3), strands: Bio::Motif::Strands::Forward).map(&.start).should eq([2])
      pssm.threshold_fpr(1e-9).should eq(Float64::INFINITY)
      pssm.scan("TTACGTACTT", pssm.threshold_fpr(1e-9)).should be_empty
    end

    it "uses a relative score threshold" do
      pssm = soft
      pssm.scan("ACGT", pssm.score_for_relative(1.0), strands: Bio::Motif::Strands::Forward).map(&.start).should eq([0])
    end
  end

  describe "ambiguity" do
    # soft: A scores log2(7/3), C 0, G and T log2(1/3) at position 1; C log2 3 elsewhere log2(1/3) at position 2
    third = Math.log2(1 / 3.0)
    a = Math.log2(7 / 3.0)

    it "skips windows with an ambiguity code or another letter by default" do
      soft.scan("NC", -100.0, strands: Bio::Motif::Strands::Forward).should be_empty
      soft.scan("A-", -100.0, strands: Bio::Motif::Strands::Forward).should be_empty
      soft.scan("ANC", -100.0, strands: Bio::Motif::Strands::Forward).map(&.start).should be_empty
      # the windows AC (0), CN, NA, and AC (3): the two holding N are skipped
      soft.scan("ACNAC", -100.0, strands: Bio::Motif::Strands::Forward).map(&.start).should eq([0, 3])
    end

    it "scores a code as its best, worst, or mean compatible letter" do
      pssm = soft
      score = ->(site : String, policy : Bio::Motif::Ambiguity) { pssm.score(site, policy) }
      score.call("NC", Bio::Motif::Ambiguity::Max).should be_close(a + Math.log2(3), 1e-12)
      score.call("NC", Bio::Motif::Ambiguity::Min).should be_close(third + Math.log2(3), 1e-12)
      score.call("NC", Bio::Motif::Ambiguity::Mean).should be_close(0.25 * (a + 0 + 2 * third) + Math.log2(3), 1e-12)
      # R is A or G
      score.call("RC", Bio::Motif::Ambiguity::Max).should be_close(a + Math.log2(3), 1e-12)
      score.call("RC", Bio::Motif::Ambiguity::Min).should be_close(third + Math.log2(3), 1e-12)
      score.call("RC", Bio::Motif::Ambiguity::Mean).should be_close((a + third) / 2 + Math.log2(3), 1e-12)
      # Y is C or T, B is C, G, or T
      score.call("YC", Bio::Motif::Ambiguity::Max).should be_close(0 + Math.log2(3), 1e-12)
      score.call("BC", Bio::Motif::Ambiguity::Min).should be_close(third + Math.log2(3), 1e-12)
      # an ordinary letter is never changed by the policy
      score.call("AC", Bio::Motif::Ambiguity::Min).should be_close(a + Math.log2(3), 1e-12)
    end

    it "scans with the policy" do
      hits = soft.scan("NC", 0.0, strands: Bio::Motif::Strands::Forward, ambiguity: Bio::Motif::Ambiguity::Max)
      hits.map(&.start).should eq([0])
      soft.scan("NC", 0.0, strands: Bio::Motif::Strands::Forward, ambiguity: Bio::Motif::Ambiguity::Min).should be_empty
    end

    it "reads the ambiguity code's complement on the reverse strand" do
      # the reverse strand of the window GN reads N then C (the complement of G)
      pssm = soft
      pssm.scan("GN", 0.0, strands: Bio::Motif::Strands::Reverse).should be_empty
      hits = pssm.scan("GN", 0.0, strands: Bio::Motif::Strands::Reverse, ambiguity: Bio::Motif::Ambiguity::Max)
      hits.map(&.site).should eq(["NC"])
      hits.first.score.should be_close(a + Math.log2(3), 1e-12)
      # RY: reverse complement is RY, scored under Max: A or G then C or T
      pssm.scan("RG", -100.0, strands: Bio::Motif::Strands::Reverse, ambiguity: Bio::Motif::Ambiguity::Max).first.site.should eq("CY")
    end

    it "treats U as T and ignores case" do
      exact("AACT").scan("aacu", 8.0, strands: Bio::Motif::Strands::Forward).map(&.site).should eq(["AACT"])
      # AACT is not its own reverse complement (AGTT), so only the forward strand matches
      exact("AACT").scan("AACU", 8.0).map { |hit| {hit.start, hit.strand.symbol, hit.site} }.should eq([{0, '+', "AACT"}])
    end

    it "scores protein ambiguity codes" do
      protein = Bio::Motif::PFM.from_sites(["MK", "MK"], "ACDEFGHIKLMNPQRSTVWY").to_pssm
      protein.scan("XMK", 0.0).map(&.start).should eq([1])
      protein.score("XK", Bio::Motif::Ambiguity::Max).should eq(protein.score("MK"))
      # B is D or N: neither is the motif's letter, whose scores are -Infinity
      protein.score("BK", Bio::Motif::Ambiguity::Max).should eq(-Float64::INFINITY)
    end
  end

  describe "edge cases" do
    it "finds nothing in a sequence shorter than the motif, or in an empty one" do
      soft.scan("A", -100.0).should be_empty
      soft.scan("", -100.0).should be_empty
      soft.scores_along("A").should be_empty
    end

    it "scans a sequence exactly as long as the motif" do
      soft.scan("AC", 0.0, strands: Bio::Motif::Strands::Forward).map(&.span.to_range).should eq([0_i64...2_i64])
    end

    it "scans the last window" do
      soft.scan("GGAC", Math.log2(7.0), strands: Bio::Motif::Strands::Forward).map(&.start).should eq([2])
    end

    it "does not scan the reverse strand of a protein motif" do
      protein = Bio::Motif::PFM.from_sites(["MK"], "ACDEFGHIKLMNPQRSTVWY").to_pssm
      protein.scan("MKMK", 0.0).size.should eq(2) # defaults to the forward strand
      expect_raises(ArgumentError, /reverse strand/) { protein.scan("MK", 0.0, strands: Bio::Motif::Strands::Both) }
      expect_raises(ArgumentError, /reverse strand/) { protein.scores_along("MK", Bio::Strand::Reverse) }
    end

    it "rejects what it cannot scan" do
      expect_raises(ArgumentError, /ASCII/) { soft.scan("ACé", 0.0) }
      expect_raises(ArgumentError, /Forward or Reverse/) { soft.scores_along("AC", Bio::Strand::Unstranded) }
    end

    it "gives the scores of every window, NaN where one cannot be scored" do
      scores = soft.scores_along("ACNC")
      scores.size.should eq(3)
      scores[0].should be_close(Math.log2(7.0), 1e-12)
      scores[1].nan?.should be_true
      scores[2].nan?.should be_true
    end

    it "scans a long sequence" do
      sequence = ("ACGT" * 50_000) + "GATTACA" + ("TGCA" * 50_000)
      hits = exact("GATTACA").scan(sequence, 14.0, strands: Bio::Motif::Strands::Forward)
      hits.map(&.start).should eq([200_000])
    end
  end
end
