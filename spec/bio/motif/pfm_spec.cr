require "../../spec_helper"

alias PFM = Bio::Motif::PFM

# 10 sites: A 7 C 1 G 1 T 1 / C 10 / G 9 T 1 / A 5 T 5 (spec/fixtures/motif/demo.jaspar).
private def demo : PFM
  PFM.new([[7.0, 1.0, 1.0, 1.0], [0.0, 10.0, 0.0, 0.0], [0.0, 0.0, 9.0, 1.0], [5.0, 0.0, 0.0, 5.0]], name: "Demo", id: "DEMO0001.1")
end

describe Bio::Motif::PFM do
  describe "construction" do
    it "counts sites, ignoring case and reading U as T" do
      pfm = PFM.from_sites(["acg", "ACG", "AGU", "CCT"])
      pfm.counts.should eq([[3.0, 1.0, 0.0, 0.0], [0.0, 3.0, 1.0, 0.0], [0.0, 0.0, 2.0, 2.0]])
      pfm.count('A', 0).should eq(3.0)
      pfm.row('T').should eq([0.0, 0.0, 2.0])
      pfm.width.should eq(3)
    end

    it "counts the columns of an alignment" do
      pfm = PFM.from_alignment(Bio::Alignment.new({"a" => "ACG", "b" => "ACT"}))
      pfm.counts.should eq([[2.0, 0.0, 0.0, 0.0], [0.0, 2.0, 0.0, 0.0], [0.0, 0.0, 1.0, 1.0]])
    end

    it "builds a protein matrix over its own alphabet" do
      pfm = PFM.from_sites(["MK", "ML"], "ACDEFGHIKLMNPQRSTVWY")
      pfm.nucleotide?.should be_false
      pfm.consensus.should eq("MK")
      pfm.count('L', 1).should eq(1.0)
    end

    it "builds from one row per letter" do
      PFM.from_letter_rows([[3.0, 0.0], [0.0, 4.0], [1.0, 0.0], [0.0, 0.0]]).counts.should eq([[3.0, 0.0, 1.0, 0.0], [0.0, 4.0, 0.0, 0.0]])
    end

    it "rejects what is not a matrix" do
      expect_raises(ArgumentError, /sites/i) { PFM.from_sites([] of String) }
      expect_raises(ArgumentError, /expected 3/) { PFM.from_sites(["ACG", "AC"]) }
      expect_raises(ArgumentError, /'N' in site 2/) { PFM.from_sites(["ACG", "ANG"]) }
      expect_raises(ArgumentError, /at least one position/) { PFM.new([] of Array(Float64)) }
      expect_raises(ArgumentError, /4 letters|for the 4/) { PFM.new([[1.0, 2.0]]) }
      expect_raises(ArgumentError, /not negative/) { PFM.new([[1.0, -1.0, 0.0, 0.0]]) }
      expect_raises(ArgumentError, /not negative/) { PFM.new([[1.0, Float64::NAN, 0.0, 0.0]]) }
      expect_raises(ArgumentError, /repeats/) { PFM.new([[1.0, 1.0]], "AA") }
      expect_raises(ArgumentError, /Rows have different lengths/) { PFM.from_letter_rows([[1.0], [1.0, 2.0], [1.0], [1.0]]) }
      expect_raises(KeyError) { demo.count('N', 0) }
    end

    it "does not share its arrays with the caller" do
      rows = [[1.0, 0.0, 0.0, 0.0]]
      pfm = PFM.new(rows)
      rows[0][0] = 9.0
      pfm.counts[0][0].should eq(1.0)
    end

    it "compares by alphabet and counts" do
      demo.should eq(demo.with(name: "Other", id: nil))
      demo.should_not eq(PFM.from_sites(["ACGA"]))
      demo.hash.should eq(demo.with(name: "x").hash)
    end
  end

  describe "consensus" do
    it "takes the most frequent letter, the first of a tie" do
      demo.consensus.should eq("ACGA")
      demo.anticonsensus.should eq("CAAC") # least frequent; a tie goes to the first letter
    end

    it "gives IUPAC codes for letters above the frequency" do
      demo.degenerate_consensus.should eq("ACGW")       # A 70%; C; G 90% (T at 10% is below 20%); A/T 50% each
      demo.degenerate_consensus(0.05).should eq("NCKW") # all four above 5%, C only, G/T at 90/10, A/T
      PFM.new([[3.0, 3.0, 2.0, 2.0]]).degenerate_consensus.should eq("N")
      PFM.new([[6.0, 4.0, 0.0, 0.0]]).degenerate_consensus.should eq("M")
      PFM.new([[0.0, 0.0, 6.0, 4.0]]).degenerate_consensus.should eq("K")
      PFM.new([[4.0, 0.0, 6.0, 0.0]]).degenerate_consensus.should eq("R")
      PFM.new([[0.0, 4.0, 0.0, 6.0]]).degenerate_consensus.should eq("Y")
      PFM.new([[0.0, 5.0, 5.0, 0.0]]).degenerate_consensus.should eq("S")
      PFM.new([[4.0, 3.0, 3.0, 0.0]]).degenerate_consensus.should eq("V")
      PFM.new([[4.0, 3.0, 0.0, 3.0]]).degenerate_consensus.should eq("H")
      PFM.new([[4.0, 0.0, 3.0, 3.0]]).degenerate_consensus.should eq("D")
      PFM.new([[0.0, 4.0, 3.0, 3.0]]).degenerate_consensus.should eq("B")
    end

    it "rejects what it cannot do" do
      expect_raises(ArgumentError, /ACGT/) { PFM.new([[1.0, 1.0]], "AB").degenerate_consensus }
      expect_raises(ArgumentError, /min_frequency/) { demo.degenerate_consensus(0.0) }
      expect_raises(ArgumentError, /no counts/) { PFM.new([[0.0, 0.0, 0.0, 0.0]]).degenerate_consensus }
    end
  end

  describe "#reverse_complement" do
    it "reverses positions and swaps A/T and C/G" do
      rc = demo.reverse_complement
      rc.counts.should eq([[5.0, 0.0, 0.0, 5.0], [1.0, 9.0, 0.0, 0.0], [0.0, 0.0, 10.0, 0.0], [1.0, 1.0, 1.0, 7.0]])
      rc.consensus.should eq("ACGT") # the A/T tie of the first column goes to A
      rc.reverse_complement.should eq(demo)
      rc.id.should eq("DEMO0001.1")
    end

    it "is only for ACGT motifs" do
      expect_raises(ArgumentError, /ACGT/) { PFM.new([[1.0, 1.0]], "AB").reverse_complement }
    end
  end

  describe "information content" do
    it "is the relative entropy to the background, in bits" do
      ic = demo.information_content
      ic[1].should be_close(2.0, 1e-12) # a column of one letter: log2(1 / 0.25)
      # A 0.7 C 0.1 G 0.1 T 0.1: 0.7 log2(2.8) + 3 * 0.1 log2(0.4)
      ic[0].should be_close(0.7 * Math.log2(2.8) + 0.3 * Math.log2(0.4), 1e-12)
      # A 0.5 T 0.5: 2 * 0.5 * log2(2)
      ic[3].should be_close(1.0, 1e-12)
      demo.total_information.should be_close(ic.sum, 1e-12)
    end

    it "uses the background given" do
      bg = Bio::Motif::Background.new({'A' => 0.4, 'C' => 0.1, 'G' => 0.1, 'T' => 0.4})
      demo.information_content(bg)[1].should be_close(Math.log2(1 / 0.1), 1e-12)
    end

    it "takes pseudocounts" do
      # (10 + 0.25) / 11 for C, 0.25 / 11 for the others
      expected = (10.25 / 11) * Math.log2(10.25 / 11 / 0.25) + 3 * (0.25 / 11) * Math.log2(0.25 / 11 / 0.25)
      demo.information_content(pseudocounts: 1.0)[1].should be_close(expected, 1e-12)
    end
  end

  describe "#to_pwm" do
    it "adds the pseudocount total to each position in proportion to the background" do
      # column 1: A 7 C 1 G 1 T 1, N = 10; background A .4 C .1 G .1 T .4, pseudocounts 2
      bg = Bio::Motif::Background.new({'A' => 0.4, 'C' => 0.1, 'G' => 0.1, 'T' => 0.4})
      pwm = demo.to_pwm(2.0, bg)
      pwm['A', 0].should be_close((7 + 0.8) / 12, 1e-12)
      pwm['C', 0].should be_close((1 + 0.2) / 12, 1e-12)
      pwm['T', 0].should be_close((1 + 0.8) / 12, 1e-12)
      pwm.probabilities.each { |column| column.sum.should be_close(1.0, 1e-12) }
    end

    it "takes a pseudocount per letter" do
      pwm = demo.to_pwm({'A' => 1.0, 'C' => 0.5})
      pwm['A', 1].should be_close(1 / 11.5, 1e-12)
      pwm['C', 1].should be_close(10.5 / 11.5, 1e-12)
      pwm['G', 1].should eq(0.0)
    end

    it "rejects a bad pseudocount, a bad background, or an empty position" do
      expect_raises(ArgumentError, /not negative/) { demo.to_pwm(-1.0) }
      expect_raises(ArgumentError, /differ/) { demo.to_pwm(0.0, Bio::Motif::Background.uniform("AC")) }
      expect_raises(ArgumentError, /no counts/) { PFM.new([[0.0, 0.0, 0.0, 0.0]]).to_pwm }
      PFM.new([[0.0, 0.0, 0.0, 0.0]]).to_pwm(1.0)['A', 0].should eq(0.25)
    end
  end
end

describe Bio::Motif::Background do
  it "normalizes and looks letters up without regard to case" do
    bg = Bio::Motif::Background.new({'A' => 3.0, 'c' => 1.0})
    bg['A'].should eq(0.75)
    bg['C'].should eq(0.25)
    bg['c'].should eq(0.25)
    bg['G']?.should be_nil
    bg.alphabet.should eq("AC")
  end

  it "builds uniform, GC, and sequence-derived backgrounds" do
    Bio::Motif::Background.uniform("ACGT")['T'].should eq(0.25)
    gc = Bio::Motif::Background.gc(0.6)
    {gc['A'], gc['C'], gc['G'], gc['T']}.should eq({0.2, 0.3, 0.3, 0.2})
    bg = Bio::Motif::Background.from_sequence("AAAACCGU--N", pseudocount: 0.0 + 1)
    # A 4+1, C 2+1, G 1+1, T (from U) 1+1 over 12
    {bg['A'], bg['C'], bg['G'], bg['T']}.should eq({5 / 12.0, 3 / 12.0, 2 / 12.0, 2 / 12.0})
    bg.should eq(Bio::Motif::Background.new({'A' => 5.0, 'C' => 3.0, 'G' => 2.0, 'T' => 2.0}))
  end

  it "rejects frequencies that cannot be log-odds denominators" do
    expect_raises(ArgumentError) { Bio::Motif::Background.new({} of Char => Float64) }
    expect_raises(ArgumentError, /positive/) { Bio::Motif::Background.new({'A' => 0.0, 'C' => 1.0}) }
    expect_raises(ArgumentError, /positive/) { Bio::Motif::Background.new({'A' => Float64::NAN}) }
    expect_raises(ArgumentError, /repeated/) { Bio::Motif::Background.new({'A' => 1.0, 'a' => 1.0}) }
    expect_raises(ArgumentError, /GC content/) { Bio::Motif::Background.gc(1.0) }
    expect_raises(ArgumentError, /positive/) { Bio::Motif::Background.from_sequence("AAAA", pseudocount: 0.0) }
    expect_raises(KeyError) { Bio::Motif::Background.uniform("AC")['G'] }
  end
end
