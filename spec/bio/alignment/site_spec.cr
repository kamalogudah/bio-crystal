require "../../spec_helper"

private def site(residues : String, gap_symbols : String? = nil) : Bio::Alignment::Site
  Bio::Alignment::Site.new(residues, gap_symbols)
end

describe Bio::Alignment::Site do
  it "holds one residue per row and reads like a list of characters" do
    column = site("ac-T")
    column.size.should eq(4)
    column.to_a.should eq(['a', 'c', '-', 'T'])
    column[3].should eq('T')
    column.to_s.should eq("ac-T")
    column.inspect.should eq(%(#<Bio::Alignment::Site "ac-T">))
    column.should eq(site("ac-T"))
  end

  it "rejects residues outside printable ASCII and letters as gap symbols" do
    expect_raises(ArgumentError) { site("a c") }
    expect_raises(ArgumentError) { site("a\n") }
    expect_raises(ArgumentError) { site("aé") }
    expect_raises(ArgumentError) { site("ac", "-a") }
    expect_raises(ArgumentError) { site("ac", "- ") }
  end

  describe "gaps" do
    it "counts every symbol that is not a letter by default" do
      column = site("a")
      "-.?*~0_".each_char { |char| column.gap?(char).should be_true }
      "aZ".each_char { |char| column.gap?(char).should be_false }
      column.gap?('é').should be_false
    end

    it "counts only the given symbols when told" do
      column = site("a*-", "-")
      column.gap?('-').should be_true
      column.gap?('*').should be_false
      column.remove_gaps.to_s.should eq("a*")
    end

    it "finds and removes gaps" do
      site("a-c.").has_gap?.should be_true
      site("acgt").has_gap?.should be_false
      site("a-c.").remove_gaps.to_s.should eq("ac")
      site("acgt").remove_gaps.should eq(site("acgt"))
      site("--").remove_gaps.empty?.should be_true
    end
  end

  describe "#consensus_string" do
    it "needs every row by default and the given share otherwise" do
      site("gggg").consensus_string.should eq('g')
      site("gggc").consensus_string.should be_nil
      site("ggct").consensus_string(0.5).should eq('g')
      site("gcta").consensus_string(0.5).should be_nil
      site("gcta").consensus_string(0.25).should eq('g')
      site("gcta").consensus_string(0.0).should eq('g')
    end

    it "breaks ties by the earliest row and compares case-sensitively" do
      site("ttaa").consensus_string(0.5).should eq('t')
      site("aatt").consensus_string(0.5).should eq('a')
      # `g` reaches two first, but `c` occurs first.
      site("cggc").consensus_string(0.5).should eq('c')
      site("tcgagc").consensus_string(0.0).should eq('c')
      site("aAaA").consensus_string(0.5).should eq('a')
      site("aAaA").consensus_string.should be_nil
    end

    it "counts gaps like residues" do
      site("--a").consensus_string(0.5).should eq('-')
      site("---").consensus_string.should eq('-')
    end

    it "returns the residue of a uniform site whatever the threshold, and nil for no rows" do
      site("c").consensus_string(1.0).should eq('c')
      site("").consensus_string(0.0).should be_nil
    end

    it "rejects thresholds outside 0 to 1" do
      expect_raises(ArgumentError) { site("a").consensus_string(1.5) }
      expect_raises(ArgumentError) { site("a").consensus_string(-0.1) }
      expect_raises(ArgumentError) { site("a").consensus_string(Float64::NAN) }
    end
  end

  describe "#consensus_iupac" do
    it "gives the code covering every nucleotide, in lower case" do
      {
        "a" => 'a', "AAA" => 'a', "tu" => 't', "U" => 't', "ac" => 'm', "ga" => 'r', "ua" => 'w',
        "cg" => 's', "tc" => 'y', "gu" => 'k', "acg" => 'v', "act" => 'h', "agt" => 'd', "cgt" => 'b',
        "acgt" => 'n', "ms" => 'v', "ry" => 'n', "kr" => 'd', "wy" => 'h', "nA" => 'n', "Bc" => 'b',
      }.each do |residues, code|
        site(residues).consensus_iupac.should eq(code), "#{residues} gave #{site(residues).consensus_iupac.inspect}"
      end
    end

    it "has no answer for gaps, other symbols, or no rows" do
      site("a-").consensus_iupac.should be_nil
      site("ax").consensus_iupac.should be_nil
      site("e").consensus_iupac.should be_nil
      site("?").consensus_iupac.should be_nil
      site("").consensus_iupac.should be_nil
    end
  end

  describe "#match_line_amino" do
    it "marks identity, strong groups, weak groups, and the rest" do
      site("WWWW").match_line_amino.should eq('*')
      site("wW").match_line_amino.should eq('*')
      site("ILMV").match_line_amino.should eq(':')
      site("YFW").match_line_amino.should eq(':')
      site("TVA").match_line_amino.should eq('.')
      site("GNDS").match_line_amino.should eq('.')
      site("WPCG").match_line_amino.should eq(' ')
    end

    it "marks any gap as a mismatch" do
      site("MM-").match_line_amino.should eq(' ')
      site("---").match_line_amino.should eq(' ')
      site("").match_line_amino.should eq(' ')
    end

    it "takes other marks" do
      column = site("ILMV")
      column.match_line_amino(strong_match_char: '#').should eq('#')
      site("WW").match_line_amino(match_char: '|').should eq('|')
      site("TVA").match_line_amino(weak_match_char: '~').should eq('~')
      site("W-").match_line_amino(mismatch_char: '_').should eq('_')
    end
  end

  describe "#match_line_nuc" do
    it "marks identical columns only" do
      site("gGg").match_line_nuc.should eq('*')
      site("acgt").match_line_nuc.should eq(' ')
      site("ag").match_line_nuc.should eq(' ')
      site("aa-").match_line_nuc(mismatch_char: '.').should eq('.')
      site("aa").match_line_nuc(match_char: '|').should eq('|')
    end
  end
end
