require "../../spec_helper"

# BioRuby's test_single_strand.rb, test_single_strand_complement.rb,
# single_strand/test_cut_locations_in_enzyme_notation.rb, and
# test_string_formatting.rb cases restated on original patterns, then
# boundary cases. Expected values were checked against BioRuby 2.0.6.

private alias SingleStrand = Bio::RestrictionEnzyme::SingleStrand
private alias SingleStrandComplement = Bio::RestrictionEnzyme::SingleStrandComplement
private alias StrandCuts = Bio::RestrictionEnzyme::SingleStrand::CutLocationsInEnzymeNotation
private alias StringFormatting = Bio::RestrictionEnzyme::StringFormatting

{% for klass in %w[SingleStrand SingleStrandComplement] %}
  describe {{klass.id}} do
    by_list = {{klass.id}}.new(Bio::Sequence::NA.new("tcga"), StrandCuts.new(-2, 1, 3))
    by_args = {{klass.id}}.new("tcga", -2, 1, 3)
    padded_after = {{klass.id}}.new("cyrrgat", [-2, 1, 7])
    padded_input = {{klass.id}}.new("nnnnncyrrgatnnn", [-2, 1, 7])
    by_symbols = {{klass.id}}.new("cy^rr^gat")
    leading_symbol = {{klass.id}}.new("^cy^rr^gat")
    padded_symbols = {{klass.id}}.new("n^ncyr^rgatnn^n")
    listed = [by_list, by_args, padded_after, padded_input]

    it "tells whether the pattern is palindromic (test_pattern_palindromic?)" do
      {{klass.id}}.new("gcatgc", 1).palindromic?.should be_true
      {{klass.id}}.new("gcatggc", 1).palindromic?.should be_false
      # tcga is its own reverse complement; cyrrgat is not.
      listed.map(&.palindromic?).should eq([true, true, false, false])
    end

    it "strips padding (test_stripped)" do
      listed.map(&.stripped).should eq(%w[tcga tcga cyrrgat cyrrgat])
    end

    it "pads the pattern to reach every cut (test_pattern)" do
      listed.map(&.pattern).should eq(%w[nntcga nntcga nncyrrgatn nncyrrgatn])
      listed.map(&.to_s).should eq(%w[nntcga nntcga nncyrrgatn nncyrrgatn])
    end

    it "writes cut symbols (test_with_cut_symbols)" do
      listed.map(&.with_cut_symbols).should eq(%w[n^nt^cg^a n^nt^cg^a n^nc^yrrgat^n n^nc^yrrgat^n])
    end

    it "writes spaces between uncut bases (test_with_spaces)" do
      listed.map(&.with_spaces).should eq(["n^n t^c g^a", "n^n t^c g^a", "n^n c^y r r g a t^n", "n^n c^y r r g a t^n"])
    end

    it "gives cuts in enzyme notation (test_cut_locations_in_enzyme_notation)" do
      (listed + [by_symbols, leading_symbol, padded_symbols]).map(&.cut_locations_in_enzyme_notation.to_a)
        .should eq([[-2, 1, 3], [-2, 1, 3], [-2, 1, 7], [-2, 1, 7], [2, 4], [-1, 2, 4], [-2, 3, 9]])
    end

    it "gives cuts as array indexes (test_cut_locations)" do
      (listed + [by_symbols, leading_symbol, padded_symbols]).map(&.cut_locations)
        .should eq([[0, 2, 4], [0, 2, 4], [0, 2, 8], [0, 2, 8], [1, 3], [0, 2, 4], [0, 4, 10]])
    end

    it "gives its orientation (test_orientation)" do
      expected = {{klass == "SingleStrand" ? "{5, 3}".id : "{3, 5}".id}}
      listed.each(&.orientation.should(eq(expected)))
    end

    it "can have no cuts (test_creation_with_no_cuts)" do
      strand = {{klass.id}}.new("cyrrgat")
      strand.cut_locations.should be_empty
      strand.cut_locations_in_enzyme_notation.to_a.should be_empty
      strand.pattern.should eq("cyrrgat")
      strand.with_cut_symbols.should eq("cyrrgat")
    end

    it "rejects a cut at 0 or a repeated cut (test_argument_error)" do
      expect_raises(ArgumentError, /0/) { {{klass.id}}.new("a", [0, 1, 2]) }
      expect_raises(ArgumentError, /0/) { {{klass.id}}.new("a", 0, 1, 2) }
      expect_raises(ArgumentError, /duplicate/) { {{klass.id}}.new("a", [1, 1, 2]) }
      expect_raises(ArgumentError, /duplicate/) { {{klass.id}}.new("a", 1, 2, 2) }
    end
  end
{% end %}

describe StrandCuts do
  describe "BioRuby's single_strand/test_cut_locations_in_enzyme_notation.rb cases" do
    it "gives the first and last cut (test_min, test_max)" do
      StrandCuts.new([-2, 1, 3]).min.should eq(-2)
      StrandCuts.new(-2, 1, 3).max.should eq(3)
      StrandCuts.new(8, 2, 4).min.should eq(2)
      StrandCuts.new(8, 2, 4).max.should eq(8)
      StrandCuts.new([] of Int32).min.should be_nil
    end

    it "converts to array indexes (test_to_array_index)" do
      StrandCuts.new([-2, 1, 3]).to_array_index.should eq([0, 2, 4])
      StrandCuts.new(8, 2, 4).to_array_index.should eq([1, 3, 7])
      StrandCuts.new(-6, -9, -1, 2, 4).to_array_index.should eq([0, 3, 8, 10, 12])
    end

    it "reads cut symbols (test_initialize_with_pattern)" do
      StrandCuts.new("n^nc^yrrga^t").to_a.should eq([-2, 1, 6])
      StrandCuts.new("nn^n^ncy^rrga^tn").to_a.should eq([-3, -2, 2, 6])
      StrandCuts.new("nn^n^ncy^rrga^tn").to_array_index.should eq([0, 1, 4, 8])
      StrandCuts.new("^c^yrrga^t").to_a.should eq([-1, 1, 6])
      StrandCuts.new("^c^yrrga^t").to_array_index.should eq([0, 1, 6])
    end

    it "rejects a cut at 0 or a repeated cut (test_argument_error)" do
      expect_raises(ArgumentError) { StrandCuts.new([0, 1, 2]) }
      expect_raises(ArgumentError) { StrandCuts.new(1, 2, 0) }
      expect_raises(ArgumentError) { StrandCuts.new([1, 1, 2]) }
      expect_raises(ArgumentError) { StrandCuts.new(1, 2, 2) }
    end
  end

  it "sorts its cuts and is indexable" do
    cuts = StrandCuts.new(4, -1, 2)
    cuts.to_a.should eq([-1, 2, 4])
    cuts[1].should eq(2)
    cuts.size.should eq(3)
  end

  it "rejects a pattern of padding only" do
    expect_raises(ArgumentError, /no bases/) { StrandCuts.new("n^nn") }
  end
end

describe StringFormatting do
  describe "BioRuby's test_string_formatting.rb cases" do
    it "strips padding (test_strip_padding)" do
      StringFormatting.strip_padding("tcga").should eq("tcga")
      StringFormatting.strip_padding("cyrrgat").should eq("cyrrgat")
      StringFormatting.strip_padding("cYrrGAT").should eq("cYrrGAT")
      StringFormatting.strip_padding("nnnnncyrrgatnn").should eq("cyrrgat")
    end

    it "gives the padding on each side (test_left_padding, test_right_padding)" do
      StringFormatting.left_padding("tcga").should eq("")
      StringFormatting.left_padding("nnnnncyrrgatnn").should eq("nnnnn")
      StringFormatting.right_padding("cyrrgat").should eq("")
      StringFormatting.right_padding("nnnnncyrrgatnn").should eq("nn")
    end

    it "spaces uncut bases (test_add_spacing)" do
      StringFormatting.add_spacing("n^nt^cg^a").should eq("n^n t^c g^a")
      StringFormatting.add_spacing("n^nc^yrrgat^n").should eq("n^n c^y r r g a t^n")
      StringFormatting.add_spacing("a|bc", '|').should eq("a|b c")
    end
  end

  it "keeps one character of a pattern that is all padding, where BioRuby fails" do
    StringFormatting.strip_padding("nnn").should eq("n")
    StringFormatting.strip_padding("").should eq("")
    StringFormatting.strip_cuts_and_padding("n^ngat^n").should eq("gat")
  end
end

describe "Bio::RestrictionEnzyme::SingleStrand boundary cases" do
  it "accepts upper case and ambiguity codes, and matches them" do
    strand = SingleStrand.new("CCWGG", 1)
    strand.pattern.should eq("ccwgg")
    (strand.to_re =~ "xxCCAGGxx").should eq(2)
    (strand.to_re =~ "ccggg").should be_nil
  end

  it "rejects invalid characters, adjacent cut symbols, and cut symbols with cuts" do
    expect_raises(ArgumentError, /nucleotide code/) { SingleStrand.new("gaxtc") }
    expect_raises(ArgumentError, /two cut symbols/) { SingleStrand.new("ga^^tc") }
    expect_raises(ArgumentError, /cut symbols and cut locations/) { SingleStrand.new("ga^tc", 1) }
    expect_raises(ArgumentError, /no bases/) { SingleStrand.new("") }
  end

  it "compares by class, pattern, and cuts" do
    (SingleStrand.new("g^aattc") == SingleStrand.new("gaattc", 1)).should be_true
    (SingleStrand.new("g^aattc") == SingleStrandComplement.new("gaattc", 1)).should be_false
    SingleStrand.new("g^aattc").inspect.should eq("#<Bio::RestrictionEnzyme::SingleStrand g^aattc>")
  end
end
