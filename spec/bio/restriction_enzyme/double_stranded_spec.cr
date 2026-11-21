require "../../spec_helper"

# BioRuby's test_double_stranded.rb, double_stranded/test_aligned_strands.rb,
# test_cut_location_pair.rb, test_cut_location_pair_in_enzyme_notation.rb,
# test_cut_locations.rb, and test_cut_locations_in_enzyme_notation.rb cases
# restated on original patterns, then REBASE and boundary cases. Expected
# values were checked against BioRuby 2.0.6.

private alias DoubleStranded = Bio::RestrictionEnzyme::DoubleStranded
private alias Pair = Bio::RestrictionEnzyme::DoubleStranded::CutLocationPair
private alias EnzymePair = Bio::RestrictionEnzyme::DoubleStranded::CutLocationPairInEnzymeNotation
private alias Locations = Bio::RestrictionEnzyme::DoubleStranded::CutLocations
private alias EnzymeLocations = Bio::RestrictionEnzyme::DoubleStranded::CutLocationsInEnzymeNotation
private alias AlignedStrands = Bio::RestrictionEnzyme::DoubleStranded::AlignedStrands

private def demo_rebase : Bio::REBASE
  Bio::REBASE.read(fixture_path("rebase", "emboss_e.999"), fixture_path("rebase", "emboss_r.999"),
    fixture_path("rebase", "emboss_s.999"))
end

describe DoubleStranded do
  describe "BioRuby's test_double_stranded.rb cases" do
    three = DoubleStranded.new("cyrrgat", EnzymePair.new(3, 2), EnzymePair.new(-2, -1), EnzymePair.new(9, 11))
    one = DoubleStranded.new("cyrrgat", EnzymePair.new(3, 2))
    two = DoubleStranded.new("cyrrgat", EnzymePair.new(3, 2), EnzymePair.new(9, 11))
    two_arrays = DoubleStranded.new("cyrrgat", [3, 2], [9, 11])
    two_tuples = DoubleStranded.new("cyrrgat", {3, 2}, {9, 11})
    symbols = DoubleStranded.new("n^ncyr^rgatnn^n")
    padded_symbols = DoubleStranded.new("nnn^ncyr^rgatnn^nnn")
    rebase = demo_rebase
    from_entry = DoubleStranded.new(rebase["DemCI"])

    it "gives the padded primary strand (test_primary)" do
      three.primary.to_s.should eq("nncyrrgatnnn")
    end

    it "writes the primary strand with cut symbols (test_primary_with_cut_symbols)" do
      three.primary.with_cut_symbols.should eq("n^ncyr^rgatnn^n")
      one.primary.with_cut_symbols.should eq("cyr^rgat")
      [two, two_arrays, two_tuples].each(&.primary.with_cut_symbols.should(eq("cyr^rgatnn^n")))
      [symbols, padded_symbols].each(&.primary.with_cut_symbols.should(eq("n^ncyr^rgatnn^n")))
      from_entry.primary.with_cut_symbols.should eq("agg^cct")
    end

    it "writes the complementary strand with cut symbols (test_complement_with_cut_symbols)" do
      three.complement.with_cut_symbols.should eq("n^gr^yyctannnn^n")
      one.complement.with_cut_symbols.should eq("gr^yycta")
      [two, two_arrays, two_tuples].each(&.complement.with_cut_symbols.should(eq("gr^yyctannnn^n")))
      [symbols, padded_symbols].each(&.complement.with_cut_symbols.should(eq("n^nngryy^ctan^n")))
      from_entry.complement.with_cut_symbols.should eq("tcc^gga")
    end

    it "gives the padded complementary strand (test_complement)" do
      three.complement.to_s.should eq("ngryyctannnnn")
    end

    it "gives cuts as array indexes and in enzyme notation (test_cut_locations*)" do
      three.cut_locations.to_a.should eq([{4, 3}, {0, 1}, {10, 12}])
      three.cut_locations_in_enzyme_notation.to_a.should eq([{3, 2}, {-2, -1}, {9, 11}])
      symbols.cut_locations_in_enzyme_notation.to_a.should eq([{-2, 8}, {3, 4}, {9, -3}])
      symbols.cut_locations.to_a.should eq([{1, 10}, {5, 6}, {11, 0}])
    end

    it "rejects a pair of more than two cuts and unknown names (test_argument_error)" do
      expect_raises(ArgumentError, /one or two/) { DoubleStranded.new("cyrrgat", [3, 2, 9, 11]) }
      expect_raises(KeyError) { Bio::RestrictionEnzyme.new(rebase, "DemZZI") }
    end
  end

  describe "REBASE entries" do
    rebase = demo_rebase

    it "builds an enzyme from an entry, by name ignoring case" do
      enzyme = Bio::RestrictionEnzyme.new(rebase, "demci")
      enzyme.name.should eq("DemCI")
      enzyme.to_s.should eq("DemCI")
      enzyme.blunt?.should be_true
      Bio::RestrictionEnzyme.new(rebase["DemCI"]).cut_locations.should eq(enzyme.cut_locations)
    end

    it "reads cuts outside the pattern and negative cuts" do
      enzyme = Bio::RestrictionEnzyme.new(rebase, "DemAI")
      enzyme.primary.with_cut_symbols.should eq("cacctgcnnnn^n")
      enzyme.complement.with_cut_symbols.should eq("gtggacgnnnnnnnn^n")
      enzyme.sticky?.should be_true
      enzyme.palindromic?.should be_false
      reversed = Bio::RestrictionEnzyme.new(rebase, "DemDI")
      reversed.cut_locations_in_enzyme_notation.to_a.should eq([{7, -3}])
      reversed.aligned_strands.primary.should eq("nnncastgnnn")
    end

    it "pairs the first and second cuts of an enzyme that cuts twice on each strand" do
      enzyme = Bio::RestrictionEnzyme.new(rebase, "DemEI")
      enzyme.cut_locations_in_enzyme_notation.to_a.should eq([{-11, -16}, {23, 18}])
      enzyme.cut_locations.to_a.should eq([{5, 0}, {38, 33}])
    end

    it "builds an enzyme without cuts" do
      enzyme = Bio::RestrictionEnzyme.new(rebase, "DemFI")
      enzyme.cut_locations.should be_empty
      enzyme.primary.pattern.should eq("ggatg")
      enzyme.blunt?.should be_true
    end

    it "keeps interrupted palindromes palindromic" do
      enzyme = Bio::RestrictionEnzyme.new(rebase, "DemBI")
      enzyme.palindromic?.should be_true
      enzyme.primary.with_cut_symbols.should eq("gacnnnn^nngtc")
      enzyme.complement.with_cut_symbols.should eq("ctgnn^nnnncag")
    end

    it "rejects an entry with different numbers of cuts on each strand" do
      odd = Bio::REBASE.new("OddI\tGGCC\t4\t2\t0\t2\t2\t5\t0\n")
      expect_raises(ArgumentError, /different number/) { Bio::RestrictionEnzyme.new(odd["OddI"]) }
    end
  end

  describe "boundary cases" do
    it "assumes a symmetric cut for a pattern with cut symbols" do
      enzyme = DoubleStranded.new("G^AATTC")
      enzyme.complement.with_cut_symbols.should eq("cttaa^g")
      enzyme.cut_locations.to_a.should eq([{0, 4}])
      enzyme.aligned_strands_with_cuts.should eq(AlignedStrands::Result.new("g^a a t t c", "c t t a a^g"))
      enzyme.sticky?.should be_true
      enzyme.name.should be_nil
      enzyme.to_s.should eq("g^aattc")
      enzyme.inspect.should eq("#<Bio::RestrictionEnzyme::DoubleStranded g^aattc / cttaa^g>")
    end

    it "takes cut pairs as ranges and Bio::Sequence::NA patterns" do
      enzyme = DoubleStranded.new(Bio::Sequence::NA.new("gcagc"), 13..17)
      enzyme.primary.with_cut_symbols.should eq("gcagcnnnnnnnn^n")
      enzyme.complement.with_cut_symbols.should eq("cgtcgnnnnnnnnnnnn^n")
      Bio::RestrictionEnzyme.new("gcagc", {13, 17}, name: "BbvLike").name.should eq("BbvLike")
    end

    it "rejects a pair without a cut on one strand, cut symbols with pairs, and repeated cuts" do
      expect_raises(ArgumentError, /both strands/) { DoubleStranded.new("gaattc", {1, nil}) }
      expect_raises(ArgumentError, /cut symbols and cut pairs/) { DoubleStranded.new("g^aattc", {1, 5}) }
      expect_raises(ArgumentError, /duplicate/) { DoubleStranded.new("gaattc", {1, 5}, {1, 4}) }
      expect_raises(ArgumentError, /nucleotide code/) { DoubleStranded.new("EcoRI") }
    end
  end
end

describe AlignedStrands do
  describe "BioRuby's double_stranded/test_aligned_strands.rb cases" do
    forward = Bio::Sequence::NA.new("cattgac")
    reverse = forward.forward_complement
    enzyme = DoubleStranded.new("nnnn^ncattgacnn^nn^n")

    it "builds the enzyme it aligns (test_ds)" do
      enzyme.primary.to_s.should eq("nncattgacnnnnn")
      enzyme.complement.to_s.should eq("nnnnngtaactgnn")
      enzyme.primary.with_cut_symbols.should eq("n^ncattgacnn^nn^n")
      enzyme.complement.with_cut_symbols.should eq("n^nn^nngtaactgn^n")
      enzyme.primary.cut_locations.should eq([0, 10, 12])
      enzyme.complement.cut_locations.should eq([0, 2, 12])
    end

    it "pads strands to the same length (test_align)" do
      AlignedStrands.align(forward.seq, reverse.seq).should eq(AlignedStrands::Result.new("cattgac", "gtaactg"))
      AlignedStrands.align(forward.seq, "gggggggnnn").should eq(AlignedStrands::Result.new("cattgacnnn", "gggggggnnn"))
      AlignedStrands.align(forward.seq, "nnnccccccc").should eq(AlignedStrands::Result.new("nnncattgac", "nnnccccccc"))
      AlignedStrands.align("gggggggnnn", "nnnccccccc").should eq(AlignedStrands::Result.new("nnngggggggnnn", "nnncccccccnnn"))
      AlignedStrands.align(enzyme.primary, enzyme.complement)
        .should eq(AlignedStrands::Result.new("nnnnncattgacnnnnn", "nnnnngtaactgnnnnn"))
    end

    it "aligns with cut symbols (test_align_with_cuts)" do
      AlignedStrands.align_with_cuts(forward.seq, reverse.seq, [2, 3], [4, 5])
        .should eq(AlignedStrands::Result.new("c a t^t^g a c", "g t a a c^t^g"))
      AlignedStrands.align_with_cuts("gggggggnnn", "nnnccccccc", [2, 3], [4, 5])
        .should eq(AlignedStrands::Result.new("n n n g g g^g^g g g n n n", "n n n c c^c^c c c c n n n"))
      AlignedStrands.align_with_cuts(enzyme.primary, enzyme.complement, enzyme.primary.cut_locations,
        enzyme.complement.cut_locations)
        .should eq(AlignedStrands::Result.new("n n n n^n c a t t g a c n n^n n^n", "n^n n^n n g t a a c t g n^n n n n"))
    end

    it "rejects strands of different lengths (test_argument_error)" do
      expect_raises(ArgumentError, /differ in length/) { AlignedStrands.align("cat", "catg") }
      expect_raises(ArgumentError) { AlignedStrands.align(Bio::RestrictionEnzyme::SingleStrand.new("cat"), "nncatg") }
      expect_raises(ArgumentError) { AlignedStrands.align_with_cuts("catg", "cat", [] of Int32, [] of Int32) }
    end
  end
end

describe Pair do
  describe "BioRuby's double_stranded/test_cut_location_pair.rb cases" do
    pairs = [Pair.new([2, 6]), Pair.new(2, 6), Pair.new(2..6), Pair.new(0..6), Pair.new(2), Pair.new(nil, 2),
             Pair.new(2, nil)]

    it "holds both cuts (test_contents, test_primary, test_complement)" do
      pairs.map(&.to_a).should eq([[2, 6], [2, 6], [2, 6], [0, 6], [2, nil], [nil, 2], [2, nil]])
      pairs.map(&.primary).should eq([2, 2, 2, 0, 2, nil, 2])
      pairs.map(&.complement).should eq([6, 6, 6, 6, nil, 2, nil])
    end

    it "rejects three cuts, negative indexes, and no cut (test_argument_error)" do
      expect_raises(ArgumentError) { Pair.new([2, 6, 7]) }
      expect_raises(ArgumentError) { Pair.new(2, -1) }
      expect_raises(ArgumentError) { Pair.new(-2, 1) }
      expect_raises(ArgumentError) { Pair.new(nil, nil) }
    end
  end
end

describe EnzymePair do
  describe "BioRuby's double_stranded/test_cut_location_pair_in_enzyme_notation.rb cases" do
    pairs = [EnzymePair.new([2, 6]), EnzymePair.new(2, 6), EnzymePair.new(2..6), EnzymePair.new(-2..6),
             EnzymePair.new(2), EnzymePair.new(nil, 2), EnzymePair.new(2, nil), EnzymePair.new({2, 6})]

    it "holds both cuts (test_contents, test_primary, test_complement)" do
      pairs.map(&.to_a).should eq([[2, 6], [2, 6], [2, 6], [-2, 6], [2, nil], [nil, 2], [2, nil], [2, 6]])
      pairs.map(&.primary).should eq([2, 2, 2, -2, 2, nil, 2, 2])
      pairs.map(&.complement).should eq([6, 6, 6, 6, nil, 2, nil, 6])
    end

    it "rejects three cuts and cuts at 0 (test_argument_error)" do
      expect_raises(ArgumentError) { EnzymePair.new([2, 6, 7]) }
      expect_raises(ArgumentError) { EnzymePair.new(0, 1) }
      expect_raises(ArgumentError) { EnzymePair.new(0, 0) }
      expect_raises(ArgumentError) { EnzymePair.new({1, 2, 3}) }
      expect_raises(ArgumentError) { EnzymePair.new(nil, nil) }
    end
  end
end

describe Locations do
  it "lists each strand's cuts (BioRuby's test_cut_locations.rb cases)" do
    locations = Locations.new(Pair.new([2, 6]), Pair.new(2, 6), Pair.new(2..6), Pair.new(2), Pair.new(nil, 2),
      Pair.new(2, nil))
    locations[0].to_a.should eq([2, 6])
    locations[-1].to_a.should eq([2, nil])
    locations.primary.should eq([2, 2, 2, 2, nil, 2])
    locations.complement.should eq([6, 6, 6, nil, 2, nil])
  end
end

describe EnzymeLocations do
  describe "BioRuby's double_stranded/test_cut_locations_in_enzyme_notation.rb cases" do
    locations = EnzymeLocations.new(EnzymePair.new([2, 6]), EnzymePair.new(2, 6), EnzymePair.new(-4..6),
      EnzymePair.new(2), EnzymePair.new(nil, 4), EnzymePair.new(-6, -5))
    negative = EnzymeLocations.new(EnzymePair.new(-3, -3), EnzymePair.new(2, 2))
    positive = EnzymeLocations.new(EnzymePair.new(2, 3))

    it "lists each strand's cuts (test_contents, test_primary, test_complement)" do
      locations[0].to_a.should eq([2, 6])
      locations[-3].to_a.should eq([2, nil])
      locations.primary.should eq([2, 2, -4, 2, nil, -6])
      locations.complement.should eq([6, 6, 6, nil, 4, -5])
    end

    it "converts each strand to array indexes (test_*_to_array_index)" do
      locations.primary_to_array_index.should eq([7, 7, 2, 7, nil, 0])
      locations.complement_to_array_index.should eq([11, 11, 11, nil, 9, 1])
      negative.primary_to_array_index.should eq([0, 4])
      positive.primary_to_array_index.should eq([1])
      positive.complement_to_array_index.should eq([2])
    end

    it "converts pairs to CutLocations (test_to_array_index, test_to_array_index_class)" do
      locations.to_array_index.should be_a(Locations)
      locations.to_array_index.to_a.should eq([{7, 11}, {7, 11}, {2, 11}, {7, nil}, {nil, 9}, {0, 1}])
      negative.to_array_index.to_a.should eq([{0, 0}, {4, 4}])
      positive.to_array_index.to_a.should eq([{1, 2}])
      EnzymeLocations.new([] of EnzymePair).to_array_index.should be_empty
    end
  end
end
