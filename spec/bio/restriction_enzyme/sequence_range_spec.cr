require "../../spec_helper"

# BioRuby's analysis/test_calculated_cuts.rb, test_sequence_range.rb, and
# test_cut_ranges.rb cases, then boundary cases. These tests build cut
# ranges from bare positions on a digit ruler, with no sequence data; the
# positions are restated in the same layout because they are the cases that
# define the fragment model.

private alias V = Bio::RestrictionEnzyme::VerticalCutRange
private alias H = Bio::RestrictionEnzyme::HorizontalCutRange
private alias CutRange = Bio::RestrictionEnzyme::CutRange
private alias CutRanges = Bio::RestrictionEnzyme::CutRanges
private alias CalculatedCuts = Bio::RestrictionEnzyme::CalculatedCuts
private alias SequenceRange = Bio::RestrictionEnzyme::SequenceRange

private def ranges(*list : CutRange) : Array(CutRange)
  list.to_a.map(&.as(CutRange))
end

# The ten cut layouts of the upstream tests, by number, with the size of the
# ruler they cut.
private LAYOUTS = {
   1 => {6, ranges(V.new(0, nil, nil, 3), V.new(nil, 2, nil, nil))},
   2 => {6, ranges(V.new(0, 2, nil, nil), V.new(3, nil, 4, nil))},
   3 => {6, ranges(V.new(0, 2, nil, nil), V.new(3, nil, 4, nil), H.new(0), H.new(5))},
   4 => {6, ranges(V.new(0, 2, 1, 3))},
   5 => {6, ranges(V.new(0, nil, nil, nil), V.new(nil, 4, 3, nil), H.new(1, 2))},
   6 => {6, ranges(V.new(nil, nil, 0, nil), H.new(1, 2), V.new(nil, 4, 3, nil))},
   7 => {6, ranges(V.new(nil, 2, nil, nil), H.new(0, 2))},
   8 => {12, ranges(H.new(0, 1), V.new(nil, nil, nil, 5), H.new(7, 8), H.new(10), V.new(nil, 10, nil, nil))},
   9 => {6, ranges(V.new(nil, 3, nil, 3))},
  10 => {6, ranges(V.new(0, nil, nil, 3), V.new(nil, 2, nil, 2))},
}

private def calculated(number : Int32) : CalculatedCuts
  size, list = LAYOUTS[number]
  cuts = CalculatedCuts.new(size)
  if number == 3 # added in two steps upstream
    cuts.add_cuts_from_cut_ranges(list[0, 2])
    cuts.add_cuts_from_cut_ranges(list[2..])
  else
    cuts.add_cuts_from_cut_ranges(list)
  end
  cuts
end

private def displayed(number : Int32) : Array({String, String})
  size, list = LAYOUTS[number]
  range = SequenceRange.new(0, size - 1)
  range.add_cut_ranges(list)
  range.fragments.for_display.map { |fragment| {fragment.primary, fragment.complement} }
end

describe CalculatedCuts do
  describe "BioRuby's analysis/test_calculated_cuts.rb cases" do
    it "collects vertical and horizontal cuts (test_cuts)" do
      expected = {
         1 => {[0, 2], [3], [1, 2, 3]},
         2 => {[0, 2, 3], [4], [1, 2, 4]},
         3 => {[0, 2, 3], [4], [0, 1, 2, 4, 5]},
         4 => {[0, 2], [1, 3], [1, 2, 3]},
         5 => {[0, 4], [3], [1, 2, 4]},
         6 => {[4], [0, 3], [1, 2, 4]},
         7 => {[2], [] of Int32, [0, 1, 2]},
         8 => {[10], [5], [0, 1, 7, 8, 10]},
         9 => {[3], [3], [] of Int32},
        10 => {[0, 2], [2, 3], [1, 2, 3]},
      }
      expected.each do |number, (primary, complement, between)|
        cuts = calculated(number)
        {cuts.vc_primary, cuts.vc_complement, cuts.hc_between_strands}.should eq({primary, complement, between})
      end
      # A variant of layout 4 with its cuts split over two ranges.
      split = CalculatedCuts.new(6).add_cuts_from_cut_ranges(ranges(V.new(nil, nil, 1, 3), V.new(0, 2, nil, nil)))
      {split.vc_primary, split.vc_complement, split.hc_between_strands}.should eq({[0, 2], [1, 3], [1, 2, 3]})
    end

    it "keeps complete cuts (test_cuts_after_remove_incomplete_cuts)" do
      cuts = calculated(1).dup.remove_incomplete_cuts
      {cuts.vc_primary, cuts.vc_complement, cuts.hc_between_strands}.should eq({[0, 2], [3], [1, 2, 3]})
    end

    it "draws the strands before and after removing incomplete cuts (test_strands_for_display)" do
      expected = {
        1 => { {"0|1 2|3 4 5", " +---+-+   ", "0 1 2 3|4 5"}, nil },
        2 => { {"0|1 2|3|4 5", " +---+ +-+ ", "0 1 2 3 4|5"}, nil },
        3 => { {"0|1 2|3|4 5", "-+---+ +-+-", "0 1 2 3 4|5"}, nil },
        4 => { {"0|1 2|3 4 5", " +-+-+-+   ", "0 1|2 3|4 5"}, nil },
        5 => { {"0|1 2 3 4|5", " +---  +-+ ", "0 1 2 3|4 5"}, {"0 1 2 3 4|5", "       +-+ ", "0 1 2 3|4 5"} },
        6 => { {"0 1 2 3 4|5", " +---  +-+ ", "0|1 2 3|4 5"}, {"0 1 2 3 4|5", "       +-+ ", "0 1 2 3|4 5"} },
        7 => { {"0 1 2|3 4 5", "-----+     ", "0 1 2 3 4 5"}, nil },
        8 => { {"0 1 2 3 4 5 6 7 8 9 0|1", "---        +  ---   -+ ", "0 1 2 3 4 5|6 7 8 9 0 1"},
              {"0 1 2 3 4 5 6 7 8 9 0 1", "                       ", "0 1 2 3 4 5 6 7 8 9 0 1"} },
         9 => { {"0 1 2 3|4 5", "       +   ", "0 1 2 3|4 5"}, nil },
        10 => { {"0|1 2|3 4 5", " +---+-+   ", "0 1 2|3|4 5"}, nil },
      }
      expected.each do |number, (before, after)|
        cuts = calculated(number)
        cuts.strands_for_display.should eq(before)
        cuts.dup.remove_incomplete_cuts.strands_for_display.should eq(after || before)
      end
    end
  end

  it "copies its cut lists on dup" do
    cuts = calculated(5)
    trimmed = cuts.dup.remove_incomplete_cuts
    cuts.vc_primary.should eq([0, 4])
    trimmed.vc_primary.should eq([4])
  end

  it "draws given strands and cuts" do
    cuts = CalculatedCuts.new(4)
    cuts.strands_for_display("acgt", "tgca", [1], [1], [] of Int32).should eq({"a c|g t", "   +   ", "t g|c a"})
  end

  it "needs a size and horizontal cuts inside it" do
    expect_raises(ArgumentError, /size/) { CalculatedCuts.new.remove_incomplete_cuts }
    CalculatedCuts.new.add_cuts_from_cut_ranges(ranges(V.new(1, nil, nil, 2))).remove_incomplete_cuts(4).vc_primary
      .should eq([1])
    expect_raises(IndexError) { CalculatedCuts.new(3).add_cuts_from_cut_ranges(ranges(H.new(5))).remove_incomplete_cuts }
  end
end

describe SequenceRange do
  describe "BioRuby's analysis/test_sequence_range.rb cases" do
    it "returns its fragments (test_fragments)" do
      range = SequenceRange.new(0, 5)
      range.add_cut_range(0, nil, nil, 3)
      range.add_cut_range(nil, 2, nil, nil)
      range.fragments.should be_a(SequenceRange::Fragments)
      range.fragments.for_display.map { |fragment| {fragment.primary, fragment.complement} }.should eq(displayed(1))
    end

    it "splits a ruler into fragments (test_fragments_for_display_1 to _10)" do
      expected = {
         1 => [{"0   ", "0123"}, {"12", "  "}, {"345", " 45"}],
         2 => [{"0  3 ", "01234"}, {"12", "  "}, {"45", " 5"}],
         3 => [{"0", " "}, {"   3 ", "01234"}, {"12", "  "}, {"45", "  "}, {" ", "5"}],
         4 => [{"0 ", "01"}, {"12", "  "}, {"  ", "23"}, {"345", " 45"}],
         5 => [{"01234", "0123 "}, {" 5", "45"}],
         6 => [{"01234", "0123 "}, {" 5", "45"}],
         7 => [{"012", "   "}, {"   345", "012345"}],
         8 => [{"012345678901", "012345678901"}],
         9 => [{"0123", "0123"}, {"45", "45"}],
        10 => [{"0  ", "012"}, {"12", "  "}, {"345", " 45"}, {" ", "3"}],
      }
      expected.each { |number, fragments| displayed(number).should eq(fragments) }
    end
  end

  describe "single- and double-strand cuts" do
    it "leaves a nick on one strand as one fragment" do
      range = SequenceRange.new(0, 7)
      range.add_cut_range(3, nil, nil, nil)
      range.fragments.size.should eq(1)
      range.fragments.for_display("aaccggtt", "ttggccaa").map(&.primary).should eq(["aaccggtt"])
    end

    it "cuts both strands in the same column into blunt fragments" do
      range = SequenceRange.new(0, 7)
      range.add_cut_range(3, nil, nil, 3)
      fragments = range.fragments.for_display("aaccggtt", "ttggccaa")
      fragments.map { |f| {f.primary, f.complement} }.should eq([{"aacc", "ttgg"}, {"ggtt", "ccaa"}])
      fragments.map { |f| {f.p_left, f.p_right, f.c_left, f.c_right} }.should eq([{0, 3, 0, 3}, {4, 7, 4, 7}])
    end

    it "cuts the strands in different columns into overhanging fragments" do
      range = SequenceRange.new(0, 7)
      range.add_cut_range(1, nil, nil, 5)
      range.fragments.for_display("aaccggtt", "ttggccaa").map { |f| {f.primary, f.complement} }
        .should eq([{"aa    ", "ttggcc"}, {"ccggtt", "    aa"}])
    end

    it "excises a fragment between two double-strand cuts" do
      range = SequenceRange.new(0, 9)
      range.add_cut_range(2, nil, nil, 2)
      range.add_cut_range(6, nil, nil, 6)
      range.fragments.for_display("acgtacgtac", "tgcatgcatg").map(&.primary).should eq(%w[acg tacg tac])
    end
  end

  it "checks its bounds and cuts" do
    expect_raises(ArgumentError) { SequenceRange.new }
    expect_raises(ArgumentError) { SequenceRange.new(0) }
    expect_raises(ArgumentError) { SequenceRange.new(5, 2) }
    expect_raises(ArgumentError) { SequenceRange.new(0, 4, 3, 1) }
    range = SequenceRange.new(nil, 9, 2, nil)
    {range.left, range.right, range.size}.should eq({2, 9, 8})
    expect_raises(IndexError) { range.add_cut_range(1, nil, nil, nil) }
    range.add_horizontal_cut_range(4)
    range.cut_ranges.size.should eq(1)
  end
end

describe CutRanges do
  describe "BioRuby's analysis/test_cut_ranges.rb cases" do
    it "gives bounds and membership of mixed ranges (test_obj_z)" do
      list = CutRanges.new(ranges(V.new(nil, 2, nil, 5), H.new(1, 6)))
      {list.max, list.min, list.min_vertical, list.max_vertical}.should eq({6, 1, 2, 5})
      [6, 4, 2].each { |i| list.includes?(i).should be_true }
      [-1, 0, 7].each { |i| list.includes?(i).should be_false }
    end

    it "gives bounds of a vertical and a horizontal range (test_obj_7)" do
      list = CutRanges.new(LAYOUTS[7][1])
      {list.max, list.min, list.min_vertical, list.max_vertical}.should eq({2, 0, 2, 2})
      (0..2).each { |i| list.includes?(i).should be_true }
      list.includes?(3).should be_false
    end

    it "gives bounds of vertical ranges (test_obj_2)" do
      list = CutRanges.new(LAYOUTS[2][1])
      {list.max, list.min, list.min_vertical, list.max_vertical}.should eq({4, 0, 0, 4})
      [0, 1, 3, 4].each { |i| list.includes?(i).should be_true }
      [-1, 5].each { |i| list.includes?(i).should be_false }
    end

    it "gives bounds with horizontal ranges at both ends (test_obj_3)" do
      list = CutRanges.new(LAYOUTS[3][1])
      {list.max, list.min, list.min_vertical, list.max_vertical}.should eq({5, 0, 0, 4})
      list.includes?(5).should be_true
      list.includes?(6).should be_false
    end
  end

  it "is empty-safe" do
    list = CutRanges.new
    {list.min, list.max, list.min_vertical, list.max_vertical}.should eq({nil, nil, nil, nil})
    list.includes?(0).should be_false
    V.new.range.should be_nil
    V.new.includes?(0).should be_false
    expect_raises(ArgumentError) { H.new(3, 1) }
    H.new(2, 4).hcuts.should eq(2..4)
  end
end
