require "../../spec_helper"

# BioRuby's test_restriction_enzyme.rb and analysis/test_analysis.rb cases
# restated on original sequences and the invented enzymes of
# spec/fixtures/rebase/, then boundary cases: overlapping sites,
# reverse-complement sites, enzymes that cut once or twice on each strand,
# and fragment order. Expected values were checked against BioRuby 2.0.6
# (for reverse-complement sites, with the same reverse-strand search added).

private alias Analysis = Bio::RestrictionEnzyme::Analysis
private alias Fragments = Bio::RestrictionEnzyme::Fragments

private def demo_rebase : Bio::REBASE
  Bio::REBASE.read(fixture_path("rebase", "emboss_e.999"), fixture_path("rebase", "emboss_r.999"),
    fixture_path("rebase", "emboss_s.999"))
end

private def strands(result : Fragments | Analysis::Status) : {Array(String), Array(String)}
  fragments = result.as(Fragments)
  {fragments.primary, fragments.complement}
end

private def ranges(result : Fragments | Analysis::Status) : Array({String, String, Int32?, Int32?, Int32?, Int32?})
  result.as(Fragments).map { |f| {f.primary, f.complement, f.p_left, f.p_right, f.c_left, f.c_right} }
end

# tgca^tgca on both strands, a palindromic site.
private def middle_cutter : Bio::RestrictionEnzyme::DoubleStranded
  Bio::RestrictionEnzyme.new("tgcatgca", {3, 3})
end

# The same site, cut with a two-base 3' overhang.
private def staggered_cutter : Bio::RestrictionEnzyme::DoubleStranded
  Bio::RestrictionEnzyme.new("tgcatgca", {3, 5})
end

describe Bio::RestrictionEnzyme do
  describe "BioRuby's test_restriction_enzyme.rb cases" do
    rebase = demo_rebase

    it "looks enzymes up in a REBASE read from local files (test_rebase)" do
      Bio::RestrictionEnzyme.new(rebase, "DemAI").name.should eq("DemAI")
      expect_raises(KeyError, /blah/) { Bio::RestrictionEnzyme.new(rebase, "blah") }
    end

    it "tells enzyme names apart, ignoring case (test_enzyme_name)" do
      rebase.enzyme_name?("DemAI").should be_true
      rebase.enzyme_name?("atgc").should be_false
      rebase.enzyme_name?("demai").should be_true
      rebase.enzyme_name?("DemAAI").should be_false
    end
  end

  it "cuts through the module and Bio::Sequence::NA" do
    strands(Bio::RestrictionEnzyme.cut("ttgaattcaagcttgg", "g^aattc", "a^agctt"))
      .should eq({ %w[aattca agcttgg ttg], %w[aacttaa acc gttcga] })
    strands(Bio::RestrictionEnzyme.cut("ttgaattc", ["g^aattc"])).should eq(strands(Bio::RestrictionEnzyme.cut("ttgaattc", "g^aattc")))
  end
end

describe Analysis do
  describe "BioRuby's analysis/test_analysis.rb cases" do
    it "cuts overlapping sites in every order (test_cut)" do
      result = Analysis.cut("gtctctc", "tc^tc")
      result.should be_a(Fragments)
      strands(result).should eq({ %w[gtc tc], %w[ag cag] })
      result.as(Fragments).size.should eq(2)
      result.as(Fragments)[0].should be_a(Bio::RestrictionEnzyme::Fragment)
      strands(Analysis.cut("tctctc", "tc^tc"))[0].should eq(["tc"])
      strands(Analysis.cut("gtctctcc", "tc^tc"))[0].should eq(%w[gtc tc tcc])
      strands(Analysis.cut("tgcatgcatgca", middle_cutter))
        .should eq({ %w[atgc atgca tgc tgcatgc], %w[acg acgtacg tacg tacgt] })
      strands(Analysis.cut("tgcatgcatgca", staggered_cutter))
        .should eq({ %w[atgca atgcatgca tgc tgcatgc], %w[acgta acgtacgta cgt cgtacgt] })
      four_base = Bio::RestrictionEnzyme.new("tnna", {1, 1}, {3, 3})
      two_base = Bio::RestrictionEnzyme.new("gc", {1, 1})
      strands(Analysis.cut("tgca", four_base, two_base)).should eq({ %w[a c ca g t tg], %w[a ac c g gt t] })
    end

    it "mixes sites that always and sometimes cut (test_cut, mixed)" do
      strands(Analysis.cut("tgcatgcatgcaaa", middle_cutter, "aa^a"))
        .should eq({ %w[a atgc atgcaa tgc tgcatgc], %w[acg acgtacg tacg tacgt tt] })
    end

    it "cuts with REBASE enzymes by name" do
      rebase = demo_rebase
      strands(Analysis.cut("ccaggcctttcagtgaaaaaggcctaa", "DemCI", "DemDI", rebase: rebase))
        .should eq({ %w[aaagg ccagg cctaa cctttcagtgaa], %w[aagtcactttttcc gga ggatt ggtcc] })
    end

    it "cuts every site without permutations (test_cut_without_permutations)" do
      strands(Analysis.cut_without_permutations("gtctctc", "tc^tc"))[0].should eq(%w[gtc tc])
      strands(Analysis.cut_without_permutations("tgcatgcatgca", middle_cutter))
        .should eq({ %w[atgc atgca tgc], %w[acg tacg tacgt] })
      strands(Analysis.cut_without_permutations("tgcatgcatgca", staggered_cutter))
        .should eq({ %w[atgc atgca tgc], %w[acgta cgt cgta] })
      four_base = Bio::RestrictionEnzyme.new("tnna", {1, 1}, {3, 3})
      two_base = Bio::RestrictionEnzyme.new("gc", {1, 1})
      strands(Analysis.cut_without_permutations("tgca", [four_base, two_base])).should eq({ %w[a c g t], %w[a c g t] })
    end

    it "cuts a Bio::Sequence::NA (test_cut_from_bio_sequence_na)" do
      na = Bio::Sequence::NA.new("cagagagccaggt")
      strands(na.cut_with_enzyme("ag^ag")).should eq({ %w[ag agccaggt cag], %w[gtc tc tcggtcca] })
      # Cuts before and after ccwgg, so a site needs a base on each side.
      outside = Bio::RestrictionEnzyme.new("ccwgg", {-1, 5})
      strands(na.cut_with_enzymes("ag^ag", outside))[0].should eq(%w[ag ag cag ccaggt])
      strands(na.cut_with_enzyme(outside)).should eq({ %w[cagagag ccaggt], %w[a gtctctcggtcc] })
      Bio::Sequence::NA.new("cagagagccagg").cut_with_enzymes(outside).should eq(Analysis::Status::NoCutsFound)
    end

    it "gives each strand's positions with view_ranges (test_view_ranges)" do
      ranges(Analysis.cut("ccaggcctttcagtgaaaaaggcctaa", "DemCI", rebase: demo_rebase, view_ranges: true)).should eq([
        {"ccagg", "ggtcc", 0, 4, 0, 4},
        {"cctttcagtgaaaaagg", "ggaaagtcactttttcc", 5, 21, 5, 21},
        {"cctaa", "ggatt", 22, 26, 22, 26},
      ])
      ranges(Analysis.cut("tgacttaccagtcaggacatggtcaaa", "DemBI", rebase: demo_rebase, view_ranges: true)).should eq([
        {"tgacttac", "actgaa  ", 0, 7, 0, 5},
        {"  cagtcaggacatggtcaaa", "tggtcagtcctgtaccagttt", 8, 26, 6, 26},
      ])
    end

    it "returns a status for an empty sequence or no sites (test_cut, @obj_98 and @obj_99)" do
      Analysis.cut("", middle_cutter).should eq(Analysis::Status::SequenceEmpty)
      Analysis.cut_without_permutations("", middle_cutter).should be_empty
      Analysis.cut("aaaaaaaaaaaa", middle_cutter).should eq(Analysis::Status::NoCutsFound)
      Analysis.cut_without_permutations("aaaaaaaaaaaa", middle_cutter).should be_empty
    end
  end

  describe "boundary cases" do
    rebase = demo_rebase

    it "finds every overlapping site and keeps fragment order within each ordering" do
      ranges(Analysis.cut("tgcatgcatgca", middle_cutter, view_ranges: true)).should eq([
        {"tgcatgc", "acgtacg", 0, 6, 0, 6},
        {"atgca", "tacgt", 7, 11, 7, 11},
        {"tgc", "acg", 0, 2, 0, 2},
        {"atgc", "tacg", 3, 6, 3, 6},
        {"atgca", "tacgt", 7, 11, 7, 11},
      ])
    end

    it "cuts sites on the complementary strand in mirror image" do
      # DemAI (CACCTGC, cuts 11/15) on the primary strand ...
      ranges(Analysis.cut("aaaacacctgcaaaaaaaaaaaa", "DemAI", rebase: rebase, view_ranges: true)).should eq([
        {"aaaacacctgcaaaa    ", "ttttgtggacgtttttttt", 0, 14, 0, 18},
        {"aaaaaaaa", "    tttt", 15, 22, 19, 22},
      ])
      # ... and its reverse complement GCAGGTG, which BioRuby does not search:
      # the primary strand is cut 15 bases and the complement 11 bases
      # upstream of the site.
      ranges(Analysis.cut("aaaaaaaaaaaagcaggtgaaaa", "DemAI", rebase: rebase, view_ranges: true)).should eq([
        {"aaaa    ", "tttttttt", 0, 3, 0, 7},
        {"aaaaaaaagcaggtgaaaa", "    ttttcgtccactttt", 4, 22, 8, 22},
      ])
    end

    it "does not search a palindromic site twice" do
      ranges(Analysis.cut("ttaggccttt", "DemCI", rebase: rebase, view_ranges: true))
        .should eq([{"ttagg", "aatcc", 0, 4, 0, 4}, {"ccttt", "ggaaa", 5, 9, 5, 9}])
    end

    it "excises the stretch between two cuts on each strand" do
      seq = "g" * 20 + "acaaaagtatc" + "c" * 25
      ranges(Analysis.cut(seq, "DemEI", rebase: rebase, view_ranges: true)).should eq([
        {"gggggggggg", "ccccc     ", 0, 9, 0, 4},
        {"     ggggggggggacaaaagtatccccccccccccc", "ccccccccccccccctgttttcatagggggggg     ", 10, 42, 5, 37},
        {"     ccccccccccccc", "gggggggggggggggggg", 43, 55, 38, 55},
      ])
    end

    it "needs room for the padding that reaches the cuts" do
      Analysis.cut("acaaaagtatc", "DemEI", rebase: rebase).should eq(Analysis::Status::NoCutsFound)
    end

    it "returns the whole sequence for a site of an enzyme without cuts" do
      strands(Analysis.cut("aaggatgaa", "DemFI", rebase: rebase)).should eq({["aaggatgaa"], ["ttcctactt"]})
    end

    it "limits the competing sites with max_permutations" do
      seq = "tgcatgca" * 3
      Analysis.cut(seq, middle_cutter, max_permutations: 2).should eq(Analysis::Status::TooManyPermutations)
      strands(Analysis.cut(seq, middle_cutter))[0].should eq(%w[atgc atgca atgcatgc tgc tgcatgc])
      Analysis.cut("tgcatgcatgca", middle_cutter, max_permutations: 1).should be_a(Fragments)
    end

    it "includes every site in a chain of competing sites" do
      # Sites at 0, 4, and 8. The last site's cut destroys the middle
      # site, even though the middle site already competes with the first.
      Analysis.cut("tgcatgcatgcatgca", middle_cutter, max_permutations: 1)
        .should eq(Analysis::Status::TooManyPermutations)
    end

    it "detects competition in either direction regardless of enzyme order" do
      # The short site's cut (after base 1) destroys the long site, but
      # the long site's cut (after base 3) is outside the short site.
      long = Bio::RestrictionEnzyme.new("acgaa", {4, 4})
      short = Bio::RestrictionEnzyme.new("acg", {2, 2})
      expected = %w[ac attc ga gaattc]
      strands(Analysis.cut("acgaattc", long, short))[0].should eq(expected)
      strands(Analysis.cut("acgaattc", short, long))[0].should eq(expected)
    end

    it "builds every ordering as BioRuby does" do
      Analysis.permute(1).should eq([[0]])
      Analysis.permute(3).should eq([[2, 1, 0], [2, 0, 1], [1, 2, 0], [0, 2, 1], [1, 0, 2], [0, 1, 2]])
      Analysis.permute(4).size.should eq(24)
    end

    it "normalizes the sequence and explains a string that is neither name nor pattern" do
      strands(Analysis.cut("TTGAATTC\nAA", "g^aattc"))[0].should eq(%w[aattcaa ttg])
      expect_raises(ArgumentError, /pass rebase:/) { Analysis.cut("gaattc", "EcoRI") }
      expect_raises(ArgumentError, /not an enzyme name or pattern/) { Analysis.cut("gaattc", "DemXI", rebase: rebase) }
    end

    it "creates the action of an enzyme at a site" do
      action = middle_cutter.create_action_at(4)
      {action.left, action.right}.should eq({4, 11})
      action.cut_ranges.map { |r| {r.p_cut_left, r.p_cut_right, r.c_cut_left, r.c_cut_right} }
        .should eq([{6, nil, nil, 6}])
      staggered = staggered_cutter.create_action_at(0).cut_ranges[0]
      {staggered.min, staggered.max}.should eq({2, 4})
    end
  end
end
