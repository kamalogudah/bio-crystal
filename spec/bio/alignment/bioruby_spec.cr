require "../../spec_helper"
require "../../../src/bio/alignment/clustal"

# BioRuby's `test/unit/bio/test_alignment.rb` cases, restated with original
# sequences of the same shape (see LICENSES/coverage.md). No upstream test
# source or data is copied. Cases about mutation, Ruby classes, or private
# helpers are listed in the coverage table instead.

private alias Alignment = Bio::Alignment

private def site(residues : String) : Alignment::Site
  Alignment::Site.new(residues)
end

private def na_alignment(*sequences : String) : Alignment
  Alignment.new(sequences.map { |seq| Bio::Sequence::NA.new(seq) }.to_a)
end

describe "BioRuby test_alignment.rb" do
  describe "TestAlignmentPropertyMethods" do
    it "test_is_gap_default_*, test_gap_char_default, test_missing_char_default" do
      aln = Alignment.new(["ac"])
      aln.gap?('-').should be_true
      aln.gap?('.').should be_true
      aln.gap?('t').should be_false
      aln.gap_char.should eq('-')
      aln.missing_char.should eq('?')
      aln.gap?(aln.gap_char).should be_true
    end

    it "test_gap_regexp=, test_gap_char=, test_missing_char=, test_is_gap_nodefault_*" do
      aln = Alignment.new(["ac"], gap_symbols: "+", gap_char: '+', missing_char: '!')
      aln.gap?('+').should be_true
      aln.gap?('-').should be_false
      aln.gap_char.should eq('+')
      aln.missing_char.should eq('!')
    end

    it "test_get_all_property_*, test_set_all_property (settings carry over to derived alignments)" do
      aln = Alignment.new(["a+c"], gap_symbols: "+", gap_char: '+', missing_char: '!', alphabet: :nucleotide)
      derived = aln.slice(0, 2).remove_all_gaps.normalize
      {derived.gap_symbols, derived.gap_char, derived.missing_char, derived.alphabet}.should eq(
        {"+", '+', '!', Alignment::Alphabet::Nucleotide})
    end
  end

  describe "TestAlignmentSite" do
    it "test_has_gap_true, test_has_gap_false" do
      site("g-tca").has_gap?.should be_true
      site("gtca").has_gap?.should be_false
    end

    it "test_remove_gaps!, test_remove_gaps_bang_not_removed" do
      site("t-g-").remove_gaps.should eq(site("tg"))
      site("tg").remove_gaps.should eq(site("tg"))
    end

    it "test_consensus_string_default, _default_nil, _50percent, _50percent_nil" do
      site("cccc").consensus_string.should eq('c')
      site("cccg").consensus_string.should be_nil
      site("ccgt").consensus_string(0.5).should eq('c')
      site("cgta").consensus_string(0.5).should be_nil
    end

    it "test_consensus_iupac" do
      {
        'a' => "a", 'c' => "c", 'g' => "g", 't' => "tu", 'm' => "ca", 'r' => "ga", 'w' => "ta",
        's' => "gc", 'y' => "tc", 'k' => "tg", 'v' => "gca", 'h' => "tca", 'd' => "tga",
        'b' => "tgc", 'n' => "tgca",
      }.each do |code, residues|
        site(residues).consensus_iupac.should eq(code)
      end
      site("az").consensus_iupac.should be_nil
    end

    it "test_match_line_amino_missing, _100percent, _strong, _weak" do
      site("WCGH").match_line_amino.should eq(' ')
      site("KKKK").match_line_amino.should eq('*')
      site("KQEN").match_line_amino.should eq(':')
      site("DNGS").match_line_amino.should eq('.')
    end

    it "test_match_line_nuc_missing, _100percent" do
      site("TGCA").match_line_nuc.should eq(' ')
      site("CCCC").match_line_nuc.should eq('*')
    end
  end

  describe "TestAlignmentEnumerableExtension" do
    it "test_each_seq" do
      Alignment.new(["gca", "gta", "gga"]).map(&.seq).should eq(["gca", "gta", "gga"])
    end

    it "test_alignment_length" do
      Alignment.new(["g", "gc", "gcta", "gct", ""]).length.should eq(4)
    end

    it "test_alignment_site, test_private_alignment_site" do
      Alignment.new(["g", "gc", "gcta", "gct", ""]).site(1).should eq(site("-ccc-"))
    end

    it "test_each_site" do
      sites = [] of String
      Alignment.new(["g", "gc", "gcta", "gct", ""]).each_site { |column| sites << column.to_s }
      sites.should eq(["gggg-", "-ccc-", "--tt-", "--a--"])
    end

    it "test_each_site_step" do
      sites = [] of String
      Alignment.new(["g", "gcatgt", "gcaacc", "gcttaa", ""]).each_site_step(1, 4, 2) { |column| sites << column.to_s }
      sites.should eq(["-ccc-", "-tat-"])
    end

    it "test_alignment_collect" do
      aln = Alignment.new(["g", "gt", "gtca", "gtc", ""])
      aln.map_sequences(&.seq.tr("t", "u")).sequences.should eq(["g", "gu", "guca", "guc", ""])
    end

    it "test_alignment_window, test_alignment_slice" do
      Alignment.new(["g", "gc", "gctag", "gct", ""]).slice(1, 3).sequences.should eq(["", "c", "cta", "ct", ""])
    end

    it "test_each_window" do
      windows = [] of Array(String)
      rest = Alignment.new(["gcatgcat", "catgcatg", ""]).each_window(3, 2) { |window| windows << window.sequences }
      windows.should eq([["gca", "cat", ""], ["atg", "tgc", ""], ["gca", "cat", ""]])
      rest.sequences.should eq(["t", "g", ""])
    end

    it "test_collect_each_site" do
      Alignment.new(["g", "gc", "gcta", "gct", ""]).collect_each_site(&.to_s).should eq(
        ["gggg-", "-ccc-", "--tt-", "--a--"])
    end

    it "test_consensus_each_site_default, _gap_mode_1, _gap_mode_minus1" do
      aln = Alignment.new(["gg", "gc", "gt", "ga", "g-"])
      seen = [] of String
      aln.consensus_each_site { |column| seen << column.to_s; 'x' }.should eq("xx")
      seen.should eq(["ggggg", "gcta-"])
      seen.clear
      aln.consensus_each_site(gap_mode: :propagate) { |column| seen << column.to_s; 'x' }.should eq("x-")
      seen.should eq(["ggggg"])
      seen.clear
      aln.consensus_each_site(gap_mode: :ignore) { |column| seen << column.to_s; 'x' }.should eq("xx")
      seen.should eq(["ggggg", "gcta"])
    end

    it "test_consensus_string_default, test_consensus_string_half" do
      aln = Alignment.new(["gcg", "ggt", "gga", "ggc"])
      aln.consensus_string.should eq("g??")
      aln.consensus_string(0.5).should eq("gg?")
    end

    it "test_consensus_iupac" do
      aln = Alignment.new([
        "tgcagagctttctcgj",
        "tgcatcagacggcatj",
        "tgcagagcttaagtcj",
        "tgcatcagactctcaj",
      ])
      aln.consensus_iupac.should eq("tgcakmrswydvbhn?")
    end

    it "test_match_line_amino" do
      aln = Alignment.new([
        "W-STA-NEQK-NHQK-NDEQ-W-CSA-SGN",
        "W-TAS-EQKN-HQKN-DEQN-W-SAC-GND",
        "W-AST-QKNE-QKNH-EQND-W-ACS-NDS",
      ])
      aln.match_line_amino.should eq("* ::: :::: :::: :::: * ... ...")
    end

    it "test_match_line_nuc" do
      Alignment.new(["ccc", "cc-", "ccg", "ca-"]).match_line_nuc.should eq("*  ")
    end

    it "test_match_line" do
      aln = Alignment.new([Bio::Sequence::AA.new("WNSV"), Bio::Sequence::AA.new("WHTI"),
                           Bio::Sequence::AA.new("WQNL"), Bio::Sequence::AA.new("WKKC")])
      aln.match_line.should eq("*:. ")
      aln.match_line(type: :protein).should eq("*:. ")
      aln.match_line(type: :nucleotide).should eq("*   ")
    end

    it "test_convert_match, test_convert_unmatch" do
      aln = Alignment.new(["cccc", "cggg", "cgcg", "cgag"])
      aln.convert_match.sequences.should eq(["cccc", ".ggg", ".g.g", ".gag"])
      aln.convert_match.convert_unmatch.should eq(aln)
    end

    it "test_alignment_normalize!" do
      Alignment.new(["g", "gca", "gcat", ""]).normalize.sequences.should eq(["g---", "gca-", "gcat", "----"])
    end

    it "test_alignment_rstrip!, test_alignment_lstrip!, test_alignment_strip!" do
      aln = Alignment.new(["--ccc--", "--g-g--", "---t---", "--g"])
      aln.rstrip.sequences.should eq(["--ccc", "--g-g", "---t-", "--g"])
      aln.lstrip.sequences.should eq(["ccc--", "g-g--", "-t---", "g"])
      aln.strip.sequences.should eq(["ccc", "g-g", "-t-", "g"])
    end

    it "test_alignment_rstrip_nil, test_alignment_lstrip_nil, test_alignment_strip_nil" do
      aln = Alignment.new(["cc", "-c", "c-"])
      aln.rstrip.should eq(aln)
      aln.lstrip.should eq(aln)
      aln.strip.should eq(aln)
    end

    it "test_remove_all_gaps!" do
      Alignment.new(["--ccc--", "--g-g--", "---t---", "--g"]).remove_all_gaps.sequences.should eq(
        ["ccc", "gg", "t", "g"])
    end

    it "test_alignment_subseq" do
      aln = na_alignment("g", "gc", "gctag", "gct", "")
      aln.subseq(2, 4).sequences.should eq(["", "c", "cta", "ct", ""])
    end

    it "test_alignment_concat" do
      aln = Alignment.new(["ccc", "g", "tt", "a"])
      aln = aln.concat(Alignment.new(["aaa", "tt", "cc", "gg", "cc"]))
      aln.sequences.should eq(["cccaaa", "gtt", "ttcc", "agg"])
      aln.concat(["g", "a"]).sequences.should eq(["cccaaag", "gtta", "ttcc", "agg"])
    end
  end

  describe "TestAlignmentOutput" do
    it "test_clustal_have_same_name_true, test_have_same_name_false" do
      Alignment::Names.duplicates(["GTP GTA", "GTP GTC", "CCC"]).should eq([0, 1])
      Alignment::Names.duplicates(["ATP GTA", "GTP GTC", "CCC"]).should be_nil
    end

    it "test_avoid_same_name, test_avoid_same_name_numbering" do
      Alignment::Names.avoid_same_name(["GTP GTA", "GTP GTC", "CCC"]).should eq(["GTP_GTA", "GTP_GTC", "CCC"])
      Alignment::Names.avoid_same_name(["GTP", "GTP", "CCC"]).should eq(["0_GTP", "1_GTP", "2_CCC"])
    end
  end

  describe "TestAlignment" do
    it "test_equals" do
      na_alignment("gcta", "agct").should eq(na_alignment("gcta", "agct"))
    end

    it "test_store_cannot_override_key" do
      aln = Alignment.new([{"Dog DNA", "dog"}, {"Dog DNA", "cdog"}])
      aln["Dog DNA"].seq.should eq("dog")
      aln.names.should eq(["Dog DNA", "1"])
    end

    it "test_store_with_nil_key_uses_next_number_for_key, test_store_with_default_keys_and_user_defined_keys" do
      Alignment.new([{nil, "gag"}, {nil, "tag"}, {nil, "cag"}] of {String?, String}).names.should eq(["0", "1", "2"])
      pairs = [{"gag key", "gag"}, {nil, "gat"}, {"tag key", "tag"}, {nil, "tat"}] of {String?, String}
      Alignment.new(pairs).names.should eq(["gag key", "1", "tag key", "3"])
    end

    it "test_seqclass_when_sequence_used, test_seqclass_when_sequence_used_no_seqclass_set" do
      aln = na_alignment("gag")
      aln.sequences.should eq(["gag"])
      aln.alphabet.should eq(Alignment::Alphabet::Nucleotide)
    end

    it "test_seqclass_String_seq_not_present_no_seqclass_set, test_seqclass_when_seqclass_set" do
      Alignment.new([] of String).alphabet.should be_nil
      Alignment.new(["not a sequence".delete(' ')], alphabet: :protein).alphabet.should eq(Alignment::Alphabet::Protein)
    end

    it "test_default_gap_regexp_matches_default_gap_char, test_set_and_get_gap_char, test_default_missing_char" do
      Alignment.new(["ac"]).gap?(Alignment::GAP_CHAR).should be_true
      Alignment.new(["ac"], gap_char: '.').gap_char.should eq('.')
      Alignment.new(["ac"]).missing_char.should eq(Alignment::MISSING_CHAR)
    end

    it "test_seq_length_when_one_sequence, test_seq_length_is_max_seq_length" do
      na_alignment("gca").length.should eq(3)
      na_alignment("gca", "gcatt", "gcat").length.should eq(5)
    end

    it "test_each_site_equal_length, test_each_site_unequal_length" do
      na_alignment("cgt", "tac").sites.map(&.to_s).should eq(["ct", "ga", "tc"])
      na_alignment("cg", "tac").sites.map(&.to_s).should eq(["ct", "ga", "-c"])
    end

    it "test_add_seq_no_key, test_add_seq_using_seq_with_seq_method" do
      aln = Alignment.new(["gcta"])
      aln.names.should eq(["0"])
      aln.alphabet.should be_nil
      Alignment.new({"key" => Bio::Sequence.new("gcta")}).names.should eq(["key"])
    end

    it "test_add_seq_using_seq_with_naseq_method, test_add_seq_using_seq_with_aaseq_method" do
      Alignment.new({"key" => Bio::Sequence::NA.new("gcta")}).alphabet.should eq(Alignment::Alphabet::Nucleotide)
      Alignment.new({"key" => Bio::Sequence::AA.new("WCNK")}).alphabet.should eq(Alignment::Alphabet::Protein)
    end

    it "test_add_seq_using_seq_with_definition_method, test_add_seq_using_seq_with_entry_id_method" do
      Alignment.new([Bio::Sequence.new("tgca", definition: "the name")]).names.should eq(["the name"])
      Alignment.new([Bio::Sequence.new("tgca", entry_id: "314159")]).names.should eq(["314159"])
    end

    it "test_consensus_string_no_gaps, test_consensus_threshold_two_sequences" do
      aln = na_alignment("cgatcggaag", "aaatcggtcc")
      aln.consensus_string.should eq("??atcgg???")
      aln.consensus(0.5).should eq("cgatcggaag")
      aln.consensus(0.500000001).should eq("??atcgg???")
    end

    it "test_consensus_threshold_four_sequences" do
      aln = na_alignment("cgac", "aacg", "ctag", "acac")
      aln.consensus(0.25).should eq("cgac")
      aln.consensus(0.26).should eq("c?ac")
    end

    it "test_consensus_opt_gap_mode" do
      aln = na_alignment("ca-ac-g", "aatcca-", "aatcca-")
      aln.consensus(0.5, gap_mode: :ignore).should eq("aatccag")
      aln.consensus(0.5, gap_mode: :count).should eq("aatcca-")
      aln.consensus(0.5, gap_mode: :propagate).should eq("aa-cc--")
    end

    it "test_consensus_opt_missing_char" do
      na_alignment("cgatcggaag", "aaatcggtcc").consensus(1.0, missing_char: '*').should eq("**atcgg***")
    end

    it "test_consensus_iupac_no_gaps, test_consensus_iupac_of_ambiguous_bases" do
      na_alignment("cgatcggaag", "aaatcggtcc").consensus_iupac.should eq("mratcggwms")
      na_alignment("tkymwrsbdhvnb", "ugcatgctgcgcd").consensus_iupac.should eq("tkymwrsbdhvnn")
    end

    it "test_consensus_iupac_gap_modes" do
      aln = na_alignment("c-g", "caa")
      aln.consensus_iupac(gap_mode: :ignore).should eq("car")
      aln.consensus_iupac(gap_mode: :count).should eq("c?r")
      aln.consensus_iupac(gap_mode: :propagate).should eq("c-r")
    end

    it "test_consensus_iupac_yields_correct_ambiguous_bases" do
      {
        "t" => [%w[u t]],
        "m" => [%w[c a], %w[c m], %w[m a], %w[c m a]],
        "r" => [%w[g a], %w[g r], %w[r a], %w[g r a]],
        "w" => [%w[t a], %w[u a], %w[a w], %w[w t], %w[u w], %w[a t u], %w[a t u w]],
        "s" => [%w[g c], %w[g s], %w[s c], %w[g s c]],
        "y" => [%w[t c], %w[u c], %w[c y], %w[y t], %w[u y], %w[c t u], %w[c t u y]],
        "k" => [%w[t g], %w[u g], %w[g k], %w[k t], %w[u k], %w[g t u], %w[g t u k]],
        "v" => [%w[g c a], %w[m g], %w[s a], %w[r c], %w[s m], %w[r m], %w[r s], %w[m r s], %w[g c a m r s], %w[g v]],
        "b" => [%w[g c t], %w[y g], %w[t s], %w[k c], %w[s y], %w[k y], %w[k s], %w[y k s], %w[g c u y k s], %w[g b]],
        "h" => [%w[a c t], %w[y a], %w[c w], %w[m u], %w[w y], %w[m y], %w[y m w], %w[a c t y m w], %w[t h]],
        "d" => [%w[a g t], %w[t r], %w[g w], %w[a k], %w[r k], %w[w k], %w[w r], %w[w r k], %w[a g t w r k], %w[t d]],
        "n" => [%w[t c g a], %w[u c g a], %w[s w], %w[m k], %w[y r]],
      }.each do |code, cases|
        cases.each do |sequences|
          Alignment.new(sequences.map { |seq| Bio::Sequence::NA.new(seq) }).consensus_iupac.should eq(code)
        end
      end
    end

    it "test_consensus_iupac_missing_char, test_consensus_iupac_missing_char_option" do
      na_alignment("c??", "cg?").consensus_iupac.should eq("c??")
      na_alignment("c**a", "cg**").consensus_iupac(missing_char: '*').should eq("c***")
    end

    it "test_convert_match" do
      aln = na_alignment("cgatcggaag", "aaatcggtcc")
      matched = aln.convert_match
      matched[0].should eq(aln[0])
      matched[1].seq.should eq("aa.....tcc")
    end

    it "test_convert_unmatch, test_convert_unmatch_multiple_sequences" do
      na_alignment("cgatcggaag", "aa.....tcc").convert_unmatch.sequences.should eq(["cgatcggaag", "aaatcggtcc"])
      na_alignment("cgatcggaag", "aa.....tcc", "g...g..t.g").convert_unmatch.sequences.should eq(
        ["cgatcggaag", "aaatcggtcc", "ggatgggtag"])
    end

    it "test_convert_unmatch_different_length_sequences_truncates_seq_if_last_matched (keeps the mark)" do
      na_alignment("cgatcggaa", "aa.....tc.").convert_unmatch.sequences.should eq(["cgatcggaa", "aaatcggtc."])
    end

    it "test_convert_unmatch_different_match_char" do
      na_alignment("cgatcg", "aa====").convert_unmatch('=').sequences.should eq(["cgatcg", "aaatcg"])
    end

    it "test_match_line_protein" do
      aln = Alignment.new([Bio::Sequence::AA.new("WDICLHY"), Bio::Sequence::AA.new("WQIAGWY")])
      aln.match_line.should eq("*:*.  *")
    end

    it "test_normalizebang_extends_sequences_with_gaps" do
      na_alignment("c", "cg", "cga", "cgat").normalize.sequences.should eq(["c---", "cg--", "cga-", "cgat"])
    end
  end
end
