require "../../spec_helper"

# BioRuby's test_prosite.rb cases on original entries (PROSITE itself is
# CC BY-NC-ND and not redistributed; see LICENSES/provenance.md), then
# pattern and boundary cases.

private def prosite_entries : Array(Bio::PROSITE)
  Bio::FlatFile.open(Bio::PROSITE, fixture_path("prosite", "demo.dat"), &.to_a)
end

private def pattern_error(pattern : String) : Bio::PROSITE::PatternError
  expect_raises(Bio::PROSITE::PatternError) { Bio::PROSITE.pa2re(pattern) }
end

describe Bio::PROSITE do
  it "has BioRuby's constants (TestPROSITEConst)" do
    {Bio::PROSITE::TERMINATOR, Bio::PROSITE::TAG_SIZE}.should eq({"//", 5})
  end

  describe "a pattern entry (TestPROSITE)" do
    entry = prosite_entries.first

    it "reads the identification lines" do
      {entry.name, entry.division, entry.ac, entry.entry_id}.should eq({"DEMO_GLYCOSYLATION", "PATTERN", "PS99001", "PS99001"})
      entry.dt.should eq("OCT-2026 (CREATED); OCT-2026 (DATA UPDATE); OCT-2026 (INFO UPDATE).")
      entry.date.should eq(entry.dt)
      {entry.de, entry.definition}.should eq({"Demo glycosylation site.", "Demo glycosylation site."})
      {entry.pa, entry.pattern}.should eq({"N-{P}-[ST]-{P}.", "N-{P}-[ST]-{P}."})
      {entry.ma, entry.profile, entry.ru, entry.rule}.should eq({nil, nil, nil, nil})
    end

    it "reads the NR statistics" do
      entry.nr.should eq({"RELEASE" => "2026_05,570000", "TOTAL" => "2100(1900)", "POSITIVE" => "2000(1800)",
                          "UNKNOWN" => "10(9)", "FALSE_POS" => "90(91)", "FALSE_NEG" => "12", "PARTIAL" => "3"})
      entry.statistics.should eq(entry.nr)
      entry.release.should eq({"2026_05", 570000})
      {entry.swissprot_release_number, entry.swissprot_release_sequences}.should eq({"2026_05", 570000})
      {entry.total, entry.total_hits, entry.total_sequences}.should eq({ {2100, 1900}, 2100, 1900 })
      {entry.positive, entry.positive_hits, entry.positive_sequences}.should eq({ {2000, 1800}, 2000, 1800 })
      {entry.unknown, entry.unknown_hits, entry.unknown_sequences}.should eq({ {10, 9}, 10, 9 })
      {entry.false_pos, entry.false_positive_hits, entry.false_positive_sequences}.should eq({ {90, 91}, 90, 91 })
      {entry.false_neg, entry.false_negative_hits, entry.partial}.should eq({12, 12, 3})
    end

    it "reads the CC comments" do
      entry.cc.should eq({"TAXO-RANGE" => "??EPV", "MAX-REPEAT" => "40", "SITE" => "1,carbohydrate", "SKIP-FLAG" => "TRUE"})
      entry.comment.should eq(entry.cc)
      entry.taxon_range.should eq("??EPV")
      entry.taxon_range_expanded.should eq(["eukaryotes", "prokaryotes", "eukaryotic viruses"])
      {entry.max_repeat, entry.site, entry.skip_flag?}.should eq({40, {1, "carbohydrate"}, true})
    end

    it "reads the Swiss-Prot cross-references" do
      entry.dr.size.should eq(6)
      entry.dr["Q9DEM0"].should eq({"DEMA_DEMO", "T"})
      entry.sp_xref.should eq(entry.dr)
      entry.list_xref("").should be_empty
      entry.list_truepositive.should eq(["Q9DEM0", "Q9DEM1"])
      entry.list_truepositive(by_name: true).should eq(["DEMA_DEMO", "DEMB_DEMO"])
      entry.list_falsenegative.should eq(["Q9DEM2"])
      entry.list_falsepositive.should eq(["Q9DEM3"])
      entry.list_potentialhit.should eq(["Q9DEM3"])
      entry.list_unknown.should eq(["Q9DEM4"])
      entry.list_xref("N").should eq(["Q9DEM5"])
    end

    it "reads the PDB and PDOC references" do
      {entry.pdb_xref, entry.pdoc_xref}.should eq({["9ZZA", "9ZZB"], "PDOC99001"})
    end

    it "converts its pattern to a Regex" do
      entry.re.should eq(/N[^P][ST][^P]/i)
      entry.pa2re("[AC]-x-V-x(4)-{ED}.").should eq(/[AC].V.{4}[^ED]/i)
      Bio::PROSITE.pa2re("[AC]-x-V-x(4)-{ED}.").should eq(/[AC].V.{4}[^ED]/i)
      entry.to_biosequence.entry_id.should eq("PS99001")
    end
  end

  describe "other entries" do
    _, anchored, profile = prosite_entries

    it "reads an anchored pattern and its taxa" do
      anchored.re.should eq(/^M.{2,3}[DE].[LIVM]{2}(?:[GA]|$)/i)
      anchored.re.as(Regex).matches?("mkkdalvg").should be_true
      anchored.re.as(Regex).matches?("MKKDALV").should be_true
      anchored.re.as(Regex).matches?("AMKKDALVG").should be_false
      anchored.taxon_range_expanded.should eq(["archaebacteria", "eukaryotes"])
      {anchored.max_repeat, anchored.site, anchored.skip_flag?, anchored.nr.empty?}.should eq({nil, nil, false, true})
      {anchored.total, anchored.release, anchored.false_neg}.should eq({nil, nil, nil})
    end

    it "reads a profile with a rule" do
      {profile.division, profile.pa, profile.re}.should eq({"MATRIX", nil, nil})
      profile.ma.to_s.should start_with("/GENERAL_SPEC: ALPHABET='ABCDEFGHIKLMNPQRSTVWYZ'; LENGTH=2;")
      profile.rule.should eq("Demo rule: the domain must be followed by a demo site.")
      {profile.max_repeat, profile.dr.empty?, profile.pdb_xref.empty?}.should eq({1, true, true})
    end
  end

  describe "patterns" do
    it "translates each element" do
      {
        "C-x-[DE]-{P}-H." => /C.[DE][^P]H/i,
        "<A-x(2,4)-G>"    => /^A.{2,4}G$/i,
        "[RK](2)-x-[ST]"  => /[RK]{2}.[ST]/i,
        "R - G - D ."     => /RGD/i,
        "a-x-[st]"        => /A.[ST]/i,
        "W-x(0,1)-[G>]"   => /W.{0,1}(?:[G]|$)/i,
        "C-[>]"           => /C$/i,
      }.each do |pattern, regex|
        Bio::PROSITE.pa2re(pattern).should eq(regex)
      end
    end

    it "reports the column of each kind of error" do
      {
        "[AC]-x-V-x(4)-{ED" => {"Missing '}'", 15},
        "A-B-"              => {"Missing element after '-'", 5},
        "A--B"              => {"Expected a residue, 'x', '[', or '{', found '-'", 3},
        "A-x(3,1)"          => {"maximum below its minimum", 4},
        "A-x(n)"            => {"Repetition must be (n) or (n,m), found (n)", 4},
        "A-x(2"             => {"Missing ')'", 4},
        "A-1"               => {"found '1'", 3},
        "[G>]-A"            => {"'>' inside brackets is only allowed in the last element", 1},
        "A B C."            => {"Expected '-' between elements, found 'B'", 3},
        "A>-C"              => {"Unexpected '-' after '>'", 3},
        "{}"                => {"Empty {}", 1},
        "[A1]"              => {"Unexpected '1' inside [...]", 3},
        "."                 => {"Empty pattern", 1},
      }.each do |pattern, (message, column)|
        error = pattern_error(pattern)
        error.message.to_s.should contain(message)
        {error.pattern, error.column, error.format}.should eq({pattern, column, "PROSITE pattern"})
      end
    end

    it "names the entry whose pattern is invalid" do
      entry = Bio::PROSITE.new(File.read(fixture_path("prosite", "bad_pattern.dat")))
      error = expect_raises(Bio::PROSITE::PatternError, /Unexpected '-' inside \[\.\.\.\]/) { entry.re }
      {error.entry_id, error.column}.should eq({"PS99009", 11})
    end
  end

  describe "flat files" do
    it "skips the release notes and reads every entry" do
      prosite_entries.map(&.ac).should eq(["PS99001", "PS99002", "PS99003"])
      prosite_entries.map(&.line_number).should eq([5_i64, 21_i64, 29_i64])
    end

    it "is detected after the release notes, and only for PROSITE ID lines" do
      text = File.read(fixture_path("prosite", "demo.dat"))
      Bio::FormatDetector.default.detect(text.to_slice).should eq("PROSITE")
      Bio::FlatFile.auto(IO::Memory.new(text), &.to_a).size.should eq(3)
      Bio::PROSITE.detect?("ID   DEMO; RULE.\n".to_slice).should be_true
      Bio::PROSITE.detect?("ID   X_HUMAN    Reviewed;  393 AA.\n".to_slice).should be_false
      Bio::PROSITE.detect?("CC   only notes\n//\n".to_slice).should be_false
    end

    it "reads RU as the rule, not a reference line" do
      Bio::PROSITE.new("ID   X; RULE.\nRU   A rule\nRU   on two lines.\n").rule.should eq("A rule on two lines.")
    end
  end
end
