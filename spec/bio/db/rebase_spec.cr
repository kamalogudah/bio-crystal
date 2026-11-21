require "../../spec_helper"

# BioRuby's test_rebase.rb cases restated on original, invented enzymes in
# the REBASE EMBOSS layout (spec/fixtures/rebase/), then boundary cases.

private def demo_rebase : Bio::REBASE
  Bio::REBASE.read(fixture_path("rebase", "emboss_e.999"), fixture_path("rebase", "emboss_r.999"),
    fixture_path("rebase", "emboss_s.999"))
end

private def rebase_error(enzymes : String, references : String? = nil, suppliers : String? = nil) : Bio::ParseError
  expect_raises(Bio::ParseError) { Bio::REBASE.new(enzymes, references, suppliers) }
end

describe Bio::REBASE do
  describe "BioRuby's test_methods cases" do
    rebase = demo_rebase

    it "reads the organism, references, suppliers, and pattern" do
      rebase["DemAI"].organism.should eq("Demonstratia alpha DA-1")
      rebase["DemAI"].references.size.should eq(2)
      rebase["DemAI"].supplier_names.should eq(["Example Enzymes Ltd."])
      rebase["DemAI"].pattern.should eq("CACCTGC")
      rebase["DemCI"].supplier_names.should eq(["Demonstration Biochemicals"])
      rebase["DemCI"].suppliers.should eq(['O'])
    end

    it "looks up enzyme names ignoring case" do
      rebase.enzyme_name?("dembi").should be_true
      rebase.enzyme_name?("DemAI").should be_true
      rebase.enzyme_name?("Demai").should be_true
      rebase.enzyme_name?("DemZI").should be_false
    end
  end

  describe "enzyme data for restriction analysis, read offline" do
    rebase = demo_rebase

    it "lists the enzymes sorted, with their count" do
      rebase.enzymes.should eq(%w[DemAI DemBI DemCI DemDI DemEI DemFI])
      rebase.size.should eq(6)
      rebase.map(&.[0]).should eq(rebase.enzymes)
    end

    it "gives each enzyme's pattern and the four cut columns in BioRuby's order" do
      aai = rebase["DemAI"]
      {aai.length, aai.ncuts, aai.blunt?}.should eq({7, 2, false})
      {aai.primary_strand_cut1, aai.complementary_strand_cut1, aai.primary_strand_cut2,
       aai.complementary_strand_cut2}.should eq({11, 15, 0, 0})
      rebase["DemCI"].blunt?.should be_true
    end

    it "keeps negative cuts and enzymes that cut twice on each strand" do
      rebase["DemDI"].complementary_strand_cut1.should eq(-3)
      eei = rebase["DemEI"]
      {eei.ncuts, eei.primary_strand_cuts, eei.complementary_strand_cuts}.should eq({4, [-11, 23], [-16, 18]})
    end

    it "gives enzymes with unknown cuts no cuts" do
      fi = rebase["DemFI"]
      {fi.ncuts, fi.primary_strand_cuts, fi.complementary_strand_cuts}.should eq({0, [] of Int32, [] of Int32})
    end

    it "reads from IOs" do
      File.open(fixture_path("rebase", "emboss_e.999")) do |file|
        Bio::REBASE.new(file)["DemBI"].pattern.should eq("GACNNNNNNGTC")
      end
    end
  end

  describe "the references file" do
    rebase = demo_rebase

    it "parses published references" do
      rebase["DemAI"].references[0].should eq(Bio::Reference.new(
        authors: ["Alder, R.", "Birch, Z.", "Cedar, A."], journal: "Nucleic Acids Res.", volume: "30", year: 2002))
      rebase["DemCI"].references[0].should eq(Bio::Reference.new(
        authors: ["Hazel, H.", "Ivy, Y."], journal: "J. Gen. Appl. Microbiol.", volume: "36", pages: "273-277",
        year: 1990))
    end

    it "parses unpublished observations" do
      rebase["DemAI"].references[1].should eq(Bio::Reference.new(
        authors: ["Birch, Z.", "Dogwood, L."], title: "Unpublished observations"))
    end

    it "reads isoschizomers, methylation, and source" do
      ci = rebase["DemCI"]
      {ci.isoschizomers, ci.methylation, ci.source}.should eq({["DemC2I", "DemC3I"], "2(5)", "IFO 0000"})
      rebase["DemAI"].isoschizomers.should be_empty
      rebase["DemAI"].methylation.should eq("")
    end

    it "reads an entry with no references and empty fields" do
      di = rebase["DemDI"]
      {di.organism, di.source, di.suppliers, di.references}.should eq(
        {"Demonstratia delta", "", [] of Char, [] of Bio::Reference})
    end

    it "gives nil for a supplier code missing from the suppliers file" do
      rebase["DemBI"].suppliers.should eq(['F', 'X'])
      rebase["DemBI"].supplier_names.should eq(["Example Enzymes Ltd.", nil])
    end

    it "leaves enzymes without a references entry, or without the file, empty" do
      rebase["DemFI"].organism.should be_nil
      rebase["DemFI"].references.should be_empty
      plain = Bio::REBASE.new("DemAI CACCTGC 7 2 0 11 15 0 0\n")
      {plain["DemAI"].organism, plain["DemAI"].suppliers, plain["DemAI"].supplier_names}.should eq(
        {nil, [] of Char, [] of String?})
    end

    it "keeps text in neither reference form as the title" do
      Bio::REBASE.raw_to_reference("Personal communication.").title.should eq("Personal communication.")
      Bio::REBASE.raw_to_reference("Oak, A., (2005) Demo J., Ser. B, vol. 4, pp. 1-2.").journal.should eq("Demo J., Ser. B")
    end
  end

  describe "malformed files" do
    it "raises for an enzyme line without nine columns" do
      error = rebase_error("# header\nDemAI CACCTGC 7 2 0 11 15\n")
      {error.format, error.line_number, error.entry_id}.should eq({"REBASE emboss_e", 2, "DemAI"})
    end

    it "raises for a non-integer cut or blunt column" do
      rebase_error("DemAI CACCTGC 7 2 0 x 15 0 0\n").message.to_s.should contain("Column 6")
      rebase_error("DemAI CACCTGC 7 2 2 11 15 0 0\n").message.to_s.should contain("blunt")
    end

    it "raises for a duplicate enzyme" do
      rebase_error("DemAI A 1 2 0 1 1 0 0\nDemAI A 1 2 0 1 1 0 0\n").line_number.should eq(2)
    end

    it "raises for a reference entry whose count does not match" do
      error = rebase_error("DemAI A 1 2 0 1 1 0 0\n", "DemAI\no\n\n\ns\nF\n2\nOne, A., Unpublished observations.\n//\n")
      {error.format, error.entry_id}.should eq({"REBASE emboss_r", "DemAI"})
      rebase_error("DemAI A 1 2 0 1 1 0 0\n", "DemAI\no\n\n\ns\nF\nmany\n//\n").line_number.should eq(7)
    end

    it "raises for a short or unterminated reference entry" do
      rebase_error("DemAI A 1 2 0 1 1 0 0\n", "DemAI\no\n//\n").message.to_s.should contain("at least 7")
      rebase_error("DemAI A 1 2 0 1 1 0 0\n", "DemAI\no\n\n\ns\nF\n0\n").message.to_s.should contain("//")
    end

    it "raises for references to an unknown enzyme" do
      error = rebase_error("DemAI A 1 2 0 1 1 0 0\n", "# c\nDemZI\no\n\n\ns\nF\n0\n//\n")
      {error.line_number, error.entry_id}.should eq({2, "DemZI"})
    end

    it "raises for a supplier line without a name" do
      rebase_error("DemAI A 1 2 0 1 1 0 0\n", nil, "F\n").format.should eq("REBASE emboss_s")
    end
  end
end
