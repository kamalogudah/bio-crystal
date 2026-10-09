require "../../spec_helper"

# BioRuby's test_medline.rb cases, restated on PubMed records recorded for this
# shard (spec/fixtures/eutils, abstracts replaced; see record.sh) instead of
# BioRuby's 20146148_modified.medline. 16734914 is the record BioRuby's AGILE
# constant holds, as PubMed serves it today.

private def medline_records(name : String) : Array(Bio::MEDLINE)
  Bio::MEDLINE.parse_all(File.read(fixture_path("eutils", name)))
end

describe Bio::MEDLINE do
  describe "a PubMed record (20739307)" do
    bioruby = medline_records("efetch_medline.txt").first

    it "reads the identifiers and citation fields" do
      {bioruby.pmid, bioruby.entry_id, bioruby.ui}.should eq({"20739307", "20739307", nil})
      {bioruby.ta, bioruby.journal, bioruby.vi, bioruby.volume, bioruby.ip, bioruby.issue}
        .should eq({"Bioinformatics", "Bioinformatics", "26", "26", "20", "20"})
      {bioruby.dp, bioruby.date, bioruby.year}.should eq({"2010 Oct 15", "2010 Oct 15", 2010})
      {bioruby.pg, bioruby.pages}.should eq({"2617-9", "2617-2619"})
      bioruby.ti.should eq("BioRuby: bioinformatics software for the Ruby programming language.")
      bioruby.title.should eq(bioruby.ti)
      bioruby.ab.should eq("(Abstract omitted from this fixture; see PubMed.)")
    end

    it "joins continuation lines with one space" do
      bioruby.so.should eq("Bioinformatics. 2010 Oct 15;26(20):2617-9. doi: 10.1093/bioinformatics/btq475. Epub 2010 Aug 25.")
      bioruby.affiliations.should eq(["Department of Genome Informatics, Genome Information Research Center, " \
                                      "Research Institute for Microbial Diseases, Osaka University, Japan."])
    end

    it "reads authors as written and as citations write them" do
      bioruby.au.should eq(["Goto N", "Prins P", "Nakao M", "Bonnal R", "Aerts J", "Katayama T"])
      bioruby.fau.first.should eq("Goto, Naohisa")
      bioruby.authors.should eq(["Goto, N.", "Prins, P.", "Nakao, M.", "Bonnal, R.", "Aerts, J.", "Katayama, T."])
    end

    it "reads repeated fields in order" do
      bioruby.mh.should eq(["Computational Biology", "Databases, Factual", "MEDLINE", "Phylogeny",
                            "*Programming Languages", "Sequence Analysis, Protein", "*Software"])
      bioruby.pt.should eq(["Journal Article", "Research Support, Non-U.S. Gov't"])
      bioruby.values("IS").should eq(["1367-4811 (Electronic)", "1367-4803 (Print)", "1367-4803 (Linking)"])
      bioruby["IS"]?.should eq("1367-4811 (Electronic)")
      bioruby.tags.first(4).should eq(["PMID", "OWN", "STAT", "DCOM"])
    end

    it "reads article identifiers" do
      {bioruby.doi, bioruby.pii}.should eq({"10.1093/bioinformatics/btq475", "btq475"})
    end

    it "converts to a Bio::Reference" do
      bioruby.reference.should eq(Bio::Reference.new(
        authors: ["Goto, N.", "Prins, P.", "Nakao, M.", "Bonnal, R.", "Aerts, J.", "Katayama, T."],
        title: "BioRuby: bioinformatics software for the Ruby programming language.",
        journal: "Bioinformatics", volume: "26", issue: "20", pages: "2617-2619", year: 2010,
        pubmed: "20739307", doi: "10.1093/bioinformatics/btq475",
        abstract: "(Abstract omitted from this fixture; see PubMed.)",
        mesh: ["Computational Biology", "Databases, Factual", "MEDLINE", "Phylogeny",
               "*Programming Languages", "Sequence Analysis, Protein", "*Software"],
        affiliations: ["Department of Genome Informatics, Genome Information Research Center, " \
                       "Research Institute for Microbial Diseases, Osaka University, Japan."]))
    end
  end

  describe "the AGILE record (16734914)" do
    agile = medline_records("efetch_medline.txt").last

    it "reads authors with two initials" do
      agile.authors.should eq(["Kane, D. W.", "Hohman, M. M.", "Cerami, E. G.", "McCormick, M. W.",
                               "Kuhlmman, K. F.", "Byrd, J. A."])
    end

    it "leaves missing fields empty" do
      {agile.ip, agile.issue, agile.ui}.should eq({nil, nil, nil})
      agile.reference.issue.should be_nil
      agile.values("CN").should be_empty
      {agile.pages, agile.year}.should eq({"273", 2006})
      agile.affiliations.should eq(["SRA International, 4300 Fair Lakes Court, Fairfax, VA 22033, USA. david_kane@sra.com"])
    end
  end

  describe "#authors" do
    it "keeps a suffix after the initials" do
      Bio::MEDLINE.new("AU  - Jenkins FA Jr").authors.should eq(["Jenkins, F. A. Jr"])
    end

    it "keeps a surname in capitals" do
      Bio::MEDLINE.new("AU  - GARTLER SM").authors.should eq(["GARTLER, S. M."])
    end

    it "keeps multi-word surnames and single names" do
      Bio::MEDLINE.new("AU  - van der Berg J\nAU  - Plato").authors.should eq(["van der Berg, J.", "Plato"])
    end
  end

  describe "#pages" do
    it "writes the last page in full for a single range only" do
      {"2617-9" => "2617-2619", "87-95" => "87-95", "273" => "273", "e1003" => "e1003", "R12-5" => "R12-R15",
       "123-" => "123-", "1-2, 5-6" => "1-2, 5-6", "1-2-3" => "1-2-3"}.each do |written, pages|
        Bio::MEDLINE.new("PG  - #{written}").pages.should eq(pages)
      end
      Bio::MEDLINE.new("PMID- 1").pages.should be_nil
    end
  end

  describe "#doi" do
    it "falls back to LID" do
      Bio::MEDLINE.new("PMID- 1\nLID - 10.1000/x1 [doi]\nAID - S0001 [pii]").doi.should eq("10.1000/x1")
      Bio::MEDLINE.new("PMID- 1\nLID - e1003 [pii]").doi.should be_nil
    end
  end

  describe "parsing" do
    it "accepts CRLF, surrounding blank lines, and empty values" do
      record = Bio::MEDLINE.new("\r\n\r\nPMID- 1\r\nTI  - A title\r\n      continued.\r\nCI  -\r\n\r\n")
      record.fields.should eq([{"PMID", "1"}, {"TI", "A title continued."}, {"CI", ""}])
    end

    it "raises for a malformed line, with its line number and the PMID" do
      error = expect_raises(Bio::ParseError, "Expected a field") { Bio::MEDLINE.new("\nPMID- 42\nTI  - x\nnot a field") }
      {error.format, error.line_number, error.entry_id}.should eq({"MEDLINE", 4, "42"})
      expect_raises(Bio::ParseError, "Expected a field") { Bio::MEDLINE.new("      continuation first") }
      expect_raises(Bio::ParseError, "Expected a field") { Bio::MEDLINE.new("ti  - lower case") }
      expect_raises(Bio::ParseError, "Expected a field") { Bio::MEDLINE.new("TI  -no space") }
    end

    it "raises for two records" do
      error = expect_raises(Bio::ParseError, "Blank line inside a record") { Bio::MEDLINE.new("PMID- 1\n\nPMID- 2\n") }
      error.line_number.should eq(2)
    end

    it "compares records by their fields" do
      Bio::MEDLINE.new("PMID- 1\nTI  - x").should eq(Bio::MEDLINE.new("PMID- 1\nTI  - x\n"))
      Bio::MEDLINE.new("PMID- 1").should_not eq(Bio::MEDLINE.new("PMID- 2"))
    end
  end

  describe Bio::MEDLINE::Reader do
    it "reads every record of a file" do
      records = Bio::MEDLINE::Reader.open(fixture_path("eutils", "efetch_history_0.txt"), &.to_a)
      records.map(&.pmid).should eq(["31278684", "25431153", "23749959", "22994508", "22399473"])
    end

    it "reads records split across tiny reads and separated by several blank lines" do
      text = "PMID- 1\nTI  - one\n\n\n\nPMID- 2\nTI  - two\n      lines\n"
      Bio::MEDLINE::Reader.new(ChunkedIO.new(IO::Memory.new(text), 3)).map(&.title).to_a.should eq(["one", "two lines"])
      Bio::MEDLINE::Reader.new("").to_a.should be_empty
      Bio::MEDLINE::Reader.new("\n\n").to_a.should be_empty
    end

    it "reports line numbers within the whole input" do
      error = expect_raises(Bio::ParseError) { Bio::MEDLINE::Reader.new("PMID- 1\n\nPMID- 2\nbad\n").to_a }
      {error.line_number, error.entry_id}.should eq({4, "2"})
    end
  end
end
