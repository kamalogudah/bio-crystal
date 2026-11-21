require "../../spec_helper"

# BioRuby's test_litdb.rb cases on its 1717226.litdb fixture (imported
# byte for byte; see LICENSES/provenance.md), then boundary cases on
# original entries.

private def litdb_fixture : Bio::LITDB
  Bio::LITDB.new(File.read(fixture_path("litdb", "1717226.litdb")))
end

private ENTRY_1717226_TITLE = "Characterization of an Escherichia coli gene encoding betaine aldehyde " \
                              "dehydrogenase (BADH). Structural similarity to mammalian ALDHs and a plant BADH."

describe Bio::LITDB do
  describe "BioRuby's 1717226 entry" do
    entry = litdb_fixture

    it "reads each field, joining continuation lines" do
      entry.entry_id.should eq("1717226")
      entry.title.should eq(ENTRY_1717226_TITLE)
      entry.definition.should eq(entry.title)
      entry.field.should eq("q (sequence analysis)")
      entry.journal.should eq("Gene")
      entry.volume.should eq("Vol.103, No.1, 45-52 (1991)")
      entry.author.should eq("Boyd,L.A.;Adam,L.;Pelcher,L.E.;McHughen,A.;Hirji,R.; Selvaraj,G.")
      entry.tags.should eq(["CODE", "TITLE", "FIELD", "JOURNAL", "VOLUME", "KEYWORD", "AUTHOR"])
    end

    it "splits keywords at ;;" do
      entry.keyword.should eq(["*Betaine Aldehyde Dehydrogenase", "*betB Gene;E.coli",
                               "Seq Determination;1854bp;491AAs", "Hydropathy Plot;*EC1.2.1.8",
                               "Seq Comparison"])
    end

    it "converts to a Bio::Reference" do
      entry.reference.should eq(Bio::Reference.new(
        authors: ["Boyd, L.A.", "Adam, L.", "Pelcher, L.E.", "McHughen, A.", "Hirji, R.", "Selvaraj, G."],
        title: ENTRY_1717226_TITLE, journal: "Gene", volume: "103", issue: "1", pages: "45-52", year: 1991))
    end

    it "converts to a Bio::Sequence with no residues" do
      seq = entry.to_biosequence
      {seq.seq, seq.entry_id, seq.definition}.should eq({"", "1717226", ENTRY_1717226_TITLE})
      seq.keywords.size.should eq(5)
      seq.references.to_a.should eq([entry.reference])
    end
  end

  describe "VOLUME layouts" do
    it "reads a volume without an issue" do
      ref = Bio::LITDB.new("CODE        1\nJOURNAL     J.Biol.Chem.\nVOLUME      Vol.266, 1-9 (1991)\nEND\n").reference
      {ref.journal, ref.volume, ref.issue, ref.pages, ref.year}.should eq({"J. Biol. Chem.", "266", nil, "1-9", 1991})
    end

    it "gives nothing from a VOLUME without a comma" do
      ref = Bio::LITDB.new("CODE        1\nVOLUME      in press\n").reference
      {ref.volume, ref.issue, ref.pages, ref.year}.should eq({nil, nil, nil, nil})
    end

    it "leaves the year out when it is not a number" do
      ref = Bio::LITDB.new("CODE        1\nVOLUME      Vol.1, 2-3\n").reference
      {ref.pages, ref.year}.should eq({"2-3", nil})
    end
  end

  describe "missing fields" do
    entry = Bio::LITDB.new("CODE        9\nEND\n")

    it "gives nil, or no keywords and authors" do
      {entry.title, entry.field, entry.journal, entry.volume, entry.author}.should eq({nil, nil, nil, nil, nil})
      entry.keyword.should be_empty
      entry.reference.should eq(Bio::Reference.new)
    end
  end

  describe "errors" do
    it "raises on text after the END line" do
      error = expect_raises(Bio::ParseError, /Text after the END line/) do
        Bio::LITDB.new("CODE        1\nEND\nTITLE       stray\n")
      end
      {error.format, error.line_number}.should eq({"LITDB", 3_i64})
    end

    it "raises on an indented first line" do
      error = expect_raises(Bio::ParseError) { Bio::LITDB.new("            orphan\nCODE        1\n") }
      {error.format, error.line_number}.should eq({"LITDB", 1_i64})
    end
  end

  describe "flat files" do
    two = "CODE        1\nTITLE       First.\nEND\nCODE        2\nTITLE       Second\n            entry.\nEND\n"

    it "reads entries separated by END lines, with their positions" do
      entries = Bio::FlatFile.open(Bio::LITDB, IO::Memory.new(two), &.to_a)
      entries.map(&.entry_id).should eq(["1", "2"])
      entries.map(&.title).should eq(["First.", "Second entry."])
      entries.map(&.line_number).should eq([1_i64, 4_i64])
    end

    it "is detected" do
      Bio::FormatDetector.default.detect(two.to_slice).should eq("LITDB")
      Bio::FlatFile.auto(IO::Memory.new(two), &.to_a).map(&.entry_id).should eq(["1", "2"])
      fixture_io("litdb", "1717226.litdb") { |io| Bio::FlatFile.auto(io, &.to_a).size.should eq(1) }
    end

    it "is not detected from a CODE word inside a line" do
      Bio::LITDB.detect?("TITLE       CODE        x\n".to_slice).should be_false
      Bio::LITDB.detect?("CODE\n".to_slice).should be_false
    end
  end
end
