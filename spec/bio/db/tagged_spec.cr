require "../../spec_helper"

# Original test entries in GenBank-like and EMBL-like layouts; not upstream data.
private GENBANK_LIKE = <<-TEXT
  LOCUS       DEMO0001                  24 bp    DNA     linear   SYN 01-OCT-2026
  DEFINITION  Synthetic demo construct for tokenizer
              tests, split over two lines.
  ACCESSION   DEMO0001
  KEYWORDS    demo; syn-
                thetic.
  SOURCE      synthetic construct
    ORGANISM  synthetic construct
              other sequences; artificial sequences.
  REFERENCE   1  (bases 1 to 24)
    AUTHORS   Doe,J.
    TITLE     First
  REFERENCE   2  (bases 1 to 12)
    AUTHORS   Roe,R.
  ORIGIN
          1 acgtacgtac gtacgtacgt acgt
  //

  TEXT

private EMBL_LIKE = <<-TEXT
  ID   DEMO0001; SV 1; linear; genomic DNA; STD; SYN; 24 BP.
  XX
  AC   DEMO0001;
  XX
  DE   Synthetic demo construct for tokenizer
  DE   tests.
  XX
  RN   [1]
  RA   Doe J.;
  RT   "First";
  XX
  RN   [2]
  RA   Roe R.;
  XX
  SQ   Sequence 24 BP;
       acgtacgtac gtacgtacgt acgt                                        24
  //

  TEXT

private class DemoNCBI < Bio::NCBIDB
  def initialize(text : String, **options)
    super(text, 12, **options)
  end

  def entry_id : String?
    fetch("LOCUS").try(&.split.first?)
  end

  def definition : String?
    fetch("DEFINITION")
  end

  def to_biosequence : Bio::Sequence
    Bio::Sequence.new("", entry_id: entry_id, definition: definition)
  end
end

private class DemoKEGG < Bio::KEGGDB
  def entry_id : String?
    fetch("ENTRY").try(&.split.first?)
  end

  def definition : String?
    fetch("NAME")
  end

  def to_biosequence : Bio::Sequence
    Bio::Sequence.new("", entry_id: entry_id, definition: definition)
  end
end

private class DemoEMBL < Bio::EMBLDB
  def initialize(text : String, **options)
    super(text, 5, **options)
  end

  def entry_id : String?
    fetch("ID").try(&.split(';').first?)
  end

  def definition : String?
    fetch("DE")
  end

  def to_biosequence : Bio::Sequence
    Bio::Sequence.new("", entry_id: entry_id, definition: definition)
  end

  def self.flat_file_splitter : Bio::FlatFile::Splitter
    Bio::FlatFile::Delimited.new("EMBL", terminator: "//")
  end

  def self.from_flat_file(entry : Bio::FlatFile::RawEntry, *, lenient : Bool = false) : self
    new(entry.to_s, format: "EMBL", line_number: entry.line_number, byte_offset: entry.byte_offset)
  end
end

describe Bio::NCBIDB do
  entry = DemoNCBI.new(GENBANK_LIKE)

  it "lists tags in order, once each, without the terminator" do
    entry.tags.should eq(["LOCUS", "DEFINITION", "ACCESSION", "KEYWORDS", "SOURCE", "REFERENCE", "ORIGIN"])
    entry.exists?("SOURCE").should be_true
    entry.exists?("ORGANISM").should be_false
    entry.exists?("//").should be_false
  end

  it "keeps each field's lines, and repeated tags separately and joined" do
    entry.get("ACCESSION").should eq("ACCESSION   DEMO0001\n")
    entry.fields("REFERENCE").size.should eq(2)
    entry.fields("REFERENCE")[1].should eq("REFERENCE   2  (bases 1 to 12)\n  AUTHORS   Roe,R.\n")
    entry.get("REFERENCE").should eq(entry.fields("REFERENCE").join)
    entry.get("COMMENT").should be_nil
    entry.fields("COMMENT").should be_empty
  end

  it "fetches field contents without the tag column, with whitespace collapsed" do
    entry.entry_id.should eq("DEMO0001")
    entry.definition.should eq("Synthetic demo construct for tokenizer tests, split over two lines.")
    # Every line loses its first tag_size columns, subfield tags included.
    entry.fetch("SOURCE").should eq("synthetic construct synthetic construct other sequences; artificial sequences.")
    entry.fetch("SOURCE", skip: 2).should eq("other sequences; artificial sequences.")
    entry.fetch("COMMENT").should be_nil
  end

  it "joins lines indented past the tag column, without a space after a hyphen" do
    entry.field_lines("KEYWORDS").should eq(["demo; syn-thetic."])
    entry.field_lines("DEFINITION").should eq(["Synthetic demo construct for tokenizer", "tests, split over two lines."])
    entry.field_lines("SOURCE").should eq(["synthetic construct", "synthetic construct", "other sequences; artificial sequences."])
    entry.field_lines("COMMENT").should be_empty
  end

  it "splits a field into subfields" do
    entry.subfields(entry.get("SOURCE").should_not be_nil).should eq([
      "SOURCE      synthetic construct\n",
      "  ORGANISM  synthetic construct\n            other sequences; artificial sequences.\n",
    ])
    entry.subfields(entry.fields("REFERENCE")[0]).size.should eq(3)
  end

  it "accepts CRLF line endings and blank lines" do
    crlf = DemoNCBI.new("\r\nLOCUS       X1 5 bp\r\n\r\nDEFINITION  a\r\n            b\r\n//\r\n")

    crlf.tags.should eq(["LOCUS", "DEFINITION"])
    crlf.definition.should eq("a b")
    crlf.get("DEFINITION").should eq("DEFINITION  a\n            b\n")
  end

  it "raises at text before the first tag, with its position in the input" do
    error = expect_raises(Bio::ParseError) do
      DemoNCBI.new("\n   stray\nLOCUS       X\n", format: "GenBank", line_number: 10_i64, byte_offset: 100_i64)
    end

    error.message.to_s.should eq("Expected a field tag at the start of the entry (format GenBank, line 11, byte 101)")
  end

  it "rejects a tag size that is not positive" do
    expect_raises(ArgumentError) { DemoKEGG.new("ENTRY       X\n", 0) }
  end
end

describe "BioRuby test_db.rb fetch cases" do
  it "fetches with a 10-column NCBI tag" do
    DemoKEGG.new("LOCUS     demo\n", 10).fetch("LOCUS").should eq("demo")
  end

  it "fetches EMBL fields across XX with a 2-column tag" do
    two = TwoColumnEMBL.new("ID one\nXX\nCC first\nCC second\n")
    two.fetch("ID").should eq("one")
    two.fetch("CC").should eq("first second")
  end
end

private class TwoColumnEMBL < Bio::EMBLDB
  def initialize(text : String)
    super(text, 2)
  end

  def entry_id : String?
    fetch("ID")
  end

  def definition : String?
    nil
  end

  def to_biosequence : Bio::Sequence
    Bio::Sequence.new("")
  end
end

describe Bio::KEGGDB do
  it "uses a 12-column tag by default" do
    entry = DemoKEGG.new("ENTRY       K00001  KO\nNAME        E1.1.1.1, adh\nDEFINITION  alcohol\n            dehydrogenase\n///\n")

    entry.tag_size.should eq(12)
    entry.entry_id.should eq("K00001")
    entry.definition.should eq("E1.1.1.1, adh")
    entry.fetch("DEFINITION").should eq("alcohol dehydrogenase")
    entry.tags.should eq(["ENTRY", "NAME", "DEFINITION", "///"])
  end
end

describe Bio::EMBLDB do
  entry = DemoEMBL.new(EMBL_LIKE)

  it "groups consecutive lines by line code, dropping XX and the terminator" do
    entry.tags.should eq(["ID", "AC", "DE", "R", "SQ"])
    entry.exists?("XX").should be_false
    entry.get("DE").should eq("DE   Synthetic demo construct for tokenizer\nDE   tests.\n")
  end

  it "makes each reference one field under R" do
    entry.fields("R").size.should eq(2)
    entry.fields("R")[1].should eq("RN   [2]\nRA   Roe R.;\n")
  end

  it "fetches contents without line codes" do
    entry.entry_id.should eq("DEMO0001")
    entry.definition.should eq("Synthetic demo construct for tokenizer tests.")
    entry.fetch("R", skip: 1).should eq(%(Doe J.; "First"; [2] Roe R.;))
  end

  it "keeps sequence lines, which have a blank line code, with the SQ field" do
    (entry.get("SQ").should_not be_nil).lines.size.should eq(2)
  end

  it "raises at a line without a line code and no field to continue" do
    error = expect_raises(Bio::ParseError) { DemoEMBL.new("ID   X\nXX\n     acgt\n", format: "EMBL") }
    {error.format, error.line_number, error.byte_offset}.should eq({"EMBL", 3, 10})

    expect_raises(Bio::ParseError, /line 1, byte 0/) { DemoEMBL.new("     acgt\n") }
  end

  it "reads entries through Bio::FlatFile with positions in the whole input" do
    text = EMBL_LIKE + EMBL_LIKE.sub("DEMO0001;", "DEMO0002;") + "ID   BAD\nXX\n bad\n//\n"

    Bio::FlatFile.open(DemoEMBL, IO::Memory.new(text)) do |reader|
      reader.next.as(DemoEMBL).entry_id.should eq("DEMO0001")
      reader.next.as(DemoEMBL).entry_id.should eq("DEMO0002")
      error = expect_raises(Bio::ParseError) { reader.next }
      error.line_number.should eq(EMBL_LIKE.lines.size * 2 + 3)
    end
  end
end
