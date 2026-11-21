require "../../../spec_helper"

# BioRuby has no OBO reader; these specs follow the OBO 1.4 syntax on an
# original ontology.
describe Bio::GO::OBO do
  obo = Bio::GO::OBO.parse(File.read(fixture_path("go", "demo.obo")))
  term = obo["DEMO:0000002"].as(Bio::GO::OBO::Stanza)

  it "reads the header" do
    header = obo.header
    {header.format_version, header.data_version, header.ontology}.should eq({"1.4", "demo/2026-10-22", "demo"})
    header.default_namespace.should eq("demo_process")
    header.subsetdefs.should eq([{"demo_slim", "Demo \"slim\" subset"}])
    header.tag_values.find!(&.tag.==("ontology")).comment.should eq("an invented ontology")
    header.tags.should eq(["format-version", "data-version", "default-namespace", "subsetdef", "ontology", "remark"])
  end

  it "reads stanzas of each type" do
    obo.stanzas.map(&.type).should eq(["Term", "Term", "Term", "Typedef", "Instance"])
    obo.terms.size.should eq(3)
    obo.typedefs.map(&.id).should eq(["part_of"])
    obo.stanzas.map(&.line_number).should eq([10_i64, 17_i64, 34_i64, 42_i64, 48_i64])
  end

  it "finds stanzas by ID and alternative ID" do
    obo["DEMO:0000009"].should be(term)
    obo["DEMO:nothing"].should be_nil
  end

  it "unescapes values and strips their modifiers" do
    {term.id, term.name, term.namespace}.should eq({"DEMO:0000002", "demo synthesis", nil})
    term.tag_values.find!(&.tag.==("name")).qualifiers.should eq(%(source="DEMO:curator"))
    term.comment.should eq("Escaped ! marks stay in the text.")
    term.tag_values.find!(&.tag.==("comment")).comment.should eq("a trailing comment")
  end

  it "splits def into text and cross-references" do
    term.definition.should eq("The \"synthesis\" of demo,\nin two lines.")
    term.definition_xrefs.should eq(["DEMO:curator", "PMID:99900001", "ISBN:0-0000-0000-0"])
    term.tag_values.find!(&.tag.==("def")).qualifiers.should eq(%(confidence="high"))
  end

  it "reads synonyms, xrefs, subsets, and alt_ids" do
    synonym = Bio::GO::OBO::Synonym
    term.synonyms.should eq([synonym.new("demo formation", "RELATED", nil, ["DEMO:curator"]),
                             synonym.new("demo biosynthesis", "EXACT", "systematic_synonym", ["PMID:99900002", "DEMO:curator"])])
    term.xrefs.should eq(["EC:9.1.1.1", "Wikipedia:Demo_synthesis"])
    {term.subsets, term.alt_ids}.should eq({["demo_slim"], ["DEMO:0000009"]})
    obo["DEMO:0000001"].as(Bio::GO::OBO::Stanza).synonyms.should eq([synonym.new("demonstration", "EXACT")])
  end

  it "reads parents, relationships, and intersections" do
    term.is_a.should eq(["DEMO:0000001"])
    term.relationships.should eq([{"part_of", "DEMO:0000004"}, {"regulates", "DEMO:0000005"}])
    term.intersection_of.should eq([{nil, "DEMO:0000001"}, {"has_output", "DEMO:0000006"}])
  end

  it "reads obsolescence" do
    obsolete = obo["DEMO:0000003"].as(Bio::GO::OBO::Stanza)
    {obsolete.obsolete?, term.obsolete?}.should eq({true, false})
    {obsolete.replaced_by, obsolete.consider}.should eq({["DEMO:0000002"], ["DEMO:0000001", "DEMO:0000004"]})
  end

  it "streams stanzas one at a time" do
    Bio::GO::OBO::Reader.open(fixture_path("go", "demo.obo")) do |reader|
      reader.header.ontology.should eq("demo")
      reader.next.as(Bio::GO::OBO::Stanza).id.should eq("DEMO:0000001")
      reader.select(&.term?).map(&.id).to_a.should eq(["DEMO:0000002", "DEMO:0000003"])
    end
  end

  it "unescapes OBO escapes" do
    Bio::GO::OBO.unescape(%q(a\nb\tc\Wd\\e\{f\)).should eq("a\nb\tc d\\e{f\\")
  end

  describe "errors" do
    it "raises on a line without a colon, with the stanza ID" do
      error = expect_raises(Bio::ParseError, /Expected "tag: value"/) do
        Bio::GO::OBO.parse("format-version: 1.4\n\n[Term]\nid: DEMO:1\nnot a tag value\n")
      end
      {error.format, error.line_number, error.entry_id}.should eq({"OBO", 5_i64, "DEMO:1"})
    end

    it "raises on an unclosed stanza line and an unclosed quote" do
      expect_raises(Bio::ParseError, /without a closing \]/) { Bio::GO::OBO.parse("[Term\nid: x\n") }
      error = expect_raises(Bio::ParseError, /without its closing quote/) do
        Bio::GO::OBO.parse("[Term]\nid: X\ndef: \"open\n")
      end
      {error.line_number, error.entry_id}.should eq({3_i64, "X"})
    end

    it "raises on an unclosed cross-reference list when def is read" do
      stanza = Bio::GO::OBO.parse("[Term]\nid: X\ndef: \"text\" [A:1, B:2\n").stanzas.first
      error = expect_raises(Bio::ParseError, /Cross-reference list without its closing \] in def/) { stanza.definition }
      error.line_number.should eq(3_i64)
    end
  end
end
