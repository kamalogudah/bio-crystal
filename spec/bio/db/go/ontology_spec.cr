require "../../../spec_helper"

# BioRuby's TestBioGOOntology cases (test_go.rb) on an original DAG-Edit
# ontology with invented GO:0099xxx IDs.
describe Bio::GO::Ontology do
  ontology = Bio::GO::Ontology.new(File.read(fixture_path("go", "demo.ontology")))

  it "parses the file" do
    ontology.should be_a(Bio::GO::Ontology)
    ontology.header_lines["date"].should eq("Thu Oct 22 08:00:00 UTC 2026")
    ontology.header_lines["saved_by"].should eq("demo curator")
    ontology.header_lines["version"].should eq("$Revision: 1.1 $")
  end

  it "finds terms by primary and secondary ID" do
    ontology.goid2term("0099010").should eq("demo_component")
    ontology.goid2term("0099011").should eq("demo_component")
    ontology.id2id["0099011"].should eq("0099010")
    ontology.goid2term("0099014").should eq("demo organelle")
    ontology.goid2term("0000001").should be_nil
  end

  it "reads the GO IDs of a line" do
    Bio::GO::Ontology.parse_goids("<demo_component ; GO:0099010, GO:0099011 ; synonym:demo component ; synonym:x")
      .should eq(["0099010", "0099011"])
    Bio::GO::Ontology.parse_goids("no ids here").should be_empty
  end

  it "records each parent-child edge, including further parents on a line" do
    relation = Bio::GO::Ontology::Relation
    ontology.relations.should eq([
      relation.new("0099000", "0099010", "<"), relation.new("0099000", "0099011", "<"),
      relation.new("0099010", "0099012", "%"),
      relation.new("0099012", "0099013", "<"), relation.new("0099010", "0099013", "%"),
      relation.new("0099013", "0099014", "%"), relation.new("0099012", "0099014", "<"),
      relation.new("0099010", "0099015", "<"),
    ])
  end

  it "raises on a line indented two levels below its parent" do
    error = expect_raises(Bio::ParseError, /Term at depth 2 has no parent at depth 1/) do
      Bio::GO::Ontology.new("$root ; GO:0000001\n  <deep ; GO:0000002\n")
    end
    {error.format, error.line_number, error.entry_id}.should eq({"GO ontology", 2_i64, "GO:0000002"})
  end
end
