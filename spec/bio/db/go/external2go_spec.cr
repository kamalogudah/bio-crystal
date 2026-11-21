require "../../../spec_helper"

# BioRuby's External2go cases (test_go.rb) on an original mapping file.
describe Bio::GO::External2go do
  text = File.read(fixture_path("go", "demo2go"))
  e2g = Bio::GO::External2go.parse(text)

  it "parses the mappings" do
    mapping = Bio::GO::External2go::Mapping
    e2g.to_a.should eq([
      mapping.new("DemoDB", "DM0001", "demo synthase activity", "GO:0099001"),
      mapping.new("DemoDB", "DM0002\\,a", "demo process", "GO:0099002"),
      mapping.new("OtherDB", "42", "demo synthase activity", "GO:0099001"),
    ])
    Bio::GO::External2go.parser(text).size.should eq(3)
  end

  it "reads the header" do
    e2g.date.should eq("2026/10/22 08:00:00")
    e2g.description.should eq(["Mapping of invented demo identifiers to invented GO terms.", "Demo: https://example.org/demo"])
  end

  it "builds a mapping list with a date and description" do
    built = Bio::GO::External2go.new(date: "$Date: 2026/10/22 $", description: [" demo"])
    {built.date, built.description, built.size}.should eq({"$Date: 2026/10/22 $", [" demo"], 0})
  end

  it "writes the file back" do
    e2g.to_s.should eq(text.chomp)
  end

  it "lists each value once" do
    e2g.dbs.should eq(["DemoDB", "OtherDB"])
    e2g.db_ids.should eq(["DM0001", "DM0002\\,a", "42"])
    e2g.go_terms.should eq(["demo synthase activity", "demo process"])
    e2g.go_ids.should eq(["GO:0099001", "GO:0099002"])
  end

  it "raises with the line on an invalid line" do
    error = expect_raises(Bio::ParseError, /Expected "DB:ID > GO:term ; GO:id"/) do
      Bio::GO::External2go.parse("!date: x\nprobably this occurs error\n")
    end
    {error.format, error.line_number}.should eq({"external2go", 2_i64})
  end
end
