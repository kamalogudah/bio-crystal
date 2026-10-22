require "../../../spec_helper"

# BioRuby's TestGeneAssociation cases (test_go.rb) on original GAF lines.
private LINE = "DEMO\tD0002\tdemB\t\tGO:0099003\tDEMO_REF:0002|PMID:99900009\tISS\t\tC\tdemonstrase\t" \
               "demB1|DMO_0043\tgene\ttaxon:999001\t20261020\tDEMO\t\t"

describe Bio::GO::GeneAssociation do
  ga = Bio::GO::GeneAssociation.new(LINE)

  it "reads each column" do
    {ga.db, ga.db_object_id, ga.entry_id, ga.db_object_symbol}.should eq({"DEMO", "D0002", "D0002", "demB"})
    {ga.qualifier, ga.qualifiers, ga.not?}.should eq({"", [] of String, false})
    ga.db_reference.should eq(["DEMO_REF:0002", "PMID:99900009"])
    {ga.evidence, ga.with, ga.aspect}.should eq({"ISS", [] of String, "C"})
    {ga.db_object_name, ga.db_object_synonym, ga.db_object_type}.should eq({"demonstrase", ["demB1", "DMO_0043"], "gene"})
    {ga.taxon, ga.date, ga.assigned_by}.should eq({"taxon:999001", "20261020", "DEMO"})
    {ga.annotation_extension, ga.gene_product_form_id}.should eq({nil, nil})
  end

  it "gives the GO ID with or without its prefix" do
    {ga.goid, ga.goid(true), ga.go_id}.should eq({"0099003", "GO:0099003", "GO:0099003"})
  end

  it "writes the line back without empty GAF 2 columns" do
    ga.to_s.should eq(LINE.rchop("\t\t"))
  end

  it "parses every annotation of a file, skipping ! lines" do
    text = File.read(fixture_path("go", "demo.gaf"))
    Bio::GO::GeneAssociation.parser(text).map(&.db_object_symbol).should eq(["demA", "demA", "demB"])
    symbols = [] of String
    Bio::GO::GeneAssociation.parser(text) { |entry| symbols << entry.go_id }
    symbols.should eq(["GO:0099001", "GO:0099002", "GO:0099003"])
  end

  it "streams a GAF 2.2 file and reads its version and extra columns" do
    Bio::GO::GeneAssociation::Reader.open(fixture_path("go", "demo.gaf")) do |reader|
      entries = reader.to_a
      reader.version.should eq("2.2")
      negated = entries[1]
      {negated.qualifiers, negated.not?, negated.with}.should eq({["NOT", "involved_in"], true, ["DEMO:D0002", "DEMO:D0003"]})
      {negated.taxon, negated.annotation_extension, negated.gene_product_form_id}.should eq(
        {"taxon:999001|taxon:999002", "part_of(GO:0099003)", "DEMO:D0001-1"})
      negated.to_s.split('\t').size.should eq(17)
      entries[2].to_s.split('\t').size.should eq(15)
    end
  end

  it "raises with the line on a short line or a bad GO ID" do
    io = IO::Memory.new("!gaf-version: 2.2\nDEMO\tD1\tx\n")
    error = expect_raises(Bio::ParseError, /Expected 15 or 17 tab-separated columns, found 3/) do
      Bio::GO::GeneAssociation::Reader.new(io).to_a
    end
    {error.format, error.line_number, error.entry_id}.should eq({"GAF", 2_i64, "D1"})
    error = expect_raises(Bio::ParseError, /not a GO ID: "0099003"/) do
      Bio::GO::GeneAssociation.new(LINE.sub("GO:0099003", "0099003"))
    end
    error.entry_id.should eq("D0002")
  end
end
