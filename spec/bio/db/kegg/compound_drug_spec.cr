require "./kegg_spec_helper"

# BioRuby's TestKeggCompound and TestBioKeggDRUG cases on original entries.
describe Bio::KEGG::COMPOUND do
  compound = Bio::KEGG::COMPOUND.new(kegg_fixture("C99001.compound"))

  it "reads names, formula, mass, remark, and comment" do
    compound.entry_id.should eq("C99001")
    compound.names.should eq(["Demo acid", "2-Demonstrate", "DMA"])
    {compound.name, compound.definition}.should eq({"Demo acid", "Demo acid"})
    compound.formula.should eq("C4H7NO3")
    compound.mass.should eq(117.0426)
    compound.remark.should eq("Same as: D99001")
    compound.comment.should eq("An invented compound for parser tests.")
  end

  it "reads glycans, reactions, rpairs, pathways, and enzymes" do
    compound.glycans.should eq(["G99001"])
    compound.reactions.should eq(["R99001", "R99002", "R99003", "R99004"])
    compound.rpairs.should eq(["RP99001", "RP99002"])
    compound.pathways_as_strings.should eq(["map99001  Demo metabolism", "map99002  Biosynthesis of demo cofactors"])
    compound.pathways.should eq({"map99001" => "Demo metabolism", "map99002" => "Biosynthesis of demo cofactors"})
    compound.enzymes.should eq(["9.1.1.1", "9.2.2.2"])
  end

  it "reads links and the KCF structure" do
    compound.dblinks_as_strings.should eq(["CAS: 99-00-2", "PubChem: 99990001", "ChEBI: 99901 99902"])
    compound.dblinks.should eq({"CAS" => ["99-00-2"], "PubChem" => ["99990001"], "ChEBI" => ["99901", "99902"]})
    kcf = compound.kcf.to_s
    kcf.should start_with("ATOM        3\n            1   C1a C    10.0000  -10.0000\n")
    kcf.should end_with("BOND        2\n            1     1   2 2\n            2     1   3 1\n")
  end

  it "reads old-style enzymes with names, and newer EXACT_MASS" do
    Bio::KEGG::COMPOUND.new("ENZYME      1.4.1.2 (D)     1.4.1.3 (L)\n").enzymes.should eq(["1.4.1.2 (D)", "1.4.1.3 (L)"])
    Bio::KEGG::COMPOUND.new("EXACT_MASS  147.0532\n").mass.should eq(147.0532)
    bare = Bio::KEGG::COMPOUND.new("ENTRY       C1      Compound\n")
    {bare.mass, bare.kcf, bare.name}.should eq({nil, nil, nil})
    bare.enzymes.should be_empty
  end
end

describe Bio::KEGG::DRUG do
  drug = Bio::KEGG::DRUG.new(kegg_fixture("D99001.drug"))

  it "reads each field" do
    drug.entry_id.should eq("D99001")
    drug.names.should eq(["Demomycin (JP99/USP)", "DMM", "Demotab (TN)"])
    drug.name.should eq("Demomycin (JP99/USP)")
    {drug.formula, drug.mass, drug.activity}.should eq({"C10H12N2O4", 224.0797, "Antidemonstrative"})
    {drug.remark, drug.comment}.should eq({"Therapeutic category: 9999", "An invented drug for parser tests."})
    drug.pathways_as_strings.should eq(["map99003  Demo resistance"])
    drug.pathways.should eq({"map99003" => "Demo resistance"})
    drug.dblinks.should eq({"CAS" => ["99-00-3"], "PubChem" => ["99990002"]})
    drug.kcf.to_s.lines.size.should eq(5)
  end

  it "joins folded PRODUCTS lines without a space after a hyphen" do
    drug.products.should eq(["DEMOTAB (Example Pharma) 6D1A2C3E-0000-4000-8000-000000000001",
                             "DEMOMYCIN (Sample Labs) 6D1A2C3E-0000-4000-8000-000000000002"])
  end
end
