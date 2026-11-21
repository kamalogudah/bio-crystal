require "./kegg_spec_helper"

# BioRuby's TestBioKEGGGENOME_T00005 and _T00070 cases, on one original
# genome with two chromosomes and a plasmid.
describe Bio::KEGG::GENOME do
  genome = Bio::KEGG::GENOME.new(kegg_fixture("T99001.genome"))

  it "reads the identifiers and names" do
    {genome.entry_id, genome.name}.should eq({"T99001", "dmo, D.demonstrans, DEMO1, 999001"})
    {genome.definition, genome.organism}.should eq({"Demonstratia demonstrans D1", "Demonstratia demonstrans D1"})
  end

  it "reads the taxonomy" do
    genome.taxonomy.should eq({"taxid"   => "TAX:999001",
                               "lineage" => "Bacteria; Demonstrobacteria; Demonstrales; Demonstraceae; Demonstratia"})
    genome.taxid.should eq("TAX:999001")
    genome.lineage.should eq(genome.taxonomy["lineage"])
  end

  it "reads the sources, disease, and comment" do
    genome.data_source.should eq("RefSeq")
    genome.original_db.should eq("Demo Genome Center Example Sequencing Institute")
    genome.original_databases.should eq(["Demo Genome Center", "Example Sequencing Institute"])
    genome.disease.should eq("Demo leaf spot in plants")
    genome.comment.should eq("Type strain of the genus, isolated from soil in 2001")
  end

  it "reads chromosomes and plasmids" do
    genome.chromosomes.should eq([
      {"CHROMOSOME" => "Circular", "SEQUENCE" => "RS:NC_999001", "LENGTH" => "3100200"},
      {"CHROMOSOME" => "II (linear chromosome)", "SEQUENCE" => "RS:NC_999002", "LENGTH" => "1200300"},
    ])
    genome.plasmids.should eq([{"PLASMID" => "pDem1; Circular", "SEQUENCE" => "RS:NC_999003", "LENGTH" => "250400"}])
    genome.tags.should contain("PLASMID")
  end

  it "reads the statistics" do
    genome.statistics.should eq({"num_nuc" => 4550900_i64, "num_gene" => 4321_i64, "num_rna" => 65_i64})
    {genome.nalen, genome.length, genome.num_gene, genome.num_rna}.should eq({4550900, 4550900, 4321, 65})
  end

  it "reads references" do
    first, second = genome.references
    first.should eq(Bio::Reference.new(authors: ["Doe J", "Roe R", "Poe P."],
      title: "The genome of Demonstratia demonstrans, a model for demonstrations.",
      journal: "J Demo Biol", volume: "12", pages: "345-56", year: 2005, pubmed: "99900001"))
    {second.pubmed, second.comments.to_a, second.authors.to_a}.should eq({"99900002", ["(supplement)"], ["Smith A", "Jones B"]})
    {second.journal, second.year, second.volume}.should eq({"Demo Lett", 2006, nil})
  end

  it "gives nil and empty values for a bare entry" do
    bare = Bio::KEGG::GENOME.new("ENTRY       T1    Complete  Genome\n")
    {bare.taxid, bare.lineage, bare.nalen, bare.num_rna}.should eq({nil, nil, nil, nil})
    bare.taxonomy.should be_empty
    bare.statistics.should be_empty
    bare.chromosomes.should be_empty
  end
end
