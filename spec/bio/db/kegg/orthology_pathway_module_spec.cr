require "./kegg_spec_helper"

# BioRuby's TestKeggOrthology, TestKeggPathway_* / TestBioKEGGPATHWAY_*, and
# TestKeggModule cases on original entries.
describe Bio::KEGG::ORTHOLOGY do
  ko = Bio::KEGG::ORTHOLOGY.new(kegg_fixture("K99001.orthology"))

  it "reads names, definition, and classes" do
    {ko.entry_id, ko.name, ko.names}.should eq({"K99001", "DEMA, demA", ["DEMA", "demA"]})
    ko.definition.should eq("demo synthase / demo isomerase [EC:9.1.1.1 9.2.2.2]")
    ko.keggclasses.should eq(["Metabolism; Demo Metabolism; Demo metabolism",
                              "Metabolism; Cofactors; Biosynthesis of demo cofactors"])
    ko.pathways_in_keggclass.should eq(["ko99001", "ko99002"])
  end

  it "reads pathways, modules, links, and genes" do
    ko.pathways.should eq({"ko99001" => "Demo metabolism", "ko99002" => "Biosynthesis of demo cofactors"})
    ko.modules_as_strings.should eq(["M99001  Demo pathway, demo acid => demonstrate"])
    ko.modules.should eq({"M99001" => "Demo pathway, demo acid => demonstrate"})
    ko.modules_as_hash.should eq(ko.modules)
    ko.dblinks_as_strings.should eq(["RN: R99001 R99002", "COG: COG9999", "GO: 0099001 0099002"])
    ko.dblinks.should eq({"RN" => ["R99001", "R99002"], "COG" => ["COG9999"], "GO" => ["0099001", "0099002"]})
    ko.genes_as_strings.size.should eq(3)
    ko.genes.should eq({"dmo" => ["dmo0042"], "xyz" => ["xyz_100", "xyz_101"], "abc" => ["abc:A1"]})
  end

  it "reads references, including the UI form and one without a PMID" do
    first, second = ko.references
    {first.pubmed, first.authors.to_a, first.journal, first.volume, first.pages, first.year}.should eq(
      {"99900005", ["Doe J", "Roe R", "Poe P", "Moe M."], "Demo J", "3(2)", "10-20", 2003})
    {second.pubmed, second.journal, second.volume, second.pages, second.year, second.medline}.should eq(
      {nil, "Demo Notes", "5", "1-2", 1999, "99990003"})
  end
end

describe Bio::KEGG::PATHWAY do
  map = Bio::KEGG::PATHWAY.new(kegg_fixture("map99001.pathway"))
  organism_map = Bio::KEGG::PATHWAY.new(kegg_fixture("dmo99001.pathway"))

  it "reads a reference map" do
    {map.entry_id, map.name, map.keggclass}.should eq({"map99001", "Demo metabolism", "Metabolism; Demo Metabolism"})
    map.description.should eq("Demo acid is turned into demonstrate in two steps, as shown on this invented map.")
    map.definition.should eq(map.description)
    map.pathways.should eq({"map99001" => "Demo metabolism"})
    map.modules.should eq({"M99001" => "Demo pathway, demo acid => demonstrate", "M99002" => "Demo shunt"})
    map.diseases.should eq({"H99001" => "Demo deficiency", "H99002" => "Demo overload"})
    map.dblinks.should eq({"GO" => ["0099001"]})
    map.orthologs.should eq({"K99001" => "demo synthase [EC:9.1.1.1]"})
    map.enzymes.should eq(["9.1.1.1     9.2.2.2"])
    map.reactions.should eq({"R99001" => "Demo acid => 2-Demonstrate"})
    map.compounds.should eq({"C99001" => "Demo acid", "C99002" => "2-Demonstrate"})
    map.rel_pathways.should eq({"map99002" => "Biosynthesis of demo cofactors", "map99003" => "Demo resistance"})
    map.ko_pathway.should eq("ko99001")
    map.references.map(&.title).should eq(["The demo map."])
    {map.organism, map.genes.empty?}.should eq({nil, true})
  end

  it "reads an organism's map" do
    organism_map.organism.should eq("Demonstratia demonstrans D1 [GN:dmo]")
    organism_map.genes_as_strings.size.should eq(2)
    organism_map.genes.should eq({"dmo0042" => "demA, dmoA; demo synthase [KO:K99001] [EC:9.1.1.1]",
                                  "dmo0043" => "demB; demonstrase [KO:K99002]"})
    {organism_map.description, organism_map.diseases.empty?, organism_map.references.empty?}.should eq({nil, true, true})
  end
end

describe Bio::KEGG::MODULE do
  mod = Bio::KEGG::MODULE.new(kegg_fixture("M99001.module"))

  it "reads each field" do
    {mod.entry_id, mod.name}.should eq({"M99001", "Demo pathway, demo acid => demonstrate"})
    mod.definition.should eq("K99001 (K99002,K99003) K99004+K99005-K99006")
    mod.keggclass.should eq("Metabolism; Central metabolism; Demo metabolism")
    mod.pathways.should eq({"ko99001(K99001+K99002+K99003)" => "Demo metabolism"})
    mod.orthologs_as_strings[1].should eq("K99002,K99003  demonstrase [EC:9.1.1.2] [RN:R99002]")
    mod.orthologs.keys.should eq(["K99001", "K99002,K99003", "K99004+K99005-K99006"])
    mod.orthologs_as_array.should eq(["K99001", "K99002", "K99003", "K99004", "K99005", "K99006"])
    mod.reactions.should eq({"R99001" => "C99001 -> C99002", "R99002,R99003" => "C99002 -> C99003"})
    mod.compounds_as_hash.size.should eq(3)
    mod.compounds["C99003"].should eq("Demonstrate phosphate")
  end
end
