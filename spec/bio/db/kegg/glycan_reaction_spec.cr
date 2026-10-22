require "./kegg_spec_helper"

# BioRuby's TestBioKeggGLYCAN, TestBioKeggGLYCAN_G01366, and TestKeggReaction
# cases on original entries.
describe Bio::KEGG::GLYCAN do
  glycan = Bio::KEGG::GLYCAN.new(kegg_fixture("G99001.glycan"))

  it "reads each field" do
    {glycan.entry_id, glycan.name}.should eq({"G99001", "Demo-glycan"})
    glycan.composition.should eq({"Gal" => 2, "GlcNAc" => 3, "Man" => 1})
    glycan.mass.should eq(1112.4)
    glycan.keggclass.should eq("Glycoprotein; N-Glycan")
    glycan.compounds.should eq(["C99001"])
    glycan.reactions.should eq(["R99006", "R99007"])
    glycan.pathways.should eq({"map99004" => "Demo glycan biosynthesis"})
    glycan.enzymes.should eq(["2.4.1.999 (DMOT1)", "3.2.1.999 (DMOG1)"])
    glycan.orthologs_as_strings.should eq(["K99003  demo glycosyltransferase"])
    glycan.orthologs.should eq({"K99003" => "demo glycosyltransferase"})
    {glycan.comment, glycan.remark}.should eq({"An invented glycan for parser tests.", "Same as: C99001"})
    glycan.dblinks.should eq({"CCSD" => ["99901", "99902"], "GlycomeDB" => ["9991"]})
    glycan.kcf.to_s.should start_with("NODE        2\n")
  end

  it "joins each reference into one line" do
    glycan.references.should eq([
      "1  [PMID:99900003] Doe J, Roe R. Demonstration glycans. J Demo Glyc 1:2-3 (2004)",
      "2  [PMID:99900004] Poe P. More demonstration glycans.",
    ])
  end

  it "gives empty values for an entry with few fields" do
    bare = Bio::KEGG::GLYCAN.new(kegg_fixture("G99002.glycan"))
    {bare.name, bare.comment, bare.remark}.should eq({nil, nil, nil})
    bare.composition.should eq({"Glc" => 1, "Ido" => 1})
    bare.mass.should eq(360.3)
    {bare.compounds, bare.reactions, bare.enzymes, bare.references}.each(&.should(be_empty))
    {bare.pathways.empty?, bare.orthologs.empty?}.should eq({true, true})
    bare.dblinks.should eq({"JCGGDB" => ["JCGG-STR999999"]})
    bare.kcf.should eq("NODE        1\n            1   Glc     0     0\n")
  end
end

describe Bio::KEGG::REACTION do
  reaction = Bio::KEGG::REACTION.new(kegg_fixture("R99001.reaction"))

  it "reads each field" do
    reaction.entry_id.should eq("R99001")
    reaction.name.should eq("demo:NAD+ oxidoreductase; demo dehydrogenase")
    reaction.definition.should eq("Demo acid + NAD+ <=> 2-Demonstrate + NADH + H+")
    reaction.equation.should eq("C99001 + C00003 <=> C99002 + C00004 + C00080")
    reaction.enzymes.should eq(["9.1.1.1", "9.2.2.2"])
    reaction.pathways.should eq({"rn99001" => "Demo metabolism"})
    reaction.orthologs_as_strings.should eq(["KO: K99001  demo synthase / demo isomerase [EC:9.1.1.1 9.2.2.2]",
                                             "KO: K99002  demonstrase [EC:9.1.1.1]"])
    reaction.orthologs.should eq({"K99001" => "demo synthase / demo isomerase [EC:9.1.1.1 9.2.2.2]",
                                  "K99002" => "demonstrase [EC:9.1.1.1]"})
  end

  it "reads reactant pairs" do
    reaction.rpairs_as_strings.first.should eq("RP: RP99001  C99001_C99002 main")
    reaction.rpairs.should eq({"RP99001" => {"C99001_C99002", "main"}, "RP99002" => {"C00003_C00004", "cofac"},
                               "RP99003" => {"C99001_C00080", "leave"}})
    reaction.rpairs_as_tokens.first(4).should eq(["RP:", "RP99001", "C99001_C99002", "main"])
    Bio::KEGG::REACTION.new("RPAIR       RP1  C1_C2\n").rpairs.should eq({"RP1" => {"C1_C2", nil}})
  end
end
