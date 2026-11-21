require "./kegg_spec_helper"

# BioRuby's TestKeggEnzyme cases on an original enzyme entry.
describe Bio::KEGG::ENZYME do
  enzyme = Bio::KEGG::ENZYME.new(kegg_fixture("ec9.1.1.1.enzyme"))

  it "reads ENTRY" do
    enzyme.entry.should eq("EC 9.1.1.1 Enzyme")
    enzyme.entry_id.should eq("9.1.1.1")
    enzyme.obsolete?.should be_false
    Bio::KEGG::ENZYME.new("ENTRY       EC 9.9.9.9      Obsolete  Enzyme\n").obsolete?.should be_true
  end

  it "reads names and classes" do
    enzyme.names.should eq(["demo synthase", "demonstrase", "DMO synthase"])
    {enzyme.name, enzyme.definition}.should eq({"demo synthase", "demo synthase"})
    enzyme.classes.should eq(["Demonstration enzymes;", "Acting on demo groups;", "With NAD+ as acceptor"])
    enzyme.sysname.should eq("demo:NAD+ oxidoreductase")
  end

  it "reads reactions" do
    enzyme.reaction.should eq("a demo + NAD+ = a demonstrate + NADH + H+ [RN:R99001]")
    enzyme.all_reac.should eq("R99001 > R99002 R99003; (other) R99004 R99005")
    enzyme.iubmb_reactions.should eq(["R99001 > R99002 R99003"])
    enzyme.kegg_reactions.should eq(["R99004 R99005"])
    Bio::KEGG::ENZYME.new("ALL_REAC    R1; R2\n").kegg_reactions.should be_empty
  end

  it "reads substrates, products, inhibitors, cofactors, and the comment" do
    enzyme.substrates.should eq(["demo [CPD:C99001]", "NAD+ [CPD:C00003]"])
    enzyme.products.should eq(["demonstrate [CPD:C99002]", "NADH [CPD:C00004]", "H+ [CPD:C00080]"])
    enzyme.inhibitors.should eq(["antidemo [CPD:C99003]"])
    enzyme.cofactors.should eq(["Zinc [CPD:C00038]"])
    enzyme.comment.should eq("An invented enzyme used to test the parser.")
  end

  it "reads pathways, orthologs, and genes" do
    enzyme.pathways_as_strings.should eq(["PATH: ec99001  Demo metabolism", "PATH: ec99002  Biosynthesis of demo cofactors"])
    enzyme.pathways.should eq({"ec99001" => "Demo metabolism", "ec99002" => "Biosynthesis of demo cofactors"})
    enzyme.orthologs_as_strings.should eq(["KO: K99001  demo synthase", "KO: K99002  demonstrase, long chain"])
    enzyme.orthologs.should eq({"K99001" => "demo synthase", "K99002" => "demonstrase, long chain"})
    enzyme.genes_as_strings.should eq(["DMO: dmo0042(demA) dmo0043", "XYZ: xyz_100(demA1) xyz_101"])
    enzyme.genes_as_hash.should eq({"dmo" => ["dmo0042", "dmo0043"], "xyz" => ["xyz_100", "xyz_101"]})
    enzyme.genes.should eq(enzyme.genes_as_hash)
  end

  it "reads diseases, motifs, structures, and links" do
    enzyme.diseases.should eq(["H99001  Demo deficiency"])
    enzyme.motifs.should eq(["PS: PS99001"])
    enzyme.structures.should eq(["9ZZA", "9ZZB", "9ZZC"])
    enzyme.dblinks_as_strings.should eq(["ExplorEnz - The Enzyme Database: 9.1.1.1",
                                         "IUBMB Enzyme Nomenclature: 9.1.1.1", "CAS: 99-00-1"])
    enzyme.dblinks.should eq({"ExplorEnz - The Enzyme Database" => ["9.1.1.1"],
                              "IUBMB Enzyme Nomenclature" => ["9.1.1.1"], "CAS" => ["99-00-1"]})
  end
end
