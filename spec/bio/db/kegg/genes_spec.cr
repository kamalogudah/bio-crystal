require "./kegg_spec_helper"

describe Bio::KEGG::GENES do
  describe "BioRuby's TestKeggGenesStructure and TestKeggGenesDblinks cases" do
    it "reads the PDB IDs of a STRUCTURE line" do
      entry = Bio::KEGG::GENES.new("STRUCTURE   PDB: 9ZZA 9ZZB 9ZZC\n")
      entry.get("STRUCTURE").should eq("STRUCTURE   PDB: 9ZZA 9ZZB 9ZZC\n")
      entry.structure.should eq(["9ZZA", "9ZZB", "9ZZC"])
      entry.structures.should eq(entry.structure)
    end

    it "reads DBLINKS as a hash" do
      entry = Bio::KEGG::GENES.new("DBLINKS     TIGR: Dm3g00001\n            NCBI-GI: 99990001  99990002\n")
      entry.get("DBLINKS").should eq("DBLINKS     TIGR: Dm3g00001\n            NCBI-GI: 99990001  99990002\n")
      entry.dblinks["TIGR"].should eq(["Dm3g00001"])
      entry.dblinks["NCBI-GI"].should eq(["99990001", "99990002"])
    end
  end

  describe "BioRuby's TestBioKEGGGENES_b0529 cases" do
    gene = Bio::KEGG::GENES.new(kegg_fixture("dmo0042.gene"))

    it "reads ENTRY" do
      gene.entry_hash.should eq({"id" => "dmo0042", "division" => "CDS", "organism" => "T99001"})
      {gene.entry_id, gene.division, gene.organism}.should eq({"dmo0042", "CDS", "T99001"})
    end

    it "reads names and the definition" do
      gene.name.should eq("demA, dmoA, DMO_0042")
      gene.names_as_array.should eq(["demA", "dmoA", "DMO_0042"])
      gene.names.should eq(gene.names_as_array)
      gene.genes.should eq(gene.names_as_array)
      gene.gene.should eq("demA")
      gene.definition.should eq("bifunctional demo synthase/demo isomerase [EC:9.1.1.1 9.2.2.2]")
      gene.eclinks.should eq(["9.1.1.1", "9.2.2.2"])
    end

    it "reads orthologs, pathways, and classes" do
      gene.orthologs_as_strings.should eq(["K99001  demo synthase / demo isomerase [EC:9.1.1.1 9.2.2.2]"])
      gene.orthologs_as_hash.should eq({"K99001" => "demo synthase / demo isomerase [EC:9.1.1.1 9.2.2.2]"})
      gene.orthologs.should eq(gene.orthologs_as_hash)
      gene.pathways_as_strings.should eq(["dmo99001  Demo metabolism", "dmo99002  Biosynthesis of demo cofactors"])
      gene.pathways.should eq({"dmo99001" => "Demo metabolism", "dmo99002" => "Biosynthesis of demo cofactors"})
      gene.pathway.should eq("dmo99001 Demo metabolism dmo99002 Biosynthesis of demo cofactors")
      gene.keggclass.should eq("Metabolism; Demo Metabolism; Demo metabolism [PATH:dmo99001] Metabolism; " \
                               "Cofactors; Biosynthesis of demo cofactors [PATH:dmo99002]")
      gene.keggclasses.should eq(["Metabolism; Demo Metabolism; Demo metabolism",
                                  "Metabolism; Cofactors; Biosynthesis of demo cofactors"])
      gene.diseases.should eq({"H99001" => "Demo deficiency"})
    end

    it "reads the position" do
      gene.position.should eq("2:complement(1201..1503)")
      gene.chromosome.should eq("2")
      gene.gbposition.should eq("complement(1201..1503)")
      gene.locations.should eq(Bio::Locations.parse("complement(1201..1503)"))
    end

    it "reads motifs, links, and structures" do
      gene.motifs_as_strings.should eq(["Pfam: Demo_N Demo_C", "PROSITE: DEMO_1"])
      expected = {"Pfam" => ["Demo_N", "Demo_C"], "PROSITE" => ["DEMO_1"]}
      {gene.motifs_as_hash, gene.motifs, gene.motif}.should eq({expected, expected, expected})
      gene.dblinks_as_strings.should eq(["NCBI-GeneID: 9990042", "UniProt: Q9DEM0 Q9DEM1"])
      gene.dblinks.should eq({"NCBI-GeneID" => ["9990042"], "UniProt" => ["Q9DEM0", "Q9DEM1"]})
      gene.structure.should eq(["9ZZA", "9ZZB", "9ZZC"])
    end

    it "reads codon usage in tcag order" do
      gene.cu_list.should eq((0..63).to_a)
      gene.codon_usage.size.should eq(64)
      {gene.codon_usage["ttt"], gene.codon_usage["ttc"], gene.codon_usage["tct"], gene.codon_usage["ggg"]}.should eq({0, 1, 4, 63})
      gene.codon_usage("GCA").should eq(gene.codon_usage["gca"])
    end

    it "reads the sequences" do
      gene.aaseq.should eq(Bio::Sequence::AA.new("MSTNPKPQRKTKRNTNRRPQDV"))
      gene.aalen.should eq(22)
      gene.ntseq.seq.should eq("atgagcacgaatcctaaacctcaaagaaaaaccaaacgtaacaccaaccgtcgcccacaggacgtctaa")
      {gene.ntlen, gene.nalen, gene.naseq}.should eq({69, 69, gene.ntseq})
    end

    it "reads PATHWAY as one line before or after its lines" do
      fresh = Bio::KEGG::GENES.new(kegg_fixture("dmo0042.gene"))
      fresh.pathway.should eq(gene.pathway)
      fresh.pathways_as_strings.size.should eq(2)
      fresh.pathway.should eq(gene.pathway)
    end
  end

  describe "edge cases" do
    it "gives no chromosome for a plain range, and the whole position without one" do
      Bio::KEGG::GENES.new("POSITION    1..9\n").chromosome.should be_nil
      Bio::KEGG::GENES.new("POSITION    MT\n").chromosome.should eq("MT")
      Bio::KEGG::GENES.new("ENTRY       x  CDS  O\n").position.should be_nil
    end

    it "reads EC numbers in round brackets" do
      Bio::KEGG::GENES.new("DEFINITION  demo (EC:1.2.3.4 5.6.7.8)\n").eclinks.should eq(["1.2.3.4", "5.6.7.8"])
      Bio::KEGG::GENES.new("DEFINITION  demo\n").eclinks.should be_empty
    end

    it "gives nil lengths and empty codon usage when absent" do
      gene = Bio::KEGG::GENES.new("ENTRY       x  CDS  O\n")
      {gene.aalen, gene.ntlen}.should eq({nil, nil})
      gene.codon_usage.should be_empty
      gene.aaseq.seq.should eq("")
    end

    it "converts to a Bio::Sequence with the nucleotides, or the residues" do
      seq = Bio::KEGG::GENES.new(kegg_fixture("dmo0042.gene")).to_biosequence
      {seq.seq.size, seq.entry_id, seq.molecule_type}.should eq({69, "dmo0042", "DNA"})
      seq.dblinks.map { |link| {link.database, link.id} }.should contain({"UniProt", "Q9DEM1"})
      protein = Bio::KEGG::GENES.new("ENTRY       x  CDS  O\nAASEQ       3\n            MKV\n").to_biosequence
      {protein.seq, protein.molecule_type}.should eq({"MKV", "protein"})
    end
  end
end
