require "../../../spec_helper"

# Expected values are restated from the imported records themselves; no
# BioRuby test source is copied. See LICENSES/coverage.md.

private def old_layout : Bio::EMBL
  Bio::EMBL.new(File.read(fixture_path("embl", "AB090716.embl")))
end

private def rel89 : Bio::EMBL
  Bio::EMBL.new(File.read(fixture_path("embl", "AB090716.embl.rel89")))
end

private DEFINITION = "Haplochromis sp. 'muzu, rukwa' LWS gene for long wavelength-sensitive opsin, " \
                     "partial cds, specimen_voucher:specimen No. HT-9361."

private SEQ = "gttctggcctcatggactgaagacttcctgtggacctgatgtgttcagtggaagtgaagaccctggagtacagtcctacatgattgttct" \
              "catgattacttgctgtttcatccccctggctatcatcatcctgtgctaccttgctgtgtggatggccatccgtgct"

private CLASSIFICATION = ["Eukaryota", "Metazoa", "Chordata", "Craniata", "Vertebrata", "Euteleostomi",
                          "Actinopterygii", "Neopterygii", "Teleostei", "Euteleostei", "Neoteleostei",
                          "Acanthomorpha", "Acanthopterygii", "Percomorpha", "Perciformes", "Labroidei",
                          "Cichlidae", "African cichlids", "Pseudocrenilabrinae", "Haplochromini", "Haplochromis"]

# A minimal current-layout entry around *body*.
private def entry(body : String) : Bio::EMBL
  Bio::EMBL.new("ID   AB123456; SV 1; linear; genomic DNA; STD; PRO; 4 BP.\nXX\nAC   AB123456;\nXX\n#{body}" \
                "SQ   Sequence 4 BP; 1 A; 1 C; 1 G; 1 T; 0 other;\n" \
                "     acgt                                                               4\n//\n")
end

describe Bio::EMBL do
  describe "BioRuby test_embl.rb (layout before release 87)" do
    it "reads the ID line" do
      id = old_layout.id_line
      id.entry_id.should eq("AB090716")
      id.data_class.should eq("standard")
      id.molecule_type.should eq("genomic DNA")
      id.division.should eq("VRT")
      id.length.should eq(166)
      id.sequence_version.should be_nil
    end

    it "reads the entry name, molecule, division, and length through their aliases" do
      embl = old_layout
      {embl.entry, embl.entry_name, embl.entry_id}.should eq({"AB090716", "AB090716", "AB090716"})
      {embl.molecule, embl.molecule_type}.should eq({"genomic DNA", "genomic DNA"})
      embl.division.should eq("VRT")
      {embl.sequence_length, embl.seqlen}.should eq({166, 166})
    end

    it "reads AC and the separate SV line" do
      embl = old_layout
      embl.ac.to_a.should eq(["AB090716"])
      embl.accessions.to_a.should eq(["AB090716"])
      embl.accession.should eq("AB090716")
      embl.sv.should eq("AB090716.1")
      embl.version.should eq(1)
    end

    it "reads the DT lines" do
      embl = old_layout
      embl.dt["created"].should eq("25-OCT-2002 (Rel. 73, Created)")
      embl.dt["updated"].should eq("29-NOV-2002 (Rel. 73, Last updated, Version 2)")
    end

    it "reads DE, KW, OS, OC, OG, and CC" do
      embl = old_layout
      embl.de.should eq(DEFINITION)
      embl.description.should eq(DEFINITION)
      embl.kw.should be_empty
      embl.keywords.should be_empty
      embl.os.should eq(Bio::EMBLDB::Common::Organism.new("Haplochromis sp. 'muzu, rukwa'", Slice(String).empty))
      embl.oc.first.should eq("Eukaryota")
      embl.organelle.should be_nil
      embl.cc.should be_nil
    end

    it "reads references, DR, FH, and the feature table" do
      embl = old_layout
      embl.references.size.should eq(2)
      embl.dr.should be_empty
      embl.fh.should eq("Key Location/Qualifiers")
      embl.features.map(&.feature).to_a.should eq(["source", "CDS", "exon"])
      embl.features[1].feature.should eq("CDS")
      cds = [] of String
      embl.each_cds { |feature| cds << feature.feature }
      cds.should eq(["CDS"])
      genes = 0
      embl.each_gene { genes += 1 }
      genes.should eq(0)
    end

    it "reads the SQ counts and the sequence" do
      embl = old_layout
      embl.sq.should eq({"ntlen" => 166, "a" => 29, "c" => 42, "g" => 41, "t" => 54, "other" => 0})
      embl.sq["a"].should eq(29)
      embl.seq.should eq(SEQ)
      embl.naseq.to_s.should eq(SEQ)
      embl.ntseq.to_s.should eq(SEQ)
    end
  end

  describe "BioRuby test_embl_rel89.rb (current layout)" do
    it "reads the seven-field ID line" do
      id = rel89.id_line
      id.should eq(Bio::EMBL::IdLine.new("AB090716", sequence_version: 1, circular: "linear",
        molecule_type: "genomic DNA", data_class: "STD", division: "VRT", length: 166))
    end

    it "reads SV from the ID line, and the updated DT line" do
      embl = rel89
      embl.sv.should eq("AB090716.1")
      embl.version.should eq(1)
      embl.dt["updated"].should eq("14-NOV-2006 (Rel. 89, Last updated, Version 3)")
    end

    it "reads every other field as the earlier layout does" do
      embl = rel89
      embl.definition.should eq(DEFINITION)
      embl.keywords.should be_empty
      embl.os.should eq(Bio::EMBLDB::Common::Organism.new("Haplochromis sp. 'muzu, rukwa'", Slice(String).empty))
      embl.oc.first.should eq("Eukaryota")
      embl.references.size.should eq(2)
      embl.dr.should be_empty
      embl.features[1].feature.should eq("CDS")
      embl.comment.should be_nil
      embl.sq["a"].should eq(29)
      embl.seq.should eq(SEQ)
    end
  end

  describe "BioRuby test_embl_new_part.rb" do
    it "reads PR project identifiers" do
      embl = entry("PR   Project:PRJEB1159;\nXX\n")
      embl.pr.should eq(["PRJEB1159"])
      embl.project.should eq(["PRJEB1159"])
      entry("").pr.should be_empty
    end

    it "reads CO and leaves the sequence empty" do
      embl = Bio::EMBL.new("ID   AB123456; SV 1; linear; genomic DNA; CON; PRO; 3100 BP.\nXX\nAC   AB123456;\nXX\n" \
                           "CO   join(BX000000.1:1..1000,gap(100),BX000001.1:1..2000)\n//\n")
      embl.co.should eq("join(BX000000.1:1..1000,gap(100),BX000001.1:1..2000)")
      embl.contig.should eq(embl.co)
      embl.seq.should eq("")
      entry("").co.should be_nil
    end

    it "adds RG consortia after the RA authors" do
      embl = entry("RN   [1]\nRA   Doe J., Roe R.;\nRG   Example Genome Consortium\nRT   ;\n" \
                   "RL   Submitted (01-JAN-2020) to the INSDC.\nXX\n" \
                   "RN   [2]\nRG   Example Genome Consortium\nRT   ;\nRL   Submitted (01-JAN-2020) to the INSDC.\nXX\n")
      embl.references[0].authors.to_a.should eq(["Doe, J.", "Roe, R.", "Example Genome Consortium"])
      embl.references[1].authors.to_a.should eq(["Example Genome Consortium"])
    end
  end

  describe "BioRuby test_common.rb" do
    it "reads AC and the other common lines of any EMBL-style entry" do
      embl = entry("DE   Dummy data for Bio::EMBL::Common APIs.\nXX\nAC   A12345; B23456;\nXX\n")
      embl.ac.to_a.should eq(["AB123456", "A12345", "B23456"])
      embl.definition.should eq("Dummy data for Bio::EMBL::Common APIs.")
    end
  end

  describe "BioRuby test_embl_to_bioseq.rb" do
    it "converts every field" do
      seq = rel89.to_biosequence
      seq.entry_id.should eq("AB090716")
      seq.primary_accession.should eq("AB090716")
      seq.secondary_accessions.should be_empty
      seq.molecule_type.should eq("genomic DNA")
      seq.definition.should eq(DEFINITION)
      seq.topology.should eq(Bio::Topology::Linear)
      seq.date_created.should eq("25-OCT-2002")
      seq.date_modified.should eq("14-NOV-2006")
      seq.release_created.should eq("73")
      seq.release_modified.should eq("89")
      seq.entry_version.should eq(3)
      seq.division.should eq("VRT")
      seq.data_class.should eq("STD")
      seq.sequence_version.should eq(1)
      seq.keywords.should be_empty
      seq.species.should eq("Haplochromis sp. 'muzu, rukwa'")
      seq.classification.to_a.should eq(CLASSIFICATION)
      seq.id_namespace.should eq("EMBL")
      seq.seq.should eq(SEQ)
      seq.references.size.should eq(2)
      seq.features.size.should eq(3)
    end

    it "reads both references in full" do
      first, second = rel89.references.to_a
      first.should eq(Bio::Reference.new(authors: ["Terai, Y.", "Mayer, W.E.", "Klein, J.", "Tichy, H.", "Okada, N."],
        journal: "Submitted (26-AUG-2002) to the EMBL/GenBank/DDBJ databases. Yohey Terai, Tokyo Institute " \
                 "of Technology, Graduate School of Bioscience and Biotechnology; 4259 Nagatsuta-cho, Midori-ku, " \
                 "Yokohama, Kanagawa 226-8501, Japan (E-mail:yterai@bio.titech.ac.jp, Tel:81-45-924-5744, " \
                 "Fax:81-45-924-5835)",
        embl_gb_record_number: 1, sequence_position: "1-166"))
      second.should eq(Bio::Reference.new(authors: first.authors,
        title: "The effect of selection on a long wavelength-sensitive (LWS) opsin gene of Lake Victoria cichlid fishes",
        journal: "Proc. Natl. Acad. Sci. U.S.A.", volume: "99", issue: "24", pages: "15501-15506", year: 2002,
        doi: "10.1073/pnas.232561099", pubmed: "12438648", embl_gb_record_number: 2))
    end

    it "reads the feature table" do
      source, cds, exon = rel89.features.to_a
      source.position.should eq("1..166")
      source["db_xref"].should eq("taxon:205497")
      cds.position.should eq("<1..>166")
      cds.qualifiers.map(&.qualifier).to_a.should eq(%w[codon_start gene product db_xref protein_id translation])
      cds["codon_start"].should eq("2")
      cds.qualifiers[0].quoted?.should be_false
      cds["translation"].should eq("FWPHGLKTSCGPDVFSGSEDPGVQSYMIVLMITCCFIPLAIIILCYLAVWMAIRA")
      exon["number"].should eq("4")
    end

    it "translates the CDS to its /translation" do
      seq = rel89.to_biosequence
      cds = seq.features[1]
      protein = seq.splice(cds).seq[1..]
      Bio::Sequence::NA.new(protein[0, protein.size - protein.size % 3]).translate.to_s
        .should eq(cds["translation"])
    end

    it "keeps every field through output(:embl) and back" do
      seq = rel89.to_biosequence
      again = Bio::EMBL.new(seq.output(:embl)).to_biosequence
      again.should eq(seq)
    end
  end
end
