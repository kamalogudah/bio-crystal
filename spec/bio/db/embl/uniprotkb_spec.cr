require "log/spec"
require "../../../spec_helper"

# The P03589, P28907, and P49144 records are imported (CC BY 4.0); their
# expected values are restated from the records. The cases BioRuby reads
# from p53_human.uniprot, whose notice forbids modification, and its inline
# test texts are restated with original text. See LICENSES/coverage.md.

private def uniprot(name : String) : Bio::UniProtKB
  Bio::UniProtKB.new(File.read(fixture_path("uniprot", name)))
end

private def p03589 : Bio::UniProtKB
  uniprot("P03589.uniprot")
end

private def p28907 : Bio::UniProtKB
  uniprot("P28907.uniprot")
end

# An original entry in the layout before UniProtKB release 7.0 (old `ID`,
# `DT`, and `DE`), shaped like the entries BioRuby's test_uniprotkb.rb reads.
private OLD_LAYOUT = <<-TEXT
  ID   DEMO_HUMAN     STANDARD;      PRT;    12 AA.
  AC   Q00001; Q00002;
  AC   Q00003;
  DT   01-JAN-1990 (Rel. 13, Created)
  DT   01-JUN-1991 (Rel. 18, Last sequence update)
  DT   01-OCT-2005 (Rel. 48, Last annotation update)
  DE   Demonstration protein alpha (Demo synonym one) (Demo synonym two)
  DE   (Fragment) [Contains: Demo peptide].
  GN   Name=DEMO1; Synonyms=DM1, DMA;
  OS   Homo sapiens (Human).
  OG   Mitochondrion.
  OC   Eukaryota; Metazoa; Chordata; Craniata; Vertebrata; Euteleostomi;
  OC   Mammalia; Eutheria; Euarchontoglires; Primates; Haplorrhini;
  OC   Catarrhini; Hominidae; Homo.
  OX   NCBI_TaxID=9606;
  RN   [1]
  RP   NUCLEOTIDE SEQUENCE [MRNA], AND
  RP   VARIANT ALA-5.
  RX   MEDLINE=90000001; PubMed=1000001;
  RA   Doe J., Roe R.;
  RT   "A demonstration
  RT   protein.";
  RL   J. Demo 1:1-10(1990).
  RN   [2]
  RP   REVIEW.
  RG   The Demo Consortium;
  RL   Unpublished observations (JAN-1990).
  CC   -!- FUNCTION: Demonstrates the parser on a block that is long enough to
  CC       wrap onto a second line.
  CC   -!- SUBUNIT: Monomer.
  CC   -!- SUBUNIT: Also a dimer.
  CC   --------------------------------------------------------------------------
  CC   A notice that is not a topic.
  CC   --------------------------------------------------------------------------
  DR   EMBL; X00001; CAA00001.1; -; mRNA.
  DR   PDB; 1ABC; X-ray; A=1-12.
  KW   Demo; Test keyword.
  FT   CHAIN         1     12       Demonstration protein alpha.
  FT                                /FTId=PRO_0000000001.
  FT   VARIANT       5      5       G -> A (in dbSNP:rs1).
  FT   REGION       <1     >4       A region whose description is long enough
  FT                                to continue.
  SQ   SEQUENCE   12 AA;  1234 MW;  0123456789ABCDEF CRC64;
       MKVLAGGIVG LL
  //
  TEXT

private def demo(body : String) : Bio::UniProtKB
  Bio::UniProtKB.new("ID   ABC_DEFGH               Reviewed;         256 AA.\n#{body}")
end

describe Bio::UniProtKB do
  describe "BioRuby test_uniprotkb_P03589.rb" do
    it "reads the ID, AC, and DT lines" do
      entry = p03589
      entry.id_line.should eq(Bio::UniProtKB::IdLine.new("1A_AMVLE", "Reviewed", nil, 1126))
      {entry.entry, entry.entry_name, entry.entry_id}.should eq({"1A_AMVLE", "1A_AMVLE", "1A_AMVLE"})
      entry.molecule.should be_nil
      {entry.sequence_length, entry.aalen}.should eq({1126, 1126})
      entry.ac.to_a.should eq(["P03589"])
      entry.accession.should eq("P03589")
      entry.dt.should eq({"created"    => "21-JUL-1986, integrated into UniProtKB/Swiss-Prot.",
                          "sequence"   => "21-JUL-1986, sequence version 1.",
                          "annotation" => "22-FEB-2023, entry version 78."})
      {entry.date_created, entry.date_sequence, entry.date_modified}.should eq({"21-JUL-1986", "21-JUL-1986", "22-FEB-2023"})
      {entry.sequence_version, entry.entry_version}.should eq({1, 78})
    end

    it "reads DE names, sections, and the protein name" do
      entry = p03589
      entry.protein_name.should eq("Replication protein 1a")
      entry.synonyms.should be_empty
      entry.de.map { |name| {name.category, name.names.to_a, name.section} }.to_a.should eq([
        {"RecName", [{"Full", "Replication protein 1a"}], nil},
        {"RecName", [{"Full", "ATP-dependent helicase"}, {"EC", "3.6.4.-"}], "Includes"},
        {"RecName", [{"Full", "Methyltransferase"}, {"EC", "2.1.1.-"}], "Includes"},
      ])
    end

    it "reads GN, OS, OC, OX, and OH" do
      entry = p03589
      entry.gn.to_a.should eq([Bio::UniProtKB::Gene.new(nil, Slice(String).empty, Slice(String).empty, Bio.read_only(["ORF1a"]))])
      entry.gene_names.should eq([nil])
      entry.gene_name.should be_nil
      entry.os.should eq(Bio::EMBLDB::Common::Organism.new("Alfalfa mosaic virus", Bio.read_only(["strain 425 / isolate Leiden"])))
      entry.species.should eq("Alfalfa mosaic virus (strain 425 / isolate Leiden)")
      entry.oc.to_a.should eq(["Viruses", "Riboviria", "Orthornavirae", "Kitrinoviricota", "Alsuviricetes",
                               "Martellivirales", "Bromoviridae", "Alfamovirus"])
      entry.ox.should eq({"NCBI_TaxID" => ["12322"]})
      entry.oh.size.should eq(23)
      entry.oh.first.should eq(Bio::UniProtKB::Host.new("4045", "Apium graveolens (Celery)"))
      entry.oh[4].should eq(Bio::UniProtKB::Host.new("3827", "Cicer arietinum (Chickpea) (Garbanzo)"))
      entry.oh.last.should eq(Bio::UniProtKB::Host.new("3917", "Vigna unguiculata (Cowpea)"))
    end

    it "reads the reference" do
      p03589.references.to_a.should eq([Bio::Reference.new(
        authors: ["Cornelissen, B.J.C.", "Brederode, F.T.", "Moormann, R.J.M.", "Bol, J.F."],
        title: "Complete nucleotide sequence of alfalfa mosaic virus RNA 1.", journal: "Nucleic Acids Res.",
        volume: "11", pages: "1253-1265", year: 1983, pubmed: "6298738", doi: "10.1093/nar/11.5.1253",
        embl_gb_record_number: 1, sequence_position: "NUCLEOTIDE SEQUENCE [GENOMIC RNA]")])
    end

    it "reads CC topics without the copyright notice, and keeps it in the text" do
      entry = p03589
      entry.cc.keys.should eq(["FUNCTION", "SUBUNIT", "SUBCELLULAR LOCATION", "SIMILARITY"])
      entry.cc("SUBUNIT").should eq(["Interacts with RNA-directed RNA polymerase 2a. {ECO:0000250}."])
      entry.cc("DATABASE").should be_nil
      entry.comment.to_s.should contain("Distributed under the Creative Commons Attribution (CC BY 4.0) License")
    end

    it "reads DR, PE, and KW" do
      entry = p03589
      entry.dr.size.should eq(13)
      entry.dr["GO"].size.should eq(8)
      entry.dr["InterPro"].should eq([["IPR027351", "(+)RNA_virus_helicase_core_dom"],
                                      ["IPR002588", "Alphavirus-like_MT_dom"],
                                      ["IPR027417", "P-loop_NTPase"]])
      entry.dblinks.first.should eq(Bio::Sequence::DBLink.new("EMBL", "L00163", ["AAA46289.1", "-", "Genomic_RNA"]))
      entry.pe.should eq("3: Inferred from homology")
      entry.protein_existence.should eq(3)
      entry.kw.to_a.should eq(["ATP-binding", "Helicase", "Host endoplasmic reticulum", "Host membrane",
                               "Hydrolase", "Membrane", "Methyltransferase", "Nucleotide-binding",
                               "Reference proteome", "Transferase"])
    end

    it "reads the 2019_11 feature table" do
      features = p03589.features
      features.map(&.feature).to_a.should eq(%w[CHAIN DOMAIN DOMAIN DOMAIN REGION REGION BINDING])
      chain = features.first
      chain.position.should eq("1..1126")
      chain.qualifiers.map { |qualifier| {qualifier.qualifier, qualifier.value} }.to_a
        .should eq([{"note", "Replication protein 1a"}, {"id", "PRO_0000083254"}])
      features.last.qualifiers.map(&.qualifier).to_a.should eq(%w[ligand ligand_id evidence])
      features.last["evidence"].should eq("ECO:0000255")
    end

    it "reads SQ and the sequence" do
      entry = p03589
      {entry.sq_length, entry.molecular_weight, entry.crc64}.should eq({1126, 125828, "BF5A8019B47D4CBF"})
      entry.seq.size.should eq(1126)
      entry.seq.should start_with("MNADAQSTDASLSMREPLSHASIQEMLRRVVEKQAADDTTAIGKVFSEAGRAYAQDALPS")
      entry.seq.should end_with("VALSRHKKTFKYFTIAHDSDDVIYNACRDAGNTDDSILARSYNHNF")
      entry.aaseq.to_s.should eq(entry.seq)
    end
  end

  describe "BioRuby test_uniprotkb_P28907.rb" do
    it "reads the names, genes, and organism" do
      entry = p28907
      entry.ac.to_a.should eq(["P28907", "O00121", "O00122", "Q96HY4"])
      {entry.sequence_version, entry.entry_version}.should eq({2, 213})
      entry.protein_name.should eq("ADP-ribosyl cyclase/cyclic ADP-ribose hydrolase 1")
      entry.synonyms.should eq(["EC 3.2.2.6", "2'-phospho-ADP-ribosyl cyclase",
                                "2'-phospho-ADP-ribosyl cyclase/2'-phospho-cyclic-ADP-ribose transferase",
                                "EC 2.4.99.20", "2'-phospho-cyclic-ADP-ribose transferase", "ADP-ribosyl cyclase 1",
                                "ADPRC 1", "Cyclic ADP-ribose hydrolase 1", "cADPr hydrolase 1", "T10",
                                "CD_antigen=CD38"])
      entry.gene_names.should eq(["CD38"])
      entry.os.should eq(Bio::EMBLDB::Common::Organism.new("Homo sapiens", Bio.read_only(["Human"])))
      entry.ox.should eq({"NCBI_TaxID" => ["9606"]})
      entry.kw.to_a.should eq(["3D-structure", "Alternative splicing", "Diabetes mellitus", "Disulfide bond",
                               "Glycoprotein", "Hydrolase", "Membrane", "NAD", "NADP", "Receptor",
                               "Reference proteome", "Signal-anchor", "Transferase", "Transmembrane",
                               "Transmembrane helix"])
    end

    it "reads RC, RG, and the DR identifiers" do
      entry = p28907
      entry.references.size.should eq(14)
      entry.references[1].comments.to_a.should eq(["TISSUE=Esophageal carcinoma, and Pancreas;"])
      entry.references[2].authors.last.should eq("The MGC Project Team")
      entry.dr["Pfam"].should eq([["PF02267", "Rib_hydrolayse", "1"]])
      entry.dr["EMBL"].first.should eq(["M34461", "AAA68482.1", "-", "mRNA"])
    end

    it "reads the feature table and the sequence" do
      entry = p28907
      entry.features.size.should eq(59)
      topology = entry.features.select(&.feature.==("TOPO_DOM"))
      topology.first.position.should eq("1..21")
      topology.first.qualifiers.map { |qualifier| {qualifier.qualifier, qualifier.value} }.to_a
        .should eq([{"note", "Cytoplasmic"}, {"evidence", "ECO:0000255"}])
      {entry.sq_length, entry.molecular_weight, entry.crc64}.should eq({300, 34328, "47BBE38C3DE3E6AA"})
      entry.seq.size.should eq(300)
    end
  end

  describe "BioRuby test_uniprotkb_P49144.rb" do
    it "reads the names, CC topics, and features" do
      entry = uniprot("P49144.uniprot")
      entry.entry_id.should eq("5HT1B_RABIT")
      entry.protein_name.should eq("5-hydroxytryptamine receptor 1B")
      entry.synonyms.should eq(["5-HT-1B", "5-HT1B", "Serotonin 1D beta receptor", "5-HT-1D-beta",
                                "Serotonin receptor 1B"])
      entry.gene_name.should eq("HTR1B")
      entry.cc.keys.should eq(["FUNCTION", "SUBUNIT", "SUBCELLULAR LOCATION", "DOMAIN", "PTM", "MISCELLANEOUS",
                               "SIMILARITY"])
      entry.features.size.should eq(31)
      entry.seq.size.should eq(390)
      entry.protein_existence.should eq(2)
    end
  end

  describe "BioRuby test_uniprotkb.rb and test_uniprot.rb (old layout, restated)" do
    entry = Bio::UniProtKB.new(OLD_LAYOUT)

    it "reads the old ID and DT lines" do
      entry.id_line.should eq(Bio::UniProtKB::IdLine.new("DEMO_HUMAN", "STANDARD", "PRT", 12))
      entry.molecule_type.should eq("PRT")
      entry.dt["sequence"].should eq("01-JUN-1991 (Rel. 18, Last sequence update)")
      {entry.date_created, entry.release_created}.should eq({"01-JAN-1990", "13"})
      {entry.date_modified, entry.release_modified}.should eq({"01-OCT-2005", "48"})
      {entry.sequence_version, entry.entry_version}.should eq({nil, nil})
      entry.accessions.to_a.should eq(["Q00001", "Q00002", "Q00003"])
    end

    it "reads the old DE line" do
      entry.de.should be_empty
      entry.protein_name.should eq("Demonstration protein alpha (Fragment)")
      entry.synonyms.should eq(["Demo synonym one", "Demo synonym two"])
    end

    it "reads GN as UniProt.new(...).gene_name does" do
      Bio::UniProt.new(OLD_LAYOUT).gene_name.should eq("DEMO1")
      entry.gn.first.synonyms.to_a.should eq(["DM1", "DMA"])
    end

    it "reads OS, OG, and OC without their final periods" do
      entry.species.should eq("Homo sapiens (Human)")
      entry.organelle.should eq("Mitochondrion")
      entry.classification.last.should eq("Homo")
    end

    it "reads RP over two lines, RX with MEDLINE, a two-line RT, and RG alone" do
      first, second = entry.references.to_a
      first.sequence_position.should eq("NUCLEOTIDE SEQUENCE [MRNA], AND VARIANT ALA-5")
      {first.medline, first.pubmed}.should eq({"90000001", "1000001"})
      first.title.should eq("A demonstration protein.")
      {first.journal, first.volume, first.pages, first.year}.should eq({"J. Demo", "1", "1-10", 1990})
      second.authors.to_a.should eq(["The Demo Consortium"])
      second.journal.should eq("Unpublished observations (JAN-1990).")
    end

    it "reads repeated CC topics, joining wrapped lines" do
      entry.cc("FUNCTION").should eq(["Demonstrates the parser on a block that is long enough to wrap onto a second line."])
      entry.cc("SUBUNIT").should eq(["Monomer.", "Also a dimer."])
      entry.cc.keys.should eq(["FUNCTION", "SUBUNIT"])
    end

    it "reads DR with every field after the identifier, and KW" do
      entry.dr["PDB"].should eq([["1ABC", "X-ray", "A=1-12"]])
      entry.keywords.to_a.should eq(["Demo", "Test keyword"])
    end

    it "reads the old-layout feature table" do
      chain, variant, region = entry.features.to_a
      chain.position.should eq("1..12")
      chain["note"].should eq("Demonstration protein alpha.")
      chain["id"].should eq("PRO_0000000001")
      variant.position.should eq("5")
      variant["note"].should eq("G -> A (in dbSNP:rs1).")
      region.position.should eq("<1..>4")
      region["note"].should eq("A region whose description is long enough to continue.")
    end

    it "reads SQ and the sequence" do
      {entry.sq_length, entry.molecular_weight, entry.crc64}.should eq({12, 1234, "0123456789ABCDEF"})
      entry.seq.should eq("MKVLAGGIVGLL")
    end
  end

  describe "BioRuby test_uniprotkb_new_part.rb (restated)" do
    it "reads the ID line since release 9.0" do
      entry = demo("")
      entry.id_line.should eq(Bio::UniProtKB::IdLine.new("ABC_DEFGH", "Reviewed", nil, 256))
      entry.molecule.should be_nil
      entry.seq.should eq("")
    end

    it "reads the DE lines since release 14.0, with Flags and Contains" do
      entry = demo("DE   RecName: Full=Demo enzyme;\nDE            Short=DE;\nDE            EC=1.1.1.1;\n" \
                   "DE   AltName: Full=Second name;\nDE   AltName: Allergen=Dem d 1;\nDE   Contains:\n" \
                   "DE     RecName: Full=Demo peptide;\nDE   Flags: Precursor; Fragment;\n")
      entry.protein_name.should eq("Demo enzyme")
      entry.synonyms.should eq(["DE", "EC 1.1.1.1", "Second name", "Allergen=Dem d 1"])
      entry.flags.to_a.should eq(["Precursor", "Fragment"])
      entry.de.last.section.should eq("Contains")
      entry.definition.should eq("RecName: Full=Demo enzyme; Short=DE; EC=1.1.1.1; AltName: Full=Second name; " \
                                 "AltName: Allergen=Dem d 1; Contains: RecName: Full=Demo peptide; Flags: Precursor; Fragment;")
    end

    it "gives a SubName as the protein name of an unreviewed entry" do
      demo("DE   SubName: Full=Uncharacterized protein;\n").protein_name.should eq("Uncharacterized protein")
    end
  end

  describe "BioRuby test_uniprotkb_2023_format.rb (restated)" do
    it "removes evidence tags from GN, OX, RN, and DE values" do
      entry = demo("DE   RecName: Full=Tagged protein {ECO:0000255|HAMAP-Rule:MF_00001};\n" \
                   "DE            EC=1.2.3.4 {ECO:0000256|ARBA:ARBA00000001};\n" \
                   "GN   Name=tagA {ECO:0000255|HAMAP-Rule:MF_00001}; Synonyms=tagB {ECO:0000255}, tagC;\n" \
                   "GN   OrderedLocusNames=TG_0001 {ECO:0000313|EMBL:AAA00001.1};\n" \
                   "GN   ORFNames=TG1 {ECO:0000313|EMBL:AAA00001.1, ECO:0000313|Proteomes:UP000000001}, TG2;\n" \
                   "OX   NCBI_TaxID=4321 {ECO:0000313|EMBL:AAA00001.1};\n" \
                   "RN   [1] {ECO:0000313|EMBL:AAA00001.1}\nRP   NUCLEOTIDE SEQUENCE.\n" \
                   "RC   STRAIN=K1 {ECO:0000313|EMBL:AAA00001.1}; PLASMID=pDemo;\n" \
                   "RX   PubMed=1000002;\nRA   Doe J.;\nRL   J. Demo 2:1-2(2023).\n")
      entry.protein_name.should eq("Tagged protein")
      entry.synonyms.should eq(["EC 1.2.3.4"])
      entry.gn.to_a.should eq([Bio::UniProtKB::Gene.new("tagA", Bio.read_only(["tagB", "tagC"]),
        Bio.read_only(["TG_0001"]), Bio.read_only(["TG1", "TG2"]))])
      entry.gene_name.should eq("tagA")
      entry.ox.should eq({"NCBI_TaxID" => ["4321"]})
      reference = entry.references.first
      reference.embl_gb_record_number.should eq(1)
      reference.comments.to_a.should eq(["STRAIN=K1 {ECO:0000313|EMBL:AAA00001.1}; PLASMID=pDemo;"])
      entry.definition.should eq("RecName: Full=Tagged protein; EC=1.2.3.4;")
    end

    it "reads genes separated by 'and', wrapped GN lists, and several RG lines" do
      entry = demo("GN   Name=demA; Synonyms=dmA1, dmA2;\nGN   OrderedLocusNames=DM_0001, DM_0002,\nGN   DM_0003;\n" \
                   "GN   and\nGN   Name=demB; ORFNames=DMB1;\n" \
                   "RN   [1]\nRP   REVIEW.\nRG   First consortium;\nRG   Second consortium;\nRL   Unpublished.\n")
      entry.gn.to_a.should eq([
        Bio::UniProtKB::Gene.new("demA", Bio.read_only(["dmA1", "dmA2"]), Bio.read_only(["DM_0001", "DM_0002", "DM_0003"]),
          Slice(String).empty),
        Bio::UniProtKB::Gene.new("demB", Slice(String).empty, Slice(String).empty, Bio.read_only(["DMB1"])),
      ])
      entry.gene_names.should eq(["demA", "demB"])
      entry.references.first.authors.to_a.should eq(["First consortium", "Second consortium"])
    end

    it "reads a topic whose text starts on the next line, and renamed topics" do
      entry = demo("CC   -!- CATALYTIC ACTIVITY:\nCC       Reaction=a + b = c; EC=1.2.3.4;\n" \
                   "CC   -!- ACTIVITY REGULATION: Inhibited by demo.\nCC   -!- DISRUPTION PHENOTYPE: None.\n")
      entry.cc("CATALYTIC ACTIVITY").should eq(["Reaction=a + b = c; EC=1.2.3.4;"])
      entry.cc("ACTIVITY REGULATION").should eq(["Inhibited by demo."])
      entry.cc("DISRUPTION PHENOTYPE").should eq(["None."])
    end
  end

  describe "aliases" do
    it "names the same class" do
      {Bio::SPTR, Bio::SwissProt, Bio::TrEMBL, Bio::UniProt}.each(&.should eq(Bio::UniProtKB))
      Bio::TrEMBL.new(File.read(fixture_path("uniprot", "P03589.uniprot"))).accession.should eq("P03589")
    end
  end

  describe "conversion" do
    it "fills every Bio::Sequence field the entry holds" do
      entry = p03589
      seq = entry.to_biosequence
      seq.seq.should eq(entry.seq)
      seq.entry_id.should eq("1A_AMVLE")
      seq.molecule_type.should eq("protein")
      seq.data_class.should eq("Reviewed")
      seq.definition.should eq("RecName: Full=Replication protein 1a; Includes: RecName: Full=ATP-dependent helicase; " \
                               "EC=3.6.4.-; Includes: RecName: Full=Methyltransferase; EC=2.1.1.-;")
      {seq.date_created, seq.date_modified}.should eq({"21-JUL-1986", "22-FEB-2023"})
      {seq.sequence_version, seq.entry_version}.should eq({1, 78})
      seq.primary_accession.should eq("P03589")
      seq.id_namespace.should eq("UniProtKB")
      seq.species.should eq(entry.species)
      seq.classification.should eq(entry.classification)
      seq.keywords.should eq(entry.keywords)
      seq.references.should eq(entry.references)
      seq.dblinks.should eq(entry.dblinks)
      seq.features.should eq(entry.features)
      seq.comments.should eq(entry.comment)
    end

    it "converts old-layout releases and the organelle" do
      seq = Bio::UniProtKB.new(OLD_LAYOUT).to_biosequence
      {seq.release_created, seq.release_modified, seq.organelle}.should eq({"13", "48", "Mitochondrion"})
      seq.secondary_accessions.to_a.should eq(["Q00002", "Q00003"])
    end

    it "writes the record as EMBL, GenPept, and FASTA" do
      seq = p03589.to_biosequence
      Bio::EMBL.new(seq.to_embl).to_biosequence.seq.should eq(seq.seq)
      Bio::GenPept.new(seq.to_genbank).to_biosequence.seq.should eq(seq.seq)
      seq.output(:fasta).should start_with(">1A_AMVLE RecName: Full=Replication protein 1a;")
    end
  end

  describe "malformed entries" do
    it "raises at a malformed ID, DT, DE, OH, CC, FT, or SQ line with its position" do
      {
        "ID   ABC_DEFGH Reviewed; 256 BP.\n"                  => {/Expected 'ID   name class; n AA\.'/, 1},
        "DT   sometime, integrated.\n"                        => {/Expected a DT line/, 2},
        "DE   RecName: Full=X;\nDE   no equals sign\n"        => {/Expected a DE category or 'name=value;'/, 3},
        "OH   TaxID 1; Somebody.\n"                           => {/Expected 'NCBI_TaxID=n; name.' in OH/, 2},
        "CC   Free text with no topic.\n"                     => {/Expected a comment block to start with '-!- TOPIC:'/, 2},
        "FT   CHAIN         1     12       x.\nFT   BROKEN\n" => {/Expected a feature key and two positions/, 3},
        "SQ   SEQUENCE   256 AA;\n"                           => {/Expected 'SQ   SEQUENCE n AA; n MW; crc CRC64;'/, 2},
      }.each do |body, (pattern, line)|
        text = body.starts_with?("ID") ? body : "ID   ABC_DEFGH               Reviewed;         256 AA.\n#{body}"
        error = expect_raises(Bio::ParseError, pattern) { Bio::UniProtKB.new(text) }
        error.line_number.should eq(line)
        error.format.should eq("UniProtKB")
      end
    end

    it "raises when the residues differ from the ID or SQ length" do
      text = "ID   ABC_DEFGH               Reviewed;         5 AA.\nSQ   SEQUENCE   4 AA;  1 MW;  0 CRC64;\n     MKVL\n//\n"
      expect_raises(Bio::ParseError, /ID length 5 differs from the 4 residues after SQ/) { Bio::UniProtKB.new(text) }
      expect_raises(Bio::ParseError, /SQ length 4 differs from the 5 residues after SQ/) do
        Bio::UniProtKB.new(text.sub("MKVL", "MKVLA"))
      end
    end

    it "rejects EMBL-style numbered sequence lines" do
      text = "ID   ABC_DEFGH               Reviewed;         4 AA.\nSQ   SEQUENCE   4 AA;  1 MW;  0 CRC64;\n" \
             "     MKVL                                                               4\n//\n"
      error = expect_raises(Bio::ParseError, /Invalid sequence character '4'/) { Bio::UniProtKB.new(text) }
      error.byte_offset.should eq(text.index!("   4\n") + 3)
      error.entry_id.should eq("ABC_DEFGH")
    end

    it "logs and recovers in lenient mode" do
      text = "ID   ABC_DEFGH               Reviewed;         4 AA.\nDT   sometime.\nDE   RecName: Full=X;\nDE   junk\n" \
             "OH   bad host.\nOH   NCBI_TaxID=1; Good host.\nCC   orphan text\nCC   -!- FUNCTION: Kept.\n" \
             "SQ   SEQUENCE   4 AA;  1 MW;  0 CRC64;\n     MK1VL\n//\n"
      Log.capture("bio.uniprotkb") do |logs|
        entry = Bio::UniProtKB.new(text, lenient: true)
        entry.protein_name.should eq("X")
        entry.oh.to_a.should eq([Bio::UniProtKB::Host.new("1", "Good host")])
        entry.cc.should eq({"FUNCTION" => ["Kept."]})
        entry.seq.should eq("MKVL")
        [/Expected a DT line .*; ignored the line/, /Expected a DE category .*; ignored the line/,
         /Expected 'NCBI_TaxID=n; name.' .*; skipped the host/, /Expected a comment block .*; left it out of the topics/,
         /Invalid sequence character '1' .*; dropped the byte/].each do |pattern|
          logs.next(:warn, pattern)
        end
        logs.empty
      end
    end
  end

  describe "streaming and detection" do
    it "reads every fixture in one stream and detects UniProtKB from the ID unit" do
      text = %w[P03589 P28907 P49144].map { |name| File.read(fixture_path("uniprot", "#{name}.uniprot")) }.join
      Bio::FlatFile.open(Bio::UniProtKB, IO::Memory.new(text), &.map(&.accession).to_a)
        .should eq(["P03589", "P28907", "P49144"])
      [1, 13, 4096].each do |chunk|
        Bio::FlatFile.open(Bio::UniProtKB, ChunkedIO.new(IO::Memory.new(text), chunk), &.map(&.seq.size).to_a)
          .should eq([1126, 300, 390])
      end
      Bio::FormatDetector.default.detect(text).should eq("UniProtKB")
      Bio::FlatFile.auto(IO::Memory.new(text)) { |file| file.first.should be_a(Bio::UniProtKB) }
      # test_autodetection.rb test_sptr, restated with the old-layout entry.
      Bio::FormatDetector.default.detect(OLD_LAYOUT).should eq("UniProtKB")
      Bio::FlatFile.auto(IO::Memory.new(OLD_LAYOUT)) { |file| file.first.should be_a(Bio::SPTR) }
    end
  end
end
