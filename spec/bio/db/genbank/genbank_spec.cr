require "../../../spec_helper"

# Behavior adapted from BioRuby's test_genbank.rb, test_genpept.rb, and
# test_common.rb (read at the pinned commit; no test source copied). The
# expected values are restated from the fixture records themselves.

private def scu49845 : Bio::GenBank
  Bio::GenBank.new(File.read(fixture_path("genbank", "SCU49845.gb")))
end

private def caa35997 : Bio::GenPept
  Bio::GenPept.new(File.read(fixture_path("genbank", "CAA35997.gp")))
end

# The residues of a fixture's ORIGIN lines, read without the parser.
private def origin_residues(name : String) : String
  text = File.read(fixture_path("genbank", name))
  text[text.index!("\nORIGIN") + 1..].lines.skip(1).take_while(&.!=("//")).join.delete { |char| !char.ascii_letter? }
end

private REL126_LOCUS = "LOCUS       AB000383     5423 bp    DNA   circular  VRL       05-FEB-1999"

private COMMON_HEADER = <<-TEXT
  LOCUS       SCU49845                5028 bp    DNA     linear   PLN 23-MAR-2010
  DEFINITION  Saccharomyces cerevisiae TCP1-beta gene, partial cds; and Axl2p
              (AXL2) and Rev7p (REV7) genes, complete cds.
  ACCESSION   U49845
  VERSION     U49845.1  GI:1293613
  KEYWORDS    .
  SOURCE      Saccharomyces cerevisiae (baker's yeast)
    ORGANISM  Saccharomyces cerevisiae
              Eukaryota; Fungi; Dikarya; Ascomycota; Saccharomyceta;
              Saccharomycotina; Saccharomycetes; Saccharomycetales;
              Saccharomycetaceae; Saccharomyces.

  TEXT

private def common(fields : String) : Bio::GenBank
  Bio::GenBank.new("LOCUS       DEMO1                     10 bp    DNA     linear   SYN 01-OCT-2026\n#{fields}")
end

describe Bio::GenBank do
  describe "BioRuby test_genbank.rb (SCU49845.gb)" do
    it "reads the LOCUS line" do
      locus = scu49845.locus
      locus.should be_a(Bio::GenBank::Locus)
      locus.entry_id.should eq("SCU49845")
      locus.length.should eq(5028)
      locus.unit.should eq("bp")
      locus.strand.should be_nil
      locus.natype.should eq("DNA")
      locus.circular.should eq("linear")
      locus.division.should eq("PLN")
      locus.date.should eq("23-MAR-2010")
    end

    it "reads a LOCUS line in the layout before release 126" do
      locus = Bio::GenBank::Locus.parse(REL126_LOCUS)
      {locus.entry_id, locus.length, locus.natype, locus.circular, locus.division, locus.date, locus.strand}
        .should eq({"AB000383", 5423, "DNA", "circular", "VRL", "05-FEB-1999", nil})
      Bio::GenBank.new(REL126_LOCUS).locus.should eq(locus)
    end

    it "forwards the LOCUS fields" do
      entry = scu49845
      {entry.entry_id, entry.length, entry.nalen, entry.circular, entry.division, entry.date, entry.strand, entry.natype}
        .should eq({"SCU49845", 5028, 5028, "linear", "PLN", "23-MAR-2010", nil, "DNA"})
      entry.date_modified.should eq("23-MAR-2010")
      entry.strandedness.should be_nil
      entry.topology.should eq(Bio::Topology::Linear)
    end

    it "yields the CDS features with their qualifiers in order" do
      cds = [] of Bio::Feature
      scu49845.each_cds { |feature| cds << feature }

      cds.map(&.feature).uniq!.should eq(["CDS"])
      cds.map(&.qualifiers.map(&.qualifier).to_a).should eq([
        %w[codon_start product protein_id db_xref translation],
        %w[gene note codon_start product protein_id db_xref translation],
        %w[gene codon_start product protein_id db_xref translation],
      ])
      cds.map(&.["codon_start"]).should eq(["3", "1", "1"])
      cds.map(&.qualifiers.find!(&.qualifier.==("codon_start")).quoted?).should eq([false, false, false])
      cds.map(&.["protein_id"]).should eq(["AAA98665.1", "AAA98666.1", "AAA98667.1"])
      cds.map(&.["db_xref"]).should eq(["GI:1293614", "GI:1293615", "GI:1293616"])
      cds[1]["note"].should eq("plasma membrane glycoprotein")
    end

    it "joins wrapped /translation lines without spaces, matching the translated CDS" do
      entry = scu49845
      record = entry.to_biosequence
      cds = [] of Bio::Feature
      entry.each_cds { |feature| cds << feature }

      cds.each do |feature|
        translation = feature["translation"]
        translation.should match(/\A[A-Z]+\z/)
        frame = feature["codon_start"].to_i
        protein = record.splice(feature).translate(frame).seq.rchop('*')
        protein.should eq(translation)
      end
      cds.map(&.["translation"].size).should eq([67, 823, 245])
    end

    it "yields the gene features" do
      genes = [] of Bio::Feature
      scu49845.each_gene { |gene| genes << gene }

      genes.map(&.position).should eq(["<687..>3158", "complement(<3300..>4037)"])
      genes.map(&.qualifiers.map { |qualifier| {qualifier.qualifier, qualifier.value} }.to_a)
        .should eq([[{"gene", "AXL2"}], [{"gene", "REV7"}]])
    end

    it "has no BASE COUNT" do
      scu49845.basecount.should be_empty
    end

    it "reads the residues after ORIGIN" do
      entry = scu49845
      entry.seq.should eq(origin_residues("SCU49845.gb"))
      entry.seq.should start_with("gatcctccatatacaacggt")
      entry.seq.should end_with("ttcaatttctctttgatc")
      entry.seq_len.should eq(5028)
      entry.naseq.should eq(Bio::Sequence::NA.new(entry.seq))
    end

    it "reads the classification" do
      scu49845.classification.to_a.should eq(%w[Eukaryota Fungi Dikarya Ascomycota Saccharomyceta
        Saccharomycotina Saccharomycetes Saccharomycetales Saccharomycetaceae Saccharomyces])
    end

    it "converts to a Bio::Sequence" do
      seq = scu49845.to_biosequence

      seq.seq.should eq(origin_residues("SCU49845.gb"))
      seq.id_namespace.should eq("GenBank")
      seq.entry_id.should eq("SCU49845")
      seq.primary_accession.should eq("U49845")
      seq.secondary_accessions.should be_empty
      seq.other_seqids.to_a.should eq([Bio::Sequence::DBLink.new("GI", "1293613")])
      seq.molecule_type.should eq("DNA")
      seq.division.should eq("PLN")
      seq.topology.should eq(Bio::Topology::Linear)
      seq.strandedness.should be_nil
      seq.keywords.should be_empty
      seq.sequence_version.should eq(1)
      seq.date_modified.should eq("23-MAR-2010")
      seq.definition.should eq("Saccharomyces cerevisiae TCP1-beta gene, partial cds; and Axl2p (AXL2) " \
                               "and Rev7p (REV7) genes, complete cds.")
      seq.species.should eq("Saccharomyces cerevisiae")
      seq.classification.should eq(scu49845.classification)
      seq.comments.should be_nil

      first, second = seq.references.to_a
      first.should eq(Bio::Reference.new(authors: ["Roemer, T.", "Madden, K.", "Chang, J.", "Snyder, M."],
        title: "Selection of axial growth sites in yeast requires Axl2p, a novel plasma membrane glycoprotein",
        journal: "Genes Dev.", volume: "10", issue: "7", pages: "777-793", year: 1996, pubmed: "8846915",
        embl_gb_record_number: 1, sequence_position: "1-5028"))
      second.should eq(Bio::Reference.new(authors: ["Roemer, T."], title: "Direct Submission",
        journal: "Submitted (22-FEB-1996) Biology, Yale University, New Haven, CT 06520, USA",
        embl_gb_record_number: 2, sequence_position: "1-5028"))

      seq.features.map { |feature| {feature.feature, feature.position} }.to_a.should eq([
        {"source", "1..5028"}, {"mRNA", "<1..>206"}, {"CDS", "<1..206"}, {"gene", "<687..>3158"},
        {"mRNA", "<687..>3158"}, {"CDS", "687..3158"}, {"gene", "complement(<3300..>4037)"},
        {"mRNA", "complement(<3300..>4037)"}, {"CDS", "complement(3300..4037)"},
      ])
      seq.features.first.qualifiers.to_a.should eq([
        Bio::Feature::Qualifier.new("organism", "Saccharomyces cerevisiae"),
        Bio::Feature::Qualifier.new("mol_type", "genomic DNA"),
        Bio::Feature::Qualifier.new("db_xref", "taxon:4932"),
        Bio::Feature::Qualifier.new("chromosome", "IX"),
      ])
      seq.features.first.db_xrefs.first.should eq(Bio::Sequence::DBLink.new("taxon", "4932"))
    end
  end

  describe "BioRuby test_common.rb" do
    it "reads DEFINITION, ACCESSION, and VERSION" do
      entry = Bio::GenBank.new(COMMON_HEADER)

      entry.definition.should eq("Saccharomyces cerevisiae TCP1-beta gene, partial cds; and Axl2p (AXL2) " \
                                 "and Rev7p (REV7) genes, complete cds.")
      entry.accessions.to_a.should eq(["U49845"])
      entry.accession.should eq("U49845")
      entry.versions.to_a.should eq(["U49845.1", "GI:1293613"])
      entry.version.should eq(1)
      entry.acc_version.should eq("U49845.1")
      entry.gi.should eq("GI:1293613")
    end

    it "has no GI number in VERSION records after 2016" do
      entry = common("VERSION     NM_001301717.2\n")
      entry.gi.should be_nil
      entry.acc_version.should eq("NM_001301717.2")
      entry.version.should eq(2)
      entry.to_biosequence.other_seqids.should be_empty
      entry.to_biosequence.id_namespace.should eq("RefSeq")
    end

    it "gives nil for NID, SEGMENT, KEYWORDS, COMMENT, and ORIGIN when they are absent or empty" do
      entry = Bio::GenBank.new(COMMON_HEADER)
      entry.nid.should be_nil
      entry.segment.should be_nil
      entry.keywords.should be_empty
      entry.comment.should be_nil
      entry.origin.should be_nil
      entry.seq.should eq("")
      entry.contig.should be_nil
    end

    it "reads SEGMENT as m/n" do
      common("SEGMENT     2 of 6\n").segment.should eq("2/6")
    end

    it "reads DBLINK, with several identifiers for one database" do
      Bio::GenBank.new(COMMON_HEADER).dblink.should be_empty

      entry = common("DBLINK      BioProject: PRJNA168\n            Sequence Read Archive: SRR13487933, SRR13487934\n")
      entry.dblink.should eq({"BioProject" => ["PRJNA168"], "Sequence Read Archive" => %w[SRR13487933 SRR13487934]})
      entry.dblinks.to_a.should eq([
        Bio::Sequence::DBLink.new("BioProject", "PRJNA168"),
        Bio::Sequence::DBLink.new("Sequence Read Archive", "SRR13487933"),
        Bio::Sequence::DBLink.new("Sequence Read Archive", "SRR13487934"),
      ])
    end

    it "reads SOURCE: common name, organism, and taxonomy" do
      source = Bio::GenBank.new(COMMON_HEADER).source
      source.common_name.should eq("Saccharomyces cerevisiae (baker's yeast)")
      source.organism.should eq("Saccharomyces cerevisiae")
      source.taxonomy.should eq("Eukaryota; Fungi; Dikarya; Ascomycota; Saccharomyceta; Saccharomycotina; " \
                                "Saccharomycetes; Saccharomycetales; Saccharomycetaceae; Saccharomyces.")

      short = common("SOURCE      Saccharomyces cerevisiae (baker's yeast)\n  ORGANISM  Saccharomyces cerevisiae\n" \
                     "            Saccharomyces.\n")
      short.organism.should eq("Saccharomyces cerevisiae")
      short.taxonomy.should eq("Saccharomyces.")
      short.classification.to_a.should eq(["Saccharomyces"])

      bare = common("SOURCE      Saccharomyces cerevisiae (baker's yeast)\n  ORGANISM  Saccharomyces cerevisiae\n")
      bare.common_name.should eq("Saccharomyces cerevisiae (baker's yeast)")
      bare.vernacular_name.should eq(bare.common_name)
      bare.organism.should eq("Saccharomyces cerevisiae")
      bare.taxonomy.should be_nil
      bare.classification.should be_empty
    end

    it "reads a REFERENCE with a split JOURNAL, PUBMED, and a REMARK" do
      entry = common(<<-TEXT)
        REFERENCE   2  (bases 1 to 2264)
          AUTHORS   Zhao,X., Brade,T., Cunningham,T.J. and Duester,G.
          TITLE     Retinoic acid controls expression of tissue remodeling genes Hmgn1
                    and Fgf18 at the digit-interdigit junction
          JOURNAL   Dev. Dyn. 239 (2), 665-671 (2010)
           PUBMED   20034106
          REMARK    GeneRIF: limited to the digit-interdigit junction rather than being
                    expressed throughout the interdigital zone

        TEXT

      entry.references.size.should eq(1)
      entry.references.first.should eq(Bio::Reference.new(
        authors: ["Zhao, X.", "Brade, T.", "Cunningham, T.J.", "Duester, G."],
        title: "Retinoic acid controls expression of tissue remodeling genes Hmgn1 and Fgf18 at the digit-interdigit junction",
        journal: "Dev. Dyn.", volume: "239", issue: "2", pages: "665-671", year: 2010, pubmed: "20034106",
        embl_gb_record_number: 2, sequence_position: "1-2264",
        comments: ["GeneRIF: limited to the digit-interdigit junction rather than being expressed throughout the interdigital zone"]))
    end

    it "keeps a JOURNAL that is not volume, issue, pages, and year as the journal" do
      reference = common("REFERENCE   2  (bases 1 to 2264)\n  JOURNAL   testcase\n").references.first
      reference.journal.should eq("testcase")
      {reference.volume, reference.issue, reference.pages, reference.year}.should eq({nil, nil, nil, nil})
      reference.authors.should be_empty
      reference.title.should be_nil
    end

    it "reads a feature with a wrapped /translation" do
      entry = common(<<-TEXT)
        FEATURES             Location/Qualifiers
             CDS             <1..206
                             /product="TCP1-beta"
                             /codon_start=3
                             /translation="SSIYNGISTSGLDLNNGTIADMRQLGIVESYKLKRAVVSSASEA
                             AEVLLRVDNIIRARPRTANRQHM"

        TEXT

      feature = entry.features.first
      feature.feature.should eq("CDS")
      feature.position.should eq("<1..206")
      feature.qualifiers.map { |qualifier| {qualifier.qualifier, qualifier.value} }.to_a.should eq([
        {"product", "TCP1-beta"}, {"codon_start", "3"},
        {"translation", "SSIYNGISTSGLDLNNGTIADMRQLGIVESYKLKRAVVSSASEAAEVLLRVDNIIRARPRTANRQHM"},
      ])
    end

    it "reads CONTIG instructions" do
      entry = common("CONTIG      join(CP009273.1:1..233524,gap(100),\n            CP009274.1:1..500000)\n")
      entry.contig.should eq("join(CP009273.1:1..233524,gap(100),CP009274.1:1..500000)")
      entry.seq.should eq("")
    end
  end
end

describe Bio::GenPept do
  describe "BioRuby test_genpept.rb (CAA35997.gp)" do
    it "reads the LOCUS line" do
      locus = caa35997.locus
      {locus.entry_id, locus.length, locus.unit, locus.circular, locus.date, locus.division, locus.natype}
        .should eq({"CAA35997", 100, "aa", "linear", "12-SEP-1993", "MAM", nil})
    end

    it "forwards the LOCUS fields" do
      entry = caa35997
      {entry.entry_id, entry.length, entry.aalen, entry.circular, entry.division, entry.date}
        .should eq({"CAA35997", 100, 100, "linear", "MAM", "12-SEP-1993"})
    end

    it "reads the residues as written; #aaseq upper-cases them" do
      entry = caa35997
      entry.seq.should eq(origin_residues("CAA35997.gp"))
      entry.seq_len.should eq(100)
      entry.aaseq.to_s.should eq("MRTPMLLALLALATLCLAGRADAKPGDAESGKGAAFVSKQEGSEVVKRLRRYLDHWLGAPAPYPDPLEPKREVCELNPDCDELADHIGFQEAYRRFYGPV")
    end

    it "reads DBSOURCE without its tag column" do
      caa35997.dbsource.should eq("embl accession X51700.1")
    end

    it "reads the rest like GenBank" do
      seq = caa35997.to_biosequence
      seq.molecule_type.should eq("protein")
      seq.references.map(&.sequence_position).to_a.should eq(["1-100", "1-100"])
      seq.references.first.journal.should eq("Unpublished")
      seq.references.first.title.should be_nil
      seq.comments.should eq("See <X15699> for Human sequence.\nData kindly reviewed (08-MAY-1990) by Kiefer M.C.")
      region = seq.features.find!(&.feature.==("Region"))
      region["note"].should eq("Vitamin K-dependent carboxylation/gamma-carboxyglutamic (GLA) domain; cl02449")
      seq.features.find!(&.feature.==("CDS")).values("db_xref").size.should eq(5)
      seq.other_seqids.to_a.should eq([Bio::Sequence::DBLink.new("GI", "8")])
    end
  end
end

describe "Bio::RefSeq and Bio::DDBJ" do
  it "are Bio::GenBank" do
    Bio::RefSeq.should eq(Bio::GenBank)
    Bio::DDBJ.should eq(Bio::GenBank)
    Bio::RefSeq.new(REL126_LOCUS).entry_id.should eq("AB000383")
  end
end
