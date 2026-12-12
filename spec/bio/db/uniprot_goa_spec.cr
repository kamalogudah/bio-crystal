require "../../spec_helper"

describe Bio::UniProt::KeywList do
  it "parses the recorded CC BY 4.0 UniProt keywlist.txt sample and skips the preamble" do
    entries = Bio::UniProt::KeywList.parse_all(File.read(fixture_path("uniprot", "keywlist_sample.txt")))
    entries.size.should eq(4)

    first = entries[0]
    first.id.should eq("2Fe-2S")
    first.accession.should eq("KW-0001")
    first.category.should eq("Ligand")
    first.category_entry?.should be_false
    first.description.should contain("2Fe-2S iron-sulfur cluster")
    first.synonyms.should contain("[2Fe-2S] cluster")
    first.synonyms.should contain("Fe2S2")
    first.go_mappings.size.should eq(1)
    first.go_mappings[0].id.should eq("GO:0051537")
    first.go_mappings[0].term.should eq("2 iron, 2 sulfur cluster binding")
    first.hierarchy.size.should eq(3)
    first.hierarchy[0].should eq(["Ligand", "Iron", "Iron-sulfur", "2Fe-2S"])

    second = entries[1]
    second.id.should eq("3D-structure")
    second.accession.should eq("KW-0002")
    second.category.should eq("Technical term")
    second.go_mappings.should be_empty

    index = Bio::UniProt::KeywList::Index.new(entries)
    index["KW-0001"].id.should eq("2Fe-2S")
    index["3Fe-4S"].accession.should eq("KW-0003")
    index.by_category("Ligand").size.should eq(3)
  end

  it "parses category (IC) entries, WW links, and stops at copyright footer" do
    text = <<-TXT
    IC   Ligand.
    AC   KW-9993
    DE   Small molecules and ions bound by proteins.
    WW   https://www.uniprot.org/keywords/KW-9993
    //
    ---------------------------------------------------------------------------
    Copyrighted by the UniProt Consortium
    TXT
    entries = Bio::SwissProtKeywList.parse_all(text)
    entries.size.should eq(1)
    cat = entries.first
    cat.category_entry?.should be_true
    cat.id.should eq("Ligand")
    cat.accession.should eq("KW-9993")
    cat.web_links.should eq(["https://www.uniprot.org/keywords/KW-9993"])
  end

  it "raises ParseError on malformed keywlist entries" do
    expect_raises(Bio::ParseError, /Missing ID or IC/) { Bio::UniProt::KeywList.parse("AC   KW-0001\n//\n") }
    expect_raises(Bio::ParseError, /Missing AC/) { Bio::UniProt::KeywList.parse("ID   Test.\n//\n") }
    expect_raises(Bio::ParseError, /Invalid keyword accession/) { Bio::UniProt::KeywList.parse("ID   Test.\nAC   BAD-1\n//\n") }
    expect_raises(Bio::ParseError, /Malformed GO mapping/) { Bio::UniProt::KeywList.parse("ID   Test.\nAC   KW-0001\nGO   NOT_A_GO\n//\n") }
    expect_raises(Bio::ParseError, /Unknown keywlist line code/) { Bio::UniProt::KeywList.parse("ID   Test.\nAC   KW-0001\nZZ   bad\n//\n") }
  end
end

describe Bio::GOA do
  describe ".detect_format" do
    it "detects GAF, GPA, and GPI from recorded GOA fixtures" do
      Bio::GOA.detect_format(File.read(fixture_path("goa", "goa_human_sample.gaf"))).should eq(Bio::GOA::Format::GAF)
      Bio::GOA.detect_format(File.read(fixture_path("goa", "goa_human_sample.gpa"))).should eq(Bio::GOA::Format::GPA)
      Bio::GOA.detect_format(File.read(fixture_path("goa", "goa_human_sample.gpi"))).should eq(Bio::GOA::Format::GPI)
    end
  end

  describe Bio::GOA::GAF do
    it "parses and filters the recorded GOA human GAF 2.2 sample" do
      raw = File.read(fixture_path("goa", "goa_human_sample.gaf"))
      reader = Bio::GOA::GAF::Reader.new(IO::Memory.new(raw))
      anns = reader.to_a
      reader.version.should eq("2.2")
      anns.size.should eq(10)
      anns[0].db.should eq("UniProtKB")
      anns[0].db_object_id.should eq("A0A024RBG1")
      anns[0].db_object_symbol.should eq("NUDT4B")
      anns[0].go_id.should eq("GO:0005515")
      anns[0].evidence.should eq("IPI")

      molecular_fn = Bio::GOA::GAF.filter(anns, aspect: "F", evidence: ["IPI", "ISS"])
      molecular_fn.size.should eq(2)
      molecular_fn.map(&.evidence).should eq(["IPI", "ISS"])
    end
  end

  describe Bio::GOA::GPA do
    it "parses the recorded GOA human GPA 1.1 sample and preserves round-trip formatting" do
      raw = File.read(fixture_path("goa", "goa_human_sample.gpa"))
      reader = Bio::GOA::GPA::Reader.new(IO::Memory.new(raw))
      anns = reader.to_a
      reader.version.should eq("1.1")
      reader.generated.should eq("2026-11-30 10:56")
      anns.size.should eq(7)

      first = anns[0]
      first.db.should eq("UniProtKB")
      first.db_object_id.should eq("A0A024RBG1")
      first.qualifiers.should eq(["enables"])
      first.go_id.should eq("GO:0005515")
      first.db_references.should eq(["PMID:33961781"])
      first.eco_evidence_code.should eq("ECO:0000353")
      first.with_or_from.should eq(["UniProtKB:Q8NFP7"])
      first.interacting_taxon_id.should be_nil
      first.date.should eq("20261121")
      first.assigned_by.should eq("IntAct")
      first.go_evidence.should eq("IPI")
      first.not?.should be_false

      # Round-trip line serialization.
      reparsed = Bio::GOA::GPA.parse_line(first.to_s)
      reparsed.go_id.should eq(first.go_id)
      reparsed.eco_evidence_code.should eq(first.eco_evidence_code)
      reparsed.go_evidence.should eq(first.go_evidence)
    end

    it "parses GPAD 2.0 lines with DB:ID and negation column" do
      text = "!gpa-version: 2.0\nUniProtKB:P12345\tNOT\tenables\tGO:0005515\tPMID:12345\tECO:0000314\t\t\t2026-12-01\tUniProt\t\tcontributor=https://orcid.org/0000-0001\n"
      anns = Bio::GOA::GPA.parse_all(text)
      anns.size.should eq(1)
      a = anns.first
      a.version.should eq("2.0")
      a.db.should eq("UniProtKB")
      a.db_object_id.should eq("P12345")
      a.not?.should be_true
      a.qualifiers.should eq(["NOT", "enables"])
      a.annotation_properties["contributor"].should eq(["https://orcid.org/0000-0001"])
    end

    it "raises ParseError on malformed GPA rows" do
      expect_raises(Bio::ParseError, /Expected 12/) { Bio::GOA::GPA.parse_line("UniProtKB\tA1\tshort") }
      expect_raises(Bio::ParseError, /not a GO ID/) do
        Bio::GOA::GPA.parse_line("UniProtKB\tA1\tenables\tBAD:1\tPMID:1\tECO:0000353\t\t\t20261121\tIntAct\t\t")
      end
      expect_raises(Bio::ParseError, /not an ECO evidence code/) do
        Bio::GOA::GPA.parse_line("UniProtKB\tA1\tenables\tGO:0005515\tPMID:1\tIDA\t\t\t20261121\tIntAct\t\t")
      end
    end
  end

  describe Bio::GOA::GPI do
    it "parses the recorded GOA human GPI 1.2 sample and preserves round-trip formatting" do
      raw = File.read(fixture_path("goa", "goa_human_sample.gpi"))
      reader = Bio::GOA::GPI::Reader.new(IO::Memory.new(raw))
      entities = reader.to_a
      reader.version.should eq("1.2")
      reader.generated.should eq("2026-11-30 11:40")
      entities.size.should eq(8)

      first = entities[0]
      first.db.should eq("UniProtKB")
      first.db_object_id.should eq("A0A024R1R8")
      first.db_object_symbol.should eq("TMA7B")
      first.db_object_name.should eq("Translation machinery-associated protein 7B")
      first.db_object_synonyms.should eq(["TMA7B"])
      first.db_object_type.should eq("protein")
      first.taxon.should eq("taxon:9606")
      first.db_xrefs.should eq(["HGNC:53893"])
      first.db_subset.should eq("Swiss-Prot")

      reparsed = Bio::GOA::GPI.parse_line(first.to_s)
      reparsed.db_object_id.should eq(first.db_object_id)
      reparsed.db_xrefs.should eq(first.db_xrefs)
      reparsed.db_subset.should eq("Swiss-Prot")
    end

    it "parses GPI 2.0 12-column lines" do
      text = "!gpi-version: 2.0\nUniProtKB:P04637\tTP53\tCellular tumor antigen p53\tP53|TRP53\tPR:000000001\tNCBITaxon:9606\tHGNC:11998\tUniProtKB:P04637\t\tPR:P04637\t\tdb_subset=Swiss-Prot\n"
      entities = Bio::GOA::GPI.parse_all(text)
      entities.size.should eq(1)
      e = entities.first
      e.version.should eq("2.0")
      e.db.should eq("UniProtKB")
      e.db_object_id.should eq("P04637")
      e.db_object_synonyms.should eq(["P53", "TRP53"])
      e.encoded_by.should eq(["HGNC:11998"])
      e.db_subset.should eq("Swiss-Prot")
    end

    it "raises ParseError on malformed GPI rows" do
      expect_raises(Bio::ParseError, /Expected 10/) { Bio::GOA::GPI.parse_line("UniProtKB\tA1\tshort") }
      expect_raises(Bio::ParseError, /DB:ID/) do
        Bio::GOA::GPI.parse_line("NO_PREFIX\tS\tN\t\tprotein\tNCBITaxon:9606\t\t\t\t\t\t", version: "2.0")
      end
    end
  end
end
