require "../../spec_helper"

private alias DBLink = Bio::Sequence::DBLink

describe Bio::Sequence::DBLink do
  describe "BioRuby test_dblink.rb" do
    xref = DBLink.new("EMBL", "Z14088", ["CAA78466.1", "-", "mRNA"])

    it "holds database, id, and secondary ids" do
      xref.database.should eq("EMBL")
      xref.id.should eq("Z14088")
      xref.secondary_ids.to_a.should eq(["CAA78466.1", "-", "mRNA"])
    end

    it "parses an EMBL DR line" do
      link = DBLink.parse_embl_dr_line("DR   EPD; EP07077; HS_HBG1.")
      link.database.should eq("EPD")
      link.id.should eq("EP07077")
      link.secondary_ids.to_a.should eq(["HS_HBG1"])
    end

    it "parses a UniProt DR line" do
      DBLink.parse_uniprot_dr_line("DR   EMBL; Z14088; CAA78466.1; -; mRNA.").should eq(xref)
    end
  end

  it "defaults to no secondary ids and compares by value" do
    link = DBLink.new("PDB", "1ABC")
    link.secondary_ids.should be_empty
    link.should eq(DBLink.new("PDB", "1ABC", [] of String))
    link.should_not eq(DBLink.new("PDB", "1ABD"))
    link.hash.should eq(DBLink.new("PDB", "1ABC").hash)
  end

  it "requires a database and an id" do
    expect_raises(ArgumentError, /database name/) { DBLink.new("", "1") }
    expect_raises(ArgumentError, /PDB needs an identifier/) { DBLink.new("PDB", "") }
  end

  it "keeps its own copy of secondary ids" do
    ids = ["a"]
    link = DBLink.new("X", "1", ids)
    ids << "b"
    link.secondary_ids.to_a.should eq(["a"])
    expect_raises(Exception, /read-only/) { link.secondary_ids[0] = "c" }
  end

  describe "db_xref" do
    it "splits at the first colon" do
      DBLink.from_db_xref("taxon:3702").should eq(DBLink.new("taxon", "3702"))
      DBLink.from_db_xref("GO:GO:0005737").should eq(DBLink.new("GO", "GO:0005737"))
      DBLink.from_db_xref("UniProtKB/TrEMBL:Q9XYZ1").database.should eq("UniProtKB/TrEMBL")
    end

    it "rejects values without both parts" do
      ["3702", ":3702", "taxon:", ""].each do |value|
        expect_raises(ArgumentError, /database:identifier/) { DBLink.from_db_xref(value) }
      end
    end

    it "writes a db_xref back" do
      DBLink.from_db_xref("GO:GO:0005737").to_db_xref.should eq("GO:GO:0005737")
      expect_raises(ArgumentError, /secondary/) { DBLink.new("EMBL", "Z1", ["x"]).to_db_xref }
    end
  end

  describe "DR lines" do
    it "accepts the text without the tag or final period" do
      DBLink.parse_uniprot_dr_line("EMBL; Z14088; CAA78466.1; -; mRNA").should eq(
        DBLink.new("EMBL", "Z14088", ["CAA78466.1", "-", "mRNA"]))
      DBLink.parse_embl_dr_line("  EPD; EP07077; HS_HBG1.  \n").should eq(
        DBLink.new("EPD", "EP07077", ["HS_HBG1"]))
    end

    it "keeps everything after the second ';' as one EMBL secondary id" do
      DBLink.parse_embl_dr_line("DR   MD5; abc; x; y.").secondary_ids.to_a.should eq(["x; y"])
      DBLink.parse_uniprot_dr_line("DR   MD5; abc; x; y.").secondary_ids.to_a.should eq(["x", "y"])
    end

    it "gives no secondary ids for a two-field line" do
      DBLink.parse_embl_dr_line("DR   MD5; 3c2f2a.").should eq(DBLink.new("MD5", "3c2f2a"))
    end

    it "rejects lines without a database or identifier" do
      ["DR   EMBL.", "DR   ; Z1.", "DR   EMBL; .", ""].each do |line|
        expect_raises(ArgumentError, /DR line/) { DBLink.parse_uniprot_dr_line(line) }
        expect_raises(ArgumentError, /DR line/) { DBLink.parse_embl_dr_line(line) }
      end
    end
  end
end
