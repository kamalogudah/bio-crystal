require "../../support/structure"

describe "structure formats" do
  describe "PDBFile" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))

    it "reads the header, cell, and models" do
      s.id.should eq "9TST"
      s.header["title"].should eq "INVENTED DISORDER TEST STRUCTURE"
      s.header["method"].should eq "X-RAY DIFFRACTION"
      s.models.map(&.serial).should eq [1, 2]
      c = s.cell.not_nil!
      {c.a, c.b, c.c, c.beta, c.space_group, c.z}.should eq({25.0, 30.0, 35.0, 100.0, "P 1 21 1", 2})
    end

    it "builds disordered atoms from alternate locations" do
      ser = s[0]["A"][2]
      cb = ser["CB"]
      cb.should be_a(BS::DisorderedAtom)
      cb.as(BS::DisorderedAtom).altlocs.should eq ['A', 'B']
      # the greater occupancy (A, 0.60) is selected
      {cb.altloc, cb.occupancy}.should eq({'A', 0.6})
      cb.as(BS::DisorderedAtom).select_altloc('B')
      cb.coord.z.should eq -1.25
      cb.as(BS::DisorderedAtom).select_altloc('A')
      s[0]["A"][2]["CA"].should_not be_a(BS::DisorderedAtom)
    end

    it "builds disordered residues from shared IDs with different names" do
      r = s[0]["A"][3]
      r.should be_a(BS::DisorderedResidue)
      r.as(BS::DisorderedResidue).resnames.should eq ["SER", "PRO"]
      r.resname.should eq "SER"
      r.has_atom?("OG").should be_true
      r.as(BS::DisorderedResidue).select_resname("PRO")
      r.resname.should eq "PRO"
      r.atoms.map(&.name).should contain("CD")
      r.has_atom?("OG").should be_false
      r.as(BS::DisorderedResidue).select_resname("SER")
    end

    it "keeps insertion codes, heterogens, and waters apart" do
      chain = s[0]["A"]
      chain[{" ", 3, 'A'}].resname.should eq "ALA"
      chain[{"W", 101, ' '}].resname.should eq "HOH"
      chain[{"H_ZN", 102, ' '}].atoms.first.element.should eq "Zn"
      chain[{"H_ZN", 102, ' '}]["ZN"].charge.should eq "2+"
      chain.residues.size.should eq 6
    end

    it "reads anisotropic displacement" do
      s[0]["A"][2]["CA"].anisou.should eq [0.01, 0.02, 0.03, 0.001, -0.002, 0.003]
      s[1]["A"][2]["CA"].anisou.should be_nil
    end

    it "reports lines for malformed records" do
      bad = "ATOM      1  N   GLY A   1       0.000   x.000   0.000  1.00 10.00           N  \n"
      ex = expect_raises(Bio::ParseError) { BS::PDBFile.read(bad) }
      ex.line_number.should eq 1
      expect_raises(Bio::ParseError, /shorter/) { BS::PDBFile.read("ATOM      1  N   GLY A   1       0.000\n") }
      expect_raises(Bio::ParseError, /CRYST1/) { BS::PDBFile.read("CRYST1   25.000   oops\n") }
    end

    it "rejects a repeated atom without alternate locations" do
      line = "ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N  \n"
      expect_raises(Bio::ParseError, /Duplicate atom/) { BS::PDBFile.read(line * 2) }
    end

    it "reads a file without MODEL records as one model, and an empty file as none" do
      line = "ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N  \n"
      BS::PDBFile.read(line).models.map(&.id).should eq [0]
      BS::PDBFile.read("").models.should be_empty
    end

    it "reads hybrid-36 serial and residue numbers" do
      line = "ATOM  A0000  N   GLY AA000       1.000   2.000   3.000  1.00 10.00           N  \n"
      a = BS::PDBFile.read(line).atoms.first
      a.serial.should eq 100000
      a.parent.seq_number.should eq 10000
    end

    it "treats blank occupancy and temperature factor with defaults" do
      line = "ATOM      1  N   GLY A   1       0.000   0.000   0.000                       N  \n"
      a = BS::PDBFile.read(line).atoms.first
      {a.occupancy, a.bfactor}.should eq({1.0, 0.0})
    end

    it "reads a real multi-model file" do
      m = BS::PDBFile.read_file(fixture_path("pdb", "2MAG.pdb"))
      m.models.size.should eq 10
      m.models.map(&.serial).should eq (1..10).to_a
      m.id.should eq "2MAG"
    end
  end

  describe "the same structure in every format" do
    all = StructureSpec.read_all

    it "agrees on every atom" do
      reference = StructureSpec.signature(all["pdb"])
      reference.size.should eq 58
      all.each do |format, s|
        StructureSpec.signature(s).should eq(reference), "format #{format} differs"
      end
    end

    it "agrees on the cell and title" do
      all.each do |format, s|
        s.cell.should eq(all["pdb"].cell), "cell of #{format}"
        s.header["title"].should eq("INVENTED DISORDER TEST STRUCTURE"), "title of #{format}"
        s.id.should eq("9TST"), "id of #{format}"
      end
    end
  end
end
