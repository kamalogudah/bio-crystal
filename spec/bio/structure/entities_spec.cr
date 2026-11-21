require "../../support/structure"

private def v(x, y, z)
  BS::Vec3.new(x, y, z)
end

private def atom(name, x = 0.0, alt = ' ', occ = 1.0)
  BS::Atom.new(name, v(x, 0, 0), altloc: alt, occupancy: occ, element: name[0].to_s)
end

describe "SMCRA entities" do
  it "gives full IDs from structure down to atom" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    a = s[1]["A"][{" ", 3, 'A'}]["CA"]
    a.full_id.should eq({"9TST", 1, "A", {" ", 3, 'A'}, {"CA", ' '}})
    a.parent.full_id.should eq({"9TST", 1, "A", {" ", 3, 'A'}})
    a.parent.parent.full_id.should eq({"9TST", 1, "A"})
    a.parent.parent.parent.full_id.should eq({"9TST", 1})
    a.parent.parent.parent.parent.full_id.should eq({"9TST"})
    s[0]["A"][2]["OG"].full_id[4].should eq({"OG", 'A'})
  end

  it "reaches every level through the parent links" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    a = s[0]["A"][1]["CA"]
    a.parent.parent.parent.parent.should be s
    BS::PDBFile.read("").atoms.should be_empty
    expect_raises(NilAssertionError) { atom("CA").parent }
  end

  it "iterates a list of entities by level" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    s.get_list('A').size.should eq 20 # first model: one atom per position (a disordered residue answers with its selected type)
    s.get_list('A', true).size.should eq 40
    s.get_list('R').size.should eq 6
    s.get_list('C').size.should eq 1
    s.get_list('M', true).size.should eq 2
    expect_raises(ArgumentError) { s.get_list('Q') }
  end

  it "lists all alternate locations on request" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    s[0].atoms(true).size.should eq 29
    s[0].atoms(false).size.should eq 20
  end

  describe BS::Residue do
    it "adds atoms, finds them by stripped name, and deletes them" do
      r = BS::Residue.new({" ", 1, ' '}, "GLY")
      r.add(atom("CA"))
      r[" CA "].name.should eq "CA"
      r["CA"]?.should_not be_nil
      r["N"]?.should be_nil
      expect_raises(KeyError, /no atom/) { r["N"] }
      r.delete("CA").not_nil!.name.should eq "CA"
      r.delete("CA").should be_nil
      r.size.should eq 0
    end

    it "makes a disordered atom from a second altloc and rejects ambiguous duplicates" do
      r = BS::Residue.new({" ", 1, ' '}, "SER")
      r.add(atom("OG", 1.0, 'A', 0.3))
      r.add(atom("OG", 2.0, 'B', 0.7))
      d = r["OG"].as(BS::DisorderedAtom)
      d.selected.altloc.should eq 'B'
      d.coord.x.should eq 2.0
      d.occupancy.should eq 0.7
      r.size.should eq 1
      r.add(atom("OG", 3.0, 'C', 0.1))
      d.altlocs.should eq ['A', 'B', 'C']
      expect_raises(ArgumentError, /already present/) { r.add(atom("OG", 4.0, 'A')) }
      d.select_altloc('A')
      d.coord.x.should eq 1.0
      expect_raises(KeyError, /no alternate location/) { d.select_altloc('Z') }
      # writes go to the selected member
      d.coord = v(9, 9, 9)
      d.children['A'].coord.should eq v(9, 9, 9)
      d.children['B'].coord.x.should eq 2.0
      d.transform!(BS::Transform.new(BS::Mat3.identity, v(1, 0, 0)))
      d.children.values.map(&.coord.x).should eq [10.0, 3.0, 4.0]
      r2 = BS::Residue.new({" ", 2, ' '}, "SER")
      r2.add(atom("OG", 1.0))
      expect_raises(ArgumentError, /Duplicate atom/) { r2.add(atom("OG", 1.0)) }
      expect_raises(ArgumentError, /Duplicate atom/) { r2.add(atom("OG", 1.0, 'A')) } # a blank and a lettered altloc are ambiguous
    end

    it "tracks hetero state and one-letter codes" do
      BS::Residue.new({" ", 1, ' '}, "TRP").one_letter.should eq 'W'
      BS::Residue.new({"H_MSE", 1, ' '}, "MSE").one_letter.should eq 'M'
      BS::Residue.new({" ", 1, ' '}, "XXX").one_letter.should eq 'X'
      w = BS::Residue.new({"W", 1, ' '}, "HOH")
      {w.hetero?, w.water?, w.amino_acid?}.should eq({true, true, false})
      BS::Residue.new({" ", 1, 'B'}, "GLY").insertion_code.should eq 'B'
    end

    it "copies deeply" do
      s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
      c = s.copy
      StructureSpec.signature(c).should eq StructureSpec.signature(s)
      c.atoms.first.coord = v(100, 100, 100)
      s.atoms.first.coord.should_not eq v(100, 100, 100)
      c[0]["A"][2]["OG"].as(BS::DisorderedAtom).select_altloc('B')
      s[0]["A"][2]["OG"].altloc.should eq 'A'
      c[0]["A"][2]["CA"].parent.should be c[0]["A"][2]
      c[0]["A"][2]["CA"].anisou.should eq s[0]["A"][2]["CA"].anisou
      c[0]["A"][2]["CA"].anisou.not_nil!.should_not be s[0]["A"][2]["CA"].anisou.not_nil!
      c.cell.should eq s.cell
    end
  end

  describe BS::DisorderedResidue do
    it "answers for the selected residue and adds atoms to it" do
      c = BS::Chain.new("A")
      ser = BS::Residue.new({" ", 5, ' '}, "SER")
      ser.add(atom("CA"))
      pro = BS::Residue.new({" ", 5, ' '}, "PRO")
      pro.add(atom("CD"))
      c.add(ser)
      c.add(pro)
      d = c[5].as(BS::DisorderedResidue)
      d.resname.should eq "SER"
      d.parent.should be c
      d.children.each_value(&.parent.should(be(c)))
      d.select_resname("PRO")
      d.atoms.map(&.name).should eq ["CD"]
      d["CD"].name.should eq "CD"
      d.size.should eq 1
      d.one_letter.should eq 'P'
      d.add(atom("N"))
      d.children["PRO"].size.should eq 2
      d.children["SER"].size.should eq 1
      expect_raises(KeyError) { d.select_resname("LYS") }
      expect_raises(ArgumentError, /already present/) { c.add(BS::Residue.new({" ", 5, ' '}, "PRO")) }
      c.residues.size.should eq 1
      c.add(BS::Residue.new({" ", 5, ' '}, "LYS")) # a third type
      d.resnames.should eq ["SER", "PRO", "LYS"]
    end
  end

  describe BS::Chain do
    it "indexes residues by ID and by number, and refuses duplicates" do
      c = BS::Chain.new("A")
      c.add(BS::Residue.new({" ", 1, ' '}, "GLY"))
      c.add(BS::Residue.new({" ", 1, 'A'}, "ALA"))
      c[1].resname.should eq "GLY"
      c[{" ", 1, 'A'}].resname.should eq "ALA"
      c[2]?.should be_nil
      expect_raises(KeyError, /no residue/) { c[2] }
      expect_raises(ArgumentError, /Duplicate residue/) { c.add(BS::Residue.new({" ", 1, ' '}, "GLY")) }
      c.has_residue?({" ", 1, ' '}).should be_true
      c.delete({" ", 1, ' '}).should_not be_nil
      c.delete({" ", 1, ' '}).should be_nil
      c.size.should eq 1
    end
  end

  describe BS::Model do
    it "keeps chains unique" do
      m = BS::Model.new(0)
      m.add(BS::Chain.new("A"))
      expect_raises(ArgumentError, /already has chain/) { m.add(BS::Chain.new("A")) }
      expect_raises(KeyError) { m["B"] }
      m["A"].parent.should be m
      m.serial.should eq 1
      BS::Model.new(3, 40).serial.should eq 40
    end
  end

  describe BS::Structure do
    it "keeps models unique and finds them by ID" do
      s = BS::Structure.new("x")
      s.add(BS::Model.new(0))
      expect_raises(ArgumentError, /already has model/) { s.add(BS::Model.new(0)) }
      expect_raises(KeyError) { s[1] }
      s[1]?.should be_nil
      s.size.should eq 1
    end
  end
end

describe BS::Cell do
  it "converts between fractional and Cartesian coordinates" do
    c = BS::Cell.new(40.96, 18.65, 22.52, 90.0, 90.77, 90.0, "P 1 21 1", 2)
    f = v(0.25, 0.5, 0.75)
    cart = c.to_cartesian(f)
    c.to_fractional(cart).close?(f, 1e-12).should be_true
    # the a axis lies along x, and b is perpendicular to a for gamma = 90
    c.to_cartesian(v(1, 0, 0)).should eq v(40.96, 0, 0)
    c.to_cartesian(v(0, 1, 0)).x.abs.should be < 1e-12
    # the monoclinic cell volume: a b c sin(beta)
    c.volume.should be_close(40.96 * 18.65 * 22.52 * Math.sin(90.77 * Math::PI / 180), 1e-9)
  end

  it "is orthogonal for 90° angles and reproduces a hexagonal metric" do
    BS::Cell.new(2.0, 3.0, 4.0).orthogonalization.max_diff(BS::Mat3.new(2, 0, 0, 0, 3, 0, 0, 0, 4)).should be < 1e-12
    h = BS::Cell.new(5.0, 5.0, 8.0, 90.0, 90.0, 120.0)
    h.to_cartesian(v(0, 1, 0)).distance(v(0, 0, 0)).should be_close(5.0, 1e-12)
    h.to_cartesian(v(1, 0, 0)).distance(h.to_cartesian(v(0, 1, 0))).should be_close(5.0 * Math.sqrt(3), 1e-12) # 120° apart
    h.volume.should be_close(5.0 * 5.0 * 8.0 * Math.sin(Math::PI / 3), 1e-9)
  end

  it "survives round trips with fractional coordinates intact" do
    s = BS::PDBFile.read_file(fixture_path("pdb", "1CRN.pdb"))
    c = s.cell.not_nil!
    a = s.atoms.first
    c.to_cartesian(c.to_fractional(a.coord)).close?(a.coord, 1e-9).should be_true
    BS::PDBFile.read(BS::PDBFile.to_s(s)).cell.should eq c
    BS::MMCIFFile.read(BS::MMCIFFile.to_s(s)).cell.should eq c
  end
end
