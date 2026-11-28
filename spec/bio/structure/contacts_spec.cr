require "../../support/structure"

alias Cn = Bio::Structure::Contacts

private def cif(name : String) : BS::Structure
  BS::MMCIFFile.read_file(fixture_path("structure", name))
end

private def one_atom_chain(id : String, x : Float64, y : Float64 = 0.0, z : Float64 = 0.0, element : String = "C") : BS::Chain
  c = BS::Chain.new(id)
  r = BS::Residue.new({" ", 1, ' '}, "LIG")
  r.add(BS::Atom.new("A", BS::Vec3.new(x, y, z), element: element))
  c.add(r)
  c
end

private def pair_model(*chains : BS::Chain) : BS::Model
  m = BS::Model.new(0)
  chains.each { |c| m.add(c) }
  m
end

NAN  = Float64::NAN
NONE = [] of BS::Atom
INF  = Float64::INFINITY

describe Bio::Structure::Contacts do
  describe Cn::Grid do
    it "finds the points within a radius, including those exactly on it" do
      atoms = [0.0, 1.0, 2.0, 3.0].map_with_index { |x, i| BS::Atom.new("A", BS::Vec3.new(x, 0.0, 0.0), serial: i) }
      g = Cn::Grid.new(atoms, 2.0)
      got = [] of {Int32, Float64}
      g.each_within(BS::Vec3.new(1.0, 0.0, 0.0), 2.0) { |a, d| got << {a.serial, d} }
      got.sort.should eq [{0, 1.0}, {1, 0.0}, {2, 1.0}, {3, 2.0}]
      got = [] of Int32
      g.each_within(BS::Vec3.new(1.0, 0.0, 0.0), 0.99) { |a, _| got << a.serial }
      got.should eq [1]
      g.size.should eq 4
    end

    it "finds points across a cell boundary and at negative coordinates" do
      a = BS::Atom.new("A", BS::Vec3.new(-0.01, -0.01, -0.01))
      b = BS::Atom.new("B", BS::Vec3.new(0.01, 0.01, 0.01))
      g = Cn::Grid.new([a], 3.0)
      found = [] of String
      g.each_within(b.coord, 0.1) { |x, _| found << x.name }
      found.should eq ["A"]
    end

    it "rejects a bad cell size and a radius beyond the cell" do
      expect_raises(ArgumentError) { Cn::Grid.new(NONE, 0.0) }
      expect_raises(ArgumentError) { Cn::Grid.new(NONE, NAN) }
      expect_raises(ArgumentError) { Cn::Grid.new(NONE, INF) }
      g = Cn::Grid.new(NONE, 1.0)
      expect_raises(ArgumentError, /exceeds/) { g.each_within(BS::Vec3::ZERO, 1.5) { |_, _| } }
      expect_raises(ArgumentError, /negative/) { g.each_within(BS::Vec3::ZERO, -1.0) { |_, _| } }
    end
  end

  describe ".between and .within" do
    it "includes a pair exactly on the cutoff and excludes one just beyond" do
      a = [BS::Atom.new("A", BS::Vec3.new(0.0, 0.0, 0.0))]
      b = [BS::Atom.new("B", BS::Vec3.new(5.0, 0.0, 0.0)), BS::Atom.new("C", BS::Vec3.new(5.0000001, 0.0, 0.0))]
      r = Cn.between(a, b, 5.0)
      r.size.should eq 1
      r[0].b.name.should eq "B"
      r[0].distance.should eq 5.0
    end

    it "agrees with comparing every pair on a protein, for several cutoffs" do
      s = cif("crystal/1UBQ.cif")
      atoms = s[0].chains[0].atoms
      [1.0, 3.5, 4.5, 8.0].each do |cutoff|
        expected = Set({String, String}).new
        atoms.each_with_index do |a, i|
          ((i + 1)...atoms.size).each do |j|
            b = atoms[j]
            next if a.parent.same?(b.parent)
            expected << {"#{a.serial}", "#{b.serial}"} if a.coord.distance(b.coord) <= cutoff
          end
        end
        got = Cn.within(atoms, cutoff).map { |c| {"#{c.a.serial}", "#{c.b.serial}"} }
        got.size.should eq got.to_set.size # each pair once
        got.to_set.should eq expected
      end
    end

    it "pairs atoms of one residue when asked" do
      s = cif("crystal/1PGA.cif")
      atoms = s[0].chains[0].atoms
      with_same = Cn.within(atoms, 1.6, skip_same_residue: false).size
      without = Cn.within(atoms, 1.6).size
      with_same.should be > without
    end

    it "orders results by the first atom, then distance" do
      a = [BS::Atom.new("A", BS::Vec3.new(0.0, 0.0, 0.0), serial: 1), BS::Atom.new("B", BS::Vec3.new(10.0, 0.0, 0.0), serial: 2)]
      b = [BS::Atom.new("X", BS::Vec3.new(3.0, 0.0, 0.0), serial: 3), BS::Atom.new("Y", BS::Vec3.new(1.0, 0.0, 0.0), serial: 4), BS::Atom.new("Z", BS::Vec3.new(11.0, 0.0, 0.0), serial: 5)]
      Cn.between(a, b, 4.0).map { |c| {c.a.serial, c.b.serial} }.should eq [{1, 4}, {1, 3}, {2, 5}]
    end

    it "does not pair an atom with itself when the sets overlap" do
      atoms = [BS::Atom.new("A", BS::Vec3.new(0.0, 0.0, 0.0)), BS::Atom.new("B", BS::Vec3.new(1.0, 0.0, 0.0))]
      Cn.between(atoms, atoms, 2.0).size.should eq 2 # A-B and B-A, no A-A
    end

    it "handles empty sets, a zero cutoff and rejects bad cutoffs" do
      Cn.between(NONE, NONE, 4.0).should be_empty
      Cn.within(NONE, 4.0).should be_empty
      a = [BS::Atom.new("A", BS::Vec3.new(1.0, 1.0, 1.0))]
      b = [BS::Atom.new("B", BS::Vec3.new(1.0, 1.0, 1.0))]
      Cn.between(a, b, 0.0).size.should eq 1 # coincident atoms at distance 0
      expect_raises(ArgumentError) { Cn.between(a, b, -1.0) }
      expect_raises(ArgumentError) { Cn.within(a, NAN) }
      expect_raises(ArgumentError) { Cn.between(a, b, INF) }
    end
  end

  describe "residue contacts" do
    it "counts the atom pairs and the closest distance of each residue pair" do
      s = cif("crystal/1UBQ.cif")
      ch = s[0].chains[0]
      r1 = ch[1]
      r2 = ch[2]
      list = Cn.residue_contacts(r1.atoms, r2.atoms, 1.5)
      list.size.should eq 1
      list[0].a.should be r1
      list[0].b.should be r2
      list[0].atom_pairs.should eq 1 # the peptide bond C(1)-N(2)
      list[0].min_distance.should be_close(r1["C"] - r2["N"], 1e-12)
      list[0].min_distance.should be < 1.5
    end

    it "lists residue pairs of one set once" do
      s = cif("crystal/1PGA.cif")
      atoms = s[0].chains[0].atoms.reject { |a| a.parent.water? }
      pairs = Cn.residue_pairs(atoms, 4.0)
      keys = pairs.map { |p| {p.a.object_id, p.b.object_id}.minmax }
      keys.uniq.size.should eq keys.size
      pairs.none? { |p| p.a.same?(p.b) }.should be_true
      pairs.sum(&.atom_pairs).should eq Cn.within(atoms, 4.0).size
    end
  end

  describe Bio::Structure::Interface do
    # Two spheres of radius R = r + probe at distance d overlap in a lens.
    # Each sphere loses the cap 2 pi R h with h = R - d / 2, so the buried
    # area of the pair is 4 pi R (R - d / 2).
    it "matches the analytic buried area of two overlapping spheres" do
      r = 1.7 + 1.4
      [3.0, 4.0, 5.5].each do |d|
        i = BS::Interface.between(one_atom_chain("A", 0.0), one_atom_chain("B", d))
        cap = 2 * Math::PI * r * (r - d / 2)
        # one test point stands for 4 pi R^2 / 960 = 0.126 A^2, so a small cap has an absolute error of a few of them
        tol = {cap * 0.02, 0.3}.max
        i.buried_area_a.should be_close(cap, tol)
        i.buried_area_b.should be_close(cap, tol)
        i.buried_area.should be_close(2 * cap, 2 * tol)
      end
    end

    it "buries nothing when the spheres do not touch, and has no contacts beyond the cutoff" do
      i = BS::Interface.between(one_atom_chain("A", 0.0), one_atom_chain("B", 6.3)) # 2R = 6.2
      i.buried_area.should eq 0.0
      i.contacts.should be_empty
      i.residues_a.should be_empty
      i.atom_pairs.should eq 0
    end

    it "marks contact residues even when they bury no area" do
      i = BS::Interface.between(one_atom_chain("A", 0.0), one_atom_chain("B", 6.5), cutoff: 7.0)
      i.buried_area.should eq 0.0
      i.contacts.size.should eq 1
      i.residues_a.size.should eq 1
      i.residues_b.size.should eq 1
    end

    it "gives different-element atoms their own radii" do
      # N (1.55) and O (1.52) with the 1.4 probe: R = 2.95 and 2.92; at d = 4 the caps are 2 pi R (R - x)
      d = 4.0
      ra = 2.95
      rb = 2.92
      x = (d * d + ra * ra - rb * rb) / (2 * d) # distance from A's centre to the lens plane
      cap_a = 2 * Math::PI * ra * (ra - x)
      cap_b = 2 * Math::PI * rb * (rb - (d - x))
      i = BS::Interface.between(one_atom_chain("A", 0.0, element: "N"), one_atom_chain("B", d, element: "O"))
      i.buried_area_a.should be_close(cap_a, {cap_a * 0.02, 0.3}.max)
      i.buried_area_b.should be_close(cap_b, {cap_b * 0.02, 0.3}.max)
    end

    it "ignores waters and hydrogens by default and counts them on request" do
      a = one_atom_chain("A", 0.0)
      b = BS::Chain.new("B")
      w = BS::Residue.new({"W", 1, ' '}, "HOH")
      w.add(BS::Atom.new("O", BS::Vec3.new(3.0, 0.0, 0.0), element: "O"))
      b.add(w)
      BS::Interface.between(a, b).buried_area.should eq 0.0
      BS::Interface.between(a, b, include_water: true).buried_area.should be > 0
      h = BS::Chain.new("H")
      hr = BS::Residue.new({" ", 1, ' '}, "LIG")
      hr.add(BS::Atom.new("H1", BS::Vec3.new(2.5, 0.0, 0.0), element: "H"))
      h.add(hr)
      BS::Interface.between(a, h).buried_area.should eq 0.0
      BS::Interface.between(a, h, include_hydrogen: true).buried_area.should be > 0
    end

    it "rejects an interface of a chain with itself" do
      a = one_atom_chain("A", 0.0)
      expect_raises(ArgumentError) { BS::Interface.between(a, a) }
    end

    it "finds the interface of the 3SSI dimer, symmetric between the two chains" do
      s = cif("crystal/3SSI-assembly1.cif")
      list = BS::Interface.find(s[0], points: 300)
      list.size.should eq 1
      i = list[0]
      i.buried_area.should be > 500.0
      i.buried_area.should be < 4000.0
      # the dimer has two-fold symmetry, so the partners bury about the same area and have about as many contacts
      (i.buried_area_a / i.buried_area_b).should be_close(1.0, 0.05)
      (i.residues_a.size - i.residues_b.size).abs.should be <= 3
      i.atom_pairs.should be > 50
      i.contacts.all? { |c| c.min_distance <= 5.0 }.should be_true
      # per-residue burial sums to the total
      i.buried.values.sum.should be_close(i.buried_area, 1e-6)
      i.residues_a.each { |r| i.buried_area_of(r).should be >= 0.0 }
      i.buried_area_of(s[0].chains[0].residues.find(&.water?) || s[0].chains[0].residues.first).should be >= 0.0
    end

    it "agrees with a coarser point count to within the sampling error" do
      s = cif("crystal/3SSI-assembly1.cif")
      a, b = s[0].chains[0], s[0].chains[1]
      fine = BS::Interface.between(a, b, points: 500).buried_area
      coarse = BS::Interface.between(a, b, points: 150).buried_area
      (coarse / fine).should be_close(1.0, 0.05)
    end

    it "finds no interface between chains that are far apart or only touch via excluded waters" do
      m = pair_model(one_atom_chain("A", 0.0), one_atom_chain("B", 50.0))
      BS::Interface.find(m).should be_empty
      BS::Interface.find(m, cutoff: 60.0).size.should eq 1
      wchain = BS::Chain.new("W")
      wres = BS::Residue.new({"W", 1, ' '}, "HOH")
      wres.add(BS::Atom.new("O", BS::Vec3.new(3.0, 0.0, 0.0), element: "O"))
      wchain.add(wres)
      wm = pair_model(one_atom_chain("A", 0.0), wchain)
      BS::Interface.find(wm).should be_empty
      BS::Interface.find(wm, include_water: true).size.should eq 1
    end
  end
end
