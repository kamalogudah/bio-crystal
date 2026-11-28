require "../../support/structure"

alias Chem = Bio::Structure::Chemistry

private def ccd_set : Hash(String, BS::CCD::Component)
  BS::CCD.parse(File.read(fixture_path("structure", "chemistry", "amino-acids-and-water.cif"))).to_h { |c| {c.id, c} }
end

private def cif(name : String) : BS::Structure
  BS::MMCIFFile.read_file(fixture_path("structure", name))
end

private def atom(name : String, x : Float64, y : Float64 = 0.0, z : Float64 = 0.0, element : String? = nil) : BS::Atom
  BS::Atom.new(name, BS::Vec3.new(x, y, z), element: element)
end

private def residue(resname : String, num : Int32, *atoms : BS::Atom, hetero : String = " ") : BS::Residue
  r = BS::Residue.new({hetero, num, ' '}, resname)
  atoms.each { |a| r.add(a) }
  r
end

describe Bio::Structure::Chemistry do
  describe ".bonds" do
    it "bonds atoms within the sum of covalent radii plus the tolerance, and no further" do
      # C-C: 0.76 + 0.76 + 0.45 = 1.97
      a = residue("LIG", 1, atom("C1", 0.0, element: "C"), atom("C2", 1.97, element: "C"), atom("C3", 4.0, element: "C"), hetero: "H_LIG")
      b = Chem.bonds(a.atoms)
      b.size.should eq 1
      b[0].a.name.should eq "C1"
      b[0].b.name.should eq "C2"
      b[0].distance.should eq 1.97
      b[0].order.should be_nil
      Chem.bonds(a.atoms, tolerance: 0.4).should be_empty  # 1.97 > 1.92
      Chem.bonds(a.atoms, tolerance: 2.3).size.should eq 2 # now C2-C3 at 2.03 and C1-C3 at 4.0 (limit 1.52 + 2.3)
    end

    it "uses the radius of each element" do
      # O-H: 0.66 + 0.31 + 0.45 = 1.42; S-S: 2.10 + 0.45 = 2.55, so 2.5 bonds
      r = residue("LIG", 1, atom("O", 0.0, element: "O"), atom("H", 1.42, element: "H"), atom("S1", 10.0, element: "S"), atom("S2", 12.5, element: "S"))
      names = Chem.bonds(r.atoms).map { |b| {b.a.name, b.b.name} }
      names.should eq [{"O", "H"}, {"S1", "S2"}]
    end

    it "skips pairs closer than the minimum distance and hydrogen pairs" do
      r = residue("LIG", 1, atom("C1", 0.0, element: "C"), atom("C2", 0.3, element: "C"), atom("H1", 5.0, element: "H"), atom("H2", 5.6, element: "H"))
      Chem.bonds(r.atoms).should be_empty
      Chem.bonds(r.atoms, min_distance: 0.0).size.should eq 1 # the C-C clash only: H-H is never bonded
    end

    it "gives no bonds for fewer than two atoms and rejects invalid tolerances or minimum distances" do
      Chem.bonds([] of BS::Atom).should be_empty
      Chem.bonds([atom("C", 0.0, element: "C")]).should be_empty
      expect_raises(ArgumentError) { Chem.bonds([atom("C", 0.0), atom("N", 1.0)], tolerance: -0.1) }
      expect_raises(ArgumentError) { Chem.bonds([atom("C", 0.0), atom("N", 1.0)], tolerance: Float64::NAN) }
      expect_raises(ArgumentError) { Chem.bonds([atom("C", 0.0), atom("N", 1.0)], min_distance: -0.1) }
    end

    it "bonds across residues (the peptide bond) and across a far grid cell boundary" do
      s = cif("crystal/1UBQ.cif")
      res = s[0].chains[0].residues.reject(&.water?)
      all = Chem.bonds(res)
      cross = all.count { |b| !b.a.parent.same?(b.b.parent) }
      cross.should eq 75 # 76 residues joined by 75 peptide bonds (C-N)
      all.select { |b| !b.a.parent.same?(b.b.parent) }.all? { |b| {b.a.name, b.b.name}.to_a.sort == ["C", "N"] }.should be_true
    end

    it "agrees with a brute-force comparison of all pairs on a protein" do
      s = cif("crystal/1PGA.cif")
      atoms = s[0].chains[0].atoms.reject { |a| a.parent.water? }
      expected = [] of {Int32, Int32}
      atoms.each_with_index do |a, i|
        ((i + 1)...atoms.size).each do |j|
          b = atoms[j]
          d = a.coord.distance(b.coord)
          expected << {i, j} if d >= 0.4 && d <= Chem::COVALENT_RADII[a.element.upcase] + Chem::COVALENT_RADII[b.element.upcase] + 0.45
        end
      end
      pos = {} of UInt64 => Int32
      atoms.each_with_index { |a, i| pos[a.object_id] = i }
      got = Chem.bonds(atoms).map { |b| {pos[b.a.object_id], pos[b.b.object_id]} }
      got.should eq expected
      got.size.should be > 400
    end
  end

  describe "bonds from the Chemical Component Dictionary" do
    comps = ccd_set

    it "reproduces the dictionary's heavy-atom bonds inside every residue of ubiquitin from coordinates alone" do
      s = cif("crystal/1UBQ.cif")
      checked = 0
      s[0].chains[0].residues.reject(&.water?).each do |r|
        comp = comps[r.resname]
        perceived = Chem.bonds(r.atoms).map { |b| {b.a.name, b.b.name}.to_a.sort }.sort
        listed = comp.bonds.compact_map do |cb|
          next unless r.has_atom?(cb.atom_1) && r.has_atom?(cb.atom_2)
          {cb.atom_1, cb.atom_2}.to_a.sort
        end.sort
        perceived.should eq(listed), "#{r.resname}#{r.seq_number}"
        checked += listed.size
      end
      checked.should eq 533 # intra-residue bonds of 602 atoms, as the dictionary lists them
    end

    it "assigns the dictionary's order to perceived bonds" do
      s = cif("crystal/1UBQ.cif")
      r = s[0].chains[0][1] # MET1
      bonds = Chem.assign_orders(Chem.bonds(r.atoms), comps)
      by = bonds.to_h { |b| { {b.a.name, b.b.name}.to_a.sort, b.order } }
      by[["C", "O"]].should eq BS::CCD::Order::Double
      by[["CA", "N"]].should eq BS::CCD::Order::Single
      bonds.all? { |b| !b.order.nil? }.should be_true
    end

    it "keeps the order of bonds the dictionary does not define (between residues, unknown residue)" do
      a = residue("XXX", 1, atom("C1", 0.0, element: "C"), atom("C2", 1.5, element: "C"))
      Chem.assign_orders(Chem.bonds(a.atoms), comps)[0].order.should be_nil
      s = cif("crystal/1UBQ.cif")
      two = [s[0].chains[0][1], s[0].chains[0][2]]
      inter = Chem.assign_orders(Chem.bonds(two), comps).select { |b| !b.a.parent.same?(b.b.parent) }
      inter.size.should eq 1
      inter[0].order.should be_nil
    end

    it "takes bonds straight from a component for the atoms a residue has" do
      s = cif("crystal/1UBQ.cif")
      r = s[0].chains[0][1]
      list = Chem.bonds(r, comps["MET"])
      list.size.should eq 7 # N-CA, CA-C, C-O, CA-CB, CB-CG, CG-SD, SD-CE (the file has no OXT or H)
      list.find { |b| b.includes?(r["O"]) }.not_nil!.order.should eq BS::CCD::Order::Double
      list[0].other(list[0].a).should be list[0].b
    end
  end

  describe "charges" do
    it "reads the formal charge a file states" do
      a = BS::Atom.new("ZN", BS::Vec3::ZERO, charge: "2+")
      Chem.stated_charge(a).should eq 2
      {"1-" => -1, "-1" => -1, "+2" => 2, "3" => 3, "0" => 0}.each do |text, value|
        Chem.stated_charge(BS::Atom.new("X", BS::Vec3::ZERO, charge: text)).should eq value
      end
      Chem.stated_charge(BS::Atom.new("X", BS::Vec3::ZERO)).should be_nil
      Chem.stated_charge(BS::Atom.new("X", BS::Vec3::ZERO, charge: "ab")).should be_nil
    end

    it "applies Henderson-Hasselbalch to a group" do
      Chem.group_charge(-1, 4.0, 4.0).should be_close(-0.5, 1e-12)
      Chem.group_charge(1, 10.0, 10.0).should be_close(0.5, 1e-12)
      Chem.group_charge(-1, 4.0, 5.0).should be_close(-10.0 / 11.0, 1e-12)
      Chem.group_charge(1, 10.0, 9.0).should be_close(10.0 / 11.0, 1e-12)
      Chem.group_charge(-1, 4.0, 14.0).should be < -0.9999
      Chem.group_charge(1, 10.0, 0.0).should be > 0.9999
    end

    it "gives the side-chain charge of ionizable residues only" do
      asp = residue("ASP", 1, atom("OD2", 0.0, element: "O"))
      lys = residue("LYS", 2, atom("NZ", 0.0, element: "N"))
      gly = residue("GLY", 3, atom("CA", 0.0, element: "C"))
      Chem.side_chain_charge(asp, 3.9).should be_close(-0.5, 1e-12)
      Chem.side_chain_charge(lys, 10.8).should be_close(0.5, 1e-12)
      Chem.side_chain_charge(gly, 7.0).should eq 0.0
      Chem.side_chain_charge(asp, 7.0, {"ASP" => 7.0}).should be_close(-0.5, 1e-12)
      Chem.side_chain_charge(asp, 7.0, {} of String => Float64).should eq 0.0
    end

    it "lists the groups with the atoms that carry them, termini included" do
      c = residue("ALA", 1, atom("N", 0.0, element: "N"), atom("O", 1.0, element: "O"))
      Chem.atom_charges(c, 7.0).should be_empty
      list = Chem.atom_charges(c, 7.0, n_terminus: true, c_terminus: true)
      list.map(&.[0]).should eq ["N", "O"]
      list[0][1].should be_close(1.0 / (1.0 + 10.0 ** (7.0 - 8.6)), 1e-12)
      list[1][1].should be_close(-1.0 / (1.0 + 10.0 ** (3.6 - 7.0)), 1e-12)
      with_oxt = residue("ALA", 1, atom("OXT", 0.0, element: "O"))
      Chem.atom_charges(with_oxt, 7.0, c_terminus: true)[0][0].should eq "OXT"
      Chem.atom_charges(c, 7.0, n_terminus: true, c_terminus: true, pka: {} of String => Float64).should be_empty
    end

    ubq = cif("crystal/1UBQ.cif")

    it "sums the charge of ubiquitin from its composition" do
      counts = ubq[0].chains[0].residues.reject(&.water?).map(&.resname).tally
      counts["LYS"].should eq 7
      counts["ARG"].should eq 4
      counts["ASP"].should eq 5
      counts["GLU"].should eq 6
      counts["HIS"].should eq 1
      counts["TYR"].should eq 1
      counts["CYS"]?.should be_nil
      expected = ->(ph : Float64) {
        7 * Chem.group_charge(1, 10.8, ph) + 4 * Chem.group_charge(1, 12.5, ph) + Chem.group_charge(1, 6.5, ph) +
        Chem.group_charge(1, 8.6, ph) + Chem.group_charge(-1, 3.6, ph) +
        5 * Chem.group_charge(-1, 3.9, ph) + 6 * Chem.group_charge(-1, 4.1, ph) + Chem.group_charge(-1, 10.1, ph)
      }
      {0.0, 3.0, 7.0, 10.0, 14.0}.each do |ph|
        Chem.net_charge(ubq[0].chains[0], ph: ph).should be_close(expected.call(ph), 1e-9)
      end
      Chem.net_charge(ubq[0], ph: 7.0).should be_close(expected.call(7.0), 1e-9)
      Chem.net_charge(ubq[0].chains[0], ph: 0.0).should be_close(13.0, 0.01) # K 7, R 4, H 1, N-terminus 1
    end

    it "moves the isoelectric point of ubiquitin with the pKa set, to about 6.6 for the Bjellqvist-style set" do
      pi = ->(pka : Hash(String, Float64)) {
        lo = 3.0
        hi = 11.0
        40.times do
          mid = (lo + hi) / 2
          if Chem.net_charge(ubq[0].chains[0], ph: mid, pka: pka) > 0
            lo = mid
          else
            hi = mid
          end
        end
        (lo + hi) / 2
      }
      default_pi = pi.call(Chem::PKA)
      # pKa values as recalled from the set used by ExPASy's pI calculator; the
      # pI it reports for ubiquitin (6.56) is also from memory.
      alt = {"N-term" => 7.0, "C-term" => 3.55, "ASP" => 4.05, "GLU" => 4.45, "HIS" => 5.98, "CYS" => 9.0, "TYR" => 10.0, "LYS" => 10.0, "ARG" => 12.0}
      alt_pi = pi.call(alt)
      alt_pi.should be_close(6.56, 0.3)
      default_pi.should be > alt_pi # the default set is more basic for the same protein
    end

    it "counts a terminus pair on each side of a chain break and ions by their charge" do
      mk = ->(num : Int32, x : Float64) { residue("ALA", num, atom("N", x, element: "N"), atom("C", x + 3.5, element: "C")) }
      # residues 1 and 2 joined (C(1) at 3.5, N(2) at 4.8: 1.3 Å), residue 3 far away
      chain = BS::Chain.new("A")
      chain.add(mk.call(1, 0.0))
      chain.add(mk.call(2, 4.8))
      chain.add(mk.call(3, 40.0))
      chain.add(residue("ZN", 100, atom("ZN", 80.0, element: "Zn"), hetero: "H_ZN"))
      n_pair = Chem.group_charge(1, 8.6, 7.0) + Chem.group_charge(-1, 3.6, 7.0)
      Chem.net_charge(chain, ph: 7.0).should be_close(2 * n_pair + 2.0, 1e-9) # two segments, plus Zn2+
    end
  end

  describe "entities" do
    it "finds one polypeptide and the waters in ubiquitin, like the file's own entity table" do
      s = cif("crystal/1UBQ.cif")
      list = Chem.entities(s[0])
      list.map(&.kind).should eq [Chem::EntityKind::Polypeptide, Chem::EntityKind::Water]
      list.map(&.id).should eq [1, 2]
      list[0].sequence.size.should eq 76
      list[0].instances.size.should eq 1
      list[1].instances.size.should eq 58
      list[0].polymer?.should be_true
      list[1].polymer?.should be_false
      list[0].residue_count.should eq 76
      list[0].chain_ids.should eq ["A"]
      # the file's entity table: type, number of molecules
      cat = BS::CIF.parse(File.read(fixture_path("structure", "crystal", "1UBQ.cif"))).first["entity"]
      table = cat.size.times.to_h { |r| {cat[r, "type"], cat[r, "pdbx_number_of_molecules"].to_i} }
      table["polymer"].should eq 1
      table["water"].should eq 58
    end

    it "groups the identical chains of a homodimer into one entity" do
      s = cif("crystal/3SSI-assembly1.cif")
      list = Chem.entities(s[0])
      poly = list.select(&.polymer?)
      poly.size.should eq 1
      poly[0].instances.size.should eq 2
      poly[0].chain_ids.size.should eq 2
      file = BS::CIF.parse(File.read(fixture_path("structure", "crystal", "3SSI-assembly1.cif"))).first["entity"]
      file.size.times.count { |r| file[r, "type"] == "polymer" }.should eq 1
    end

    it "treats the two strands of the palindromic Dickerson dodecamer as one DNA entity" do
      s = cif("chemistry/1BNA.cif")
      list = Chem.entities(s[0])
      dna = list.select(&.kind.dna?)
      dna.size.should eq 1
      dna[0].sequence.should eq "CGCGAATTCGCG"
      dna[0].instances.size.should eq 2
      list.last.kind.should eq Chem::EntityKind::Water
    end

    it "separates chains whose sequences differ even by one residue" do
      m = BS::Model.new(0)
      {"A" => %w[ALA GLY SER], "B" => %w[ALA GLY SER], "C" => %w[ALA GLY THR]}.each do |id, names|
        c = BS::Chain.new(id)
        names.each_with_index { |n, i| c.add(residue(n, i + 1, atom("CA", i * 3.8, element: "C"))) }
        m.add(c)
      end
      list = Chem.entities(m)
      list.size.should eq 2
      list[0].instances.size.should eq 2
      list[0].sequence.should eq "AGS"
      list[1].sequence.should eq "AGT"
    end

    it "classifies nucleic acids as DNA, RNA, or hybrid and ligands as non-polymers" do
      m = BS::Model.new(0)
      {"D" => %w[DA DC DG], "R" => %w[A C G], "H" => %w[DA C G]}.each do |id, names|
        c = BS::Chain.new(id)
        names.each_with_index { |n, i| c.add(residue(n, i + 1, atom("P", i * 6.0, element: "P"))) }
        m.add(c)
      end
      lig = BS::Chain.new("L")
      lig.add(residue("ATP", 1, atom("PG", 0.0, element: "P"), hetero: "H_ATP"))
      lig.add(residue("ATP", 2, atom("PG", 50.0, element: "P"), hetero: "H_ATP"))
      lig.add(residue("MG", 3, atom("MG", 100.0, element: "Mg"), hetero: "H_MG"))
      m.add(lig)
      list = Chem.entities(m)
      list.map(&.kind).should eq [Chem::EntityKind::DNA, Chem::EntityKind::RNA, Chem::EntityKind::Hybrid, Chem::EntityKind::NonPolymer, Chem::EntityKind::NonPolymer]
      list[3].sequence.should eq "ATP"
      list[3].instances.size.should eq 2
      list[4].sequence.should eq "MG"
    end

    it "joins bonded sugars into a branched entity and leaves a lone sugar a non-polymer" do
      m = BS::Model.new(0)
      c = BS::Chain.new("A")
      # two NAG residues 1.4 Å apart (O4-C1), a third far away, and a BMA bonded to the first pair
      c.add(residue("NAG", 1, atom("C1", 0.0, element: "C"), hetero: "H_NAG"))
      c.add(residue("NAG", 2, atom("O4", 1.4, element: "O"), hetero: "H_NAG"))
      c.add(residue("NAG", 3, atom("C1", 100.0, element: "C"), hetero: "H_NAG"))
      m.add(c)
      list = Chem.entities(m)
      list.map(&.kind).should eq [Chem::EntityKind::Branched, Chem::EntityKind::NonPolymer]
      list[0].sequence.should eq "NAG-NAG"
      list[0].instances[0].residues.size.should eq 2
      list[1].sequence.should eq "NAG"
    end

    it "treats a modified residue joined by a peptide bond as part of the polypeptide" do
      c = BS::Chain.new("A")
      c.add(residue("ALA", 1, atom("N", 0.0, element: "N"), atom("C", 3.5, element: "C")))
      c.add(residue("TPO", 2, atom("N", 4.8, element: "N"), atom("C", 8.3, element: "C"), hetero: "H_TPO"))
      c.add(residue("ALA", 3, atom("N", 9.6, element: "N"), atom("C", 13.1, element: "C")))
      m = BS::Model.new(0)
      m.add(c)
      list = Chem.entities(m)
      list.size.should eq 1
      list[0].sequence.should eq "AXA"
    end

    it "has no entities in an empty model" do
      Chem.entities(BS::Model.new(0)).should be_empty
    end
  end
end
