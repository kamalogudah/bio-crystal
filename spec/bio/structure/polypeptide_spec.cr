require "../../support/structure"

private def v(x, y, z)
  BS::Vec3.new(x, y, z)
end

private def deg(rad : Float64?) : Float64
  rad.not_nil! * 180 / Math::PI
end

describe BS::PolypeptideBuilder do
  helix = {-57.0, -47.0}
  strand = {-120.0, 130.0}

  it "recovers the backbone angles of an ideal helix and strand" do
    [{helix, "helix"}, {strand, "strand"}].each do |(phi_psi, name)|
      chain = build_backbone([phi_psi] * 8)
      pps = BS::PolypeptideBuilder.new.build(chain)
      pps.size.should eq 1
      pp = pps.first
      pp.size.should eq 8
      angles = pp.phi_psi
      angles[0][0].should be_nil
      angles.last[1].should be_nil
      (1...8).each { |i| deg(angles[i][0]).should be_close(phi_psi[0], 1e-6) }
      (0...7).each { |i| deg(angles[i][1]).should be_close(phi_psi[1], 1e-6) }
      pp.omega.size.should eq 7
      pp.omega.each { |w| deg(w).abs.should be_close(180.0, 1e-6) }
      pp.tau.each { |t| deg(t).should be_close(111.2, 1e-6) }
    end
  end

  it "reads the sequence from residue names" do
    chain = build_backbone([helix] * 3)
    chain.residues[1].as(BS::Residue).tap { |r| chain.delete(r.id) }
    names = %w[MET GLY SEC]
    c2 = BS::Chain.new("A")
    build_backbone([helix] * 3).residues.each_with_index do |r, i|
      n = BS::Residue.new(r.id, names[i])
      r.atoms.each { |a| n.add(a.copy) }
      c2.add(n)
    end
    BS::PolypeptideBuilder.new.build(c2).first.sequence.should eq "MGU"
  end

  it "splits at a gap by the C–N distance" do
    chain = build_backbone([helix] * 6)
    chain.delete({" ", 3, ' '})
    pps = BS::PolypeptideBuilder.new.build(chain)
    pps.map(&.size).should eq [2, 3]
    BS::PolypeptideBuilder.new(min_length: 3).build(chain).map(&.size).should eq [3]
    # a looser radius still separates a 4 Å gap
    BS::PolypeptideBuilder.new(radius: 2.0).build(chain).size.should eq 2
    # and a huge one joins them
    BS::PolypeptideBuilder.new(radius: 50.0).build(chain).map(&.size).should eq [5]
  end

  it "joins by CA–CA distance in the CA mode" do
    chain = build_backbone([helix] * 6)
    BS::PolypeptideBuilder.new(BS::PolypeptideBuilder::Mode::CaCa).build(chain).map(&.size).should eq [6]
    chain.delete({" ", 3, ' '})
    BS::PolypeptideBuilder.new(BS::PolypeptideBuilder::Mode::CaCa).build(chain).map(&.size).should eq [2, 3]
    BS::PolypeptideBuilder.new(BS::PolypeptideBuilder::Mode::CaCa).radius.should eq 4.3
    BS::PolypeptideBuilder.new.radius.should eq 1.8
  end

  it "breaks at waters and heterogens and at residues without backbone atoms" do
    chain = build_backbone([helix] * 5)
    water = BS::Residue.new({"W", 100, ' '}, "HOH")
    water.add(BS::Atom.new("O", v(0, 0, 0), element: "O"))
    chain.add(water)
    pps = BS::PolypeptideBuilder.new.build(chain)
    pps.map(&.size).should eq [5]
    chain["A".size == 1 ? 3 : 3].delete("C")
    BS::PolypeptideBuilder.new.build(chain).map(&.size).should eq [3, 2]
    BS::PolypeptideBuilder.new.build([] of BS::Residue).should be_empty
  end

  it "leaves phi, psi, and omega nil where atoms are missing" do
    chain = build_backbone([helix] * 4)
    chain[3].delete("N")
    pp = BS::PolypeptideBuilder.new(BS::PolypeptideBuilder::Mode::CaCa).build(chain).first
    pa = pp.phi_psi
    pa[2][0].should be_nil # needs N of residue 3
    pa[1][1].should be_nil
    pp.omega[1].should be_nil
    pp.tau[2].should be_nil
  end

  it "builds from a model or structure" do
    s = BS::PDBFile.read_file(fixture_path("pdb", "1UBQ.pdb"))
    pps = BS::PolypeptideBuilder.new.build(s)
    pps.size.should eq 1
    pps[0].sequence.should eq "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"
    BS::PolypeptideBuilder.new.build(s[0]).size.should eq 1
    BS::PolypeptideBuilder.new.build(BS::Structure.new("x")).should be_empty
    # the helix of ubiquitin (residues 23-34) has helical angles
    angles = pps[0].phi_psi
    (24..32).each do |n|
      phi, psi = angles[n - 1]
      deg(phi).should be_close(-62.0, 18.0)
      deg(psi).should be_close(-40.0, 18.0)
    end
    # the strand β1 (residues 2-6) is extended
    (3..5).each { |n| deg(angles[n - 1][0]).should be < -90 }
    pps[0].ca_atoms.size.should eq 76
    seq = pps[0].to_sequence("1UBQ")
    {seq.entry_id, seq.definition, seq.molecule_type, seq.seq.size}.should eq({"1UBQ", "A:1-76", "AA", 76})
    seq.seq.should eq pps[0].sequence
  end

  it "uses the selected type of a disordered residue" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    pp = BS::PolypeptideBuilder.new(BS::PolypeptideBuilder::Mode::CaCa, radius: 5.0).build(s[0]["A"])
    pp.size.should eq 1
    pp[0].sequence.should eq "GSSA"
  end
end

describe BS::Chi do
  it "measures chi1 of serine" do
    ser = BS::Residue.new({" ", 1, ' '}, "SER")
    [{"N", v(1.46, 0, 0)}, {"CA", v(0, 0, 0)}, {"CB", v(-0.5, 1.4, 0)}].each { |(n, p)| ser.add(BS::Atom.new(n, p, element: n[0].to_s)) }
    # OG at 60° from N about CA–CB: place it by rotation of N's side
    axis = (ser["CB"].coord - ser["CA"].coord).normalize
    n_dir = ser["N"].coord - ser["CA"].coord
    perp = n_dir - axis * n_dir.dot(axis)
    rot = BS::Mat3.rotation(axis, -60 * Math::PI / 180) # clockwise seen from CA toward CB is positive
    og = ser["CB"].coord + (rot * perp.normalize) * 1.4 + axis * 0.5
    ser.add(BS::Atom.new("OG", og, element: "O"))
    expected = BS::Vec3.dihedral(ser["N"].coord, ser["CA"].coord, ser["CB"].coord, og)
    chis = BS::Chi.angles(ser)
    chis.size.should eq 1
    chis[0].not_nil!.should be_close(expected, 1e-12)
    deg(chis[0]).abs.should be_close(60.0, 1e-6)
  end

  it "has one definition per torsion of each residue" do
    counts = {"ARG" => 5, "LYS" => 4, "MET" => 3, "GLU" => 3, "GLN" => 3, "ILE" => 2, "LEU" => 2, "PHE" => 2, "TRP" => 2,
              "TYR" => 2, "HIS" => 2, "ASP" => 2, "ASN" => 2, "PRO" => 2, "CYS" => 1, "SER" => 1, "THR" => 1, "VAL" => 1}
    counts.each { |name, n| BS::Chi::DEFS[name].size.should eq n }
    BS::Chi::DEFS.each_value { |defs| defs.each(&.size.should(eq(4))) }
  end

  it "is empty for glycine, alanine, and unknown residues, and nil for missing atoms" do
    gly = BS::Residue.new({" ", 1, ' '}, "GLY")
    BS::Chi.angles(gly).should be_empty
    BS::Chi.angles(BS::Residue.new({" ", 1, ' '}, "ALA")).should be_empty
    BS::Chi.angles(BS::Residue.new({" ", 1, ' '}, "XYZ")).should be_empty
    thr = BS::Residue.new({" ", 1, ' '}, "THR")
    BS::Chi.angles(thr).should eq [nil]
  end

  it "finds sensible chi1 values in ubiquitin" do
    s = BS::PDBFile.read_file(fixture_path("pdb", "1UBQ.pdb"))
    values = s[0]["A"].residues.select { |r| r.resname == "ILE" }.compact_map { |r| BS::Chi.angles(r)[0] }
    values.size.should be > 5
    # chi1 of most isoleucines is near a staggered rotamer (-60, 60, 180); one
    # outlier (Ile13, 126°) is in the file. The common rotamer, gauche-, is
    # negative: a sign error would make it +60.
    near = values.count { |c| [-60.0, 60.0, 180.0, -180.0].min_of { |t| (deg(c) - t).abs } < 20.0 }
    near.should be >= 5
    values.count { |c| (deg(c) + 60.0).abs < 20.0 }.should be >= 4
  end
end

describe BS::InternalCoordinates do
  it "round-trips a real chain, side chains included" do
    s = BS::PDBFile.read_file(fixture_path("pdb", "1CRN.pdb"))
    atoms = s[0]["A"].atoms
    ic = BS::InternalCoordinates.from_atoms(atoms)
    ic.size.should eq atoms.size
    rebuilt = ic.to_cartesian
    rebuilt.size.should eq atoms.size
    err = atoms.each_with_index.max_of { |a, i| a.coord.distance(rebuilt[i]) }
    err.should be < 1e-6
  end

  it "has bond lengths and angles of a real backbone" do
    chain = build_backbone([{-57.0, -47.0}] * 4)
    ic = BS::InternalCoordinates.from_atoms(chain.atoms)
    ic.entries.each do |e|
      e.distance.should be < 3.0
      e.distance.should be > 1.0
      e.angle.should be > 0.0
      e.angle.should be < Math::PI
    end
  end

  it "uses the same dihedral sign as Vec3.dihedral" do
    pts = [v(0, 0, 0), v(1.5, 0, 0), v(2.0, 1.4, 0.2), v(3.3, 1.9, -0.7), v(3.0, 3.1, 0.4), v(4.6, 3.5, 1.2)]
    ic = BS::InternalCoordinates.from_points(pts)
    ic.entries.each_with_index do |e, k|
      i = k + 3
      expected = BS::Vec3.dihedral(pts[i], pts[e.a], pts[e.b], pts[e.c])
      e.dihedral.should be_close(expected, 1e-9)
      e.distance.should be_close(pts[i].distance(pts[e.a]), 1e-12)
      e.angle.should be_close(BS::Vec3.angle(pts[i], pts[e.a], pts[e.b]), 1e-9)
    end
    ic.to_cartesian.zip(pts).each { |a, b| a.close?(b, 1e-9).should be_true }
  end

  it "reproduces degenerate input: collinear, repeated, and tiny sets" do
    line = (0..5).map { |i| v(i.to_f, 0, 0) }
    BS::InternalCoordinates.from_points(line).to_cartesian.zip(line).each { |a, b| a.close?(b, 1e-9).should be_true }
    off = line + [v(5, 1, 0), v(5, 1, 1)]
    BS::InternalCoordinates.from_points(off).to_cartesian.zip(off).each { |a, b| a.close?(b, 1e-9).should be_true }
    same = [v(1, 1, 1)] * 6
    BS::InternalCoordinates.from_points(same).to_cartesian.zip(same).each { |a, b| a.close?(b, 1e-9).should be_true }
    BS::InternalCoordinates.from_points([v(1, 2, 3)]).to_cartesian.should eq [v(1, 2, 3)]
    BS::InternalCoordinates.from_points([v(1, 2, 3), v(2, 2, 3)]).entries.should be_empty
    expect_raises(ArgumentError) { BS::InternalCoordinates.from_points([] of BS::Vec3) }
  end

  it "rejects entries that refer to later atoms" do
    ic = BS::InternalCoordinates.new([v(0, 0, 0), v(1, 0, 0), v(1, 1, 0)], [BS::InternalCoordinates::Entry.new(5, 1, 2, 1.0, 1.0, 0.0)])
    expect_raises(ArgumentError, /later atom/) { ic.to_cartesian }
  end
end
