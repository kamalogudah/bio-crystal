require "../../support/structure"

private def v(x, y, z)
  BS::Vec3.new(x, y, z)
end

private class Rng
  def initialize(@s : UInt64 = 99_u64)
  end

  def next : Float64
    @s = @s &* 6364136223846793005_u64 &+ 1442695040888963407_u64
    ((@s >> 11).to_f64 / (1_u64 << 53).to_f64) * 2.0 - 1.0
  end
end

private def points(n, seed = 1_u64, scale = 20.0)
  r = Rng.new(seed)
  Array.new(n) { v(r.next * scale, r.next * scale, r.next * scale) }
end

private def carbon(x, y, z, name = "C")
  BS::Atom.new(name, v(x, y, z), element: "C")
end

describe BS::KDTree do
  it "matches brute force for radius queries, including points exactly on the radius" do
    pts = points(500)
    # exact lattice points to exercise the boundary
    pts.concat((0..4).flat_map { |i| (0..4).map { |j| v(i.to_f * 2, j.to_f * 2, 0.0) } })
    tree = BS::KDTree.new(pts)
    r = Rng.new(5_u64)
    40.times do
      q = v(r.next * 20, r.next * 20, r.next * 5)
      [0.0, 1.0, 2.0, 5.5, 12.0, 100.0].each do |radius|
        expected = pts.each_index.select { |i| pts[i].distance2(q) <= radius * radius }.to_a
        tree.radius(q, radius).sort.should eq expected
      end
    end
    tree.radius(v(0, 0, 0), 2.0).sort.should contain(500) # lattice point (0,0,0) is distance 0
    tree.radius(v(1, 0, 0), 1.0).size.should be >= 2      # (0,0,0) and (2,0,0) on the radius
  end

  it "finds the nearest point, with ties broken by the lower index" do
    pts = points(300, 8_u64)
    tree = BS::KDTree.new(pts)
    r = Rng.new(2_u64)
    30.times do
      q = v(r.next * 25, r.next * 25, r.next * 25)
      i, d = tree.nearest(q).not_nil!
      best = pts.each_index.min_by { |k| {pts[k].distance2(q), k} }
      i.should eq best
      d.should be_close(pts[best].distance(q), 1e-12)
    end
    twin = BS::KDTree.new([v(1, 0, 0), v(-1, 0, 0), v(1, 0, 0)])
    twin.nearest(v(0, 0, 0)).not_nil![0].should eq 0
  end

  it "lists pairs once" do
    pts = points(120, 4_u64, 8.0)
    pairs = BS::KDTree.new(pts).pairs(3.0).sort
    expected = [] of {Int32, Int32}
    pts.size.times { |i| (i + 1...pts.size).each { |j| expected << {i, j} if pts[i].distance(pts[j]) <= 3.0 } }
    pairs.should eq expected
  end

  it "handles empty, single, duplicate, and collinear point sets" do
    empty = BS::KDTree.new([] of BS::Vec3)
    empty.radius(v(0, 0, 0), 5.0).should be_empty
    empty.nearest(v(0, 0, 0)).should be_nil
    empty.pairs(1.0).should be_empty
    BS::KDTree.new([v(1, 1, 1)]).radius(v(1, 1, 1), 0.0).should eq [0]
    dup = BS::KDTree.new(Array.new(40) { v(2, 2, 2) })
    dup.radius(v(2, 2, 2), 0.0).size.should eq 40
    line = BS::KDTree.new(Array.new(100) { |i| v(i.to_f, 0, 0) })
    line.radius(v(50, 0, 0), 2.5).sort.should eq [48, 49, 50, 51, 52]
  end

  it "rejects negative radii" do
    expect_raises(ArgumentError) { BS::KDTree.new([v(0, 0, 0)]).radius(v(0, 0, 0), -1.0) }
  end
end

describe BS::NeighborSearch do
  s = BS::PDBFile.read_file(fixture_path("pdb", "1UBQ.pdb"))
  atoms = s[0].atoms
  ns = BS::NeighborSearch.new(atoms)

  it "finds atoms, residues, chains, models, and structures around a point" do
    center = s[0]["A"][10]["CA"]
    brute = atoms.select { |a| a.coord.distance(center.coord) <= 6.0 }
    found = ns.search(center.coord, 6.0)
    found.size.should eq brute.size
    found.map(&.object_id).to_set.should eq brute.map(&.object_id.as(UInt64)).to_set
    residues = ns.search(center.coord, 6.0, 'R')
    residues.map(&.object_id).uniq!.size.should eq residues.size
    residues.size.should eq brute.map(&.parent.object_id).uniq!.size
    ns.search(center.coord, 6.0, 'C').size.should eq 1
    ns.search(center.coord, 6.0, 'M').size.should eq 1
    ns.search(center.coord, 6.0, 'S').size.should eq 1
    ns.search(center.coord, 0.5, 'A').should eq [center]
    expect_raises(ArgumentError, /Unknown level/) { ns.search(center.coord, 6.0, 'X') }
  end

  it "finds close pairs at each level without self pairs" do
    pairs = ns.search_all(3.5)
    brute = 0
    atoms.each_with_index { |a, i| (i + 1...atoms.size).each { |j| brute += 1 if a.coord.distance(atoms[j].coord) <= 3.5 } }
    pairs.size.should eq brute
    pairs.none? { |(a, b)| a.same?(b) }.should be_true
    rpairs = ns.search_all(3.5, 'R')
    rpairs.none? { |(a, b)| a.same?(b) }.should be_true
    rpairs.map { |(a, b)| {a.object_id, b.object_id}.minmax }.uniq!.size.should eq rpairs.size
    # residues 1 and 2 are bonded neighbours
    rpairs.any? { |(a, b)| {a.as(BS::Residue).seq_number, b.as(BS::Residue).seq_number}.minmax == {1, 2} }.should be_true
  end

  it "searches an empty atom list" do
    BS::NeighborSearch.new([] of BS::Atom).search(v(0, 0, 0), 5.0).should be_empty
  end
end

describe BS::SASA do
  it "gives 4π(r+probe)² for a lone atom whatever the point count" do
    [1, 7, 100, 960].each do |n|
      a = carbon(0, 0, 0)
      BS::SASA.compute([a], points: n).should be_close(4 * Math::PI * 3.1 ** 2, 1e-9)
      a.sasa.not_nil!.should be_close(4 * Math::PI * 3.1 ** 2, 1e-9)
    end
    BS::SASA.compute([carbon(0, 0, 0)], probe: 0.0).should be_close(4 * Math::PI * 1.7 ** 2, 1e-9)
  end

  it "matches the analytic area of two overlapping spheres" do
    # each sphere R = 1.7 + 1.4 = 3.1 loses a cap of height R - d/2
    d = 3.0
    r = 3.1
    each = 4 * Math::PI * r * r - 2 * Math::PI * r * (r - d / 2)
    a = carbon(0, 0, 0)
    b = carbon(d, 0, 0)
    total = BS::SASA.compute([a, b], points: 20000)
    total.should be_close(2 * each, 2 * each * 0.003)
    a.sasa.not_nil!.should be_close(each, each * 0.004)
    # separated spheres do not interact
    BS::SASA.compute([carbon(0, 0, 0), carbon(6.2, 0, 0)], points: 50).should be_close(2 * 4 * Math::PI * r * r, 1e-9)
  end

  it "gives zero for a buried atom" do
    center = carbon(0, 0, 0)
    phi = (1 + Math.sqrt(5)) / 2
    shell = [] of BS::Atom
    [{0, 1, phi}, {0, -1, phi}, {0, 1, -phi}, {0, -1, -phi}].each do |(x, y, z)|
      [{x, y, z}, {y, z, x}, {z, x, y}].each { |(i, j, k)| shell << carbon(i * 1.0, j * 1.0, k * 1.0) }
    end
    shell.each do |a|
      scale = 1.5 / a.coord.norm
      a.coord = a.coord * scale
    end
    BS::SASA.compute(shell + [center], points: 500)
    center.sasa.should eq 0.0
  end

  it "sums to residues and the total, and uses element radii" do
    s = BS::PDBFile.read_file(fixture_path("pdb", "1CRN.pdb"))
    atoms = s[0].atoms
    total = BS::SASA.compute(atoms, points: 200)
    total.should be_close(atoms.sum(&.sasa.not_nil!), 1e-9)
    s[0]["A"].residues.sum(&.sasa.not_nil!).should be_close(total, 1e-6)
    # crambin is a small compact protein: a few thousand Å² (sanity range, not a reference value)
    total.should be > 2500
    total.should be < 4200
    # a higher point count changes the estimate only slightly
    BS::SASA.compute(atoms, points: 1000).should be_close(total, total * 0.03)
    # buried atoms exist
    atoms.count { |a| a.sasa == 0.0 }.should be > 20
    # the van der Waals surface (probe 0) is larger than the solvent-accessible one for a compact protein
    BS::SASA.compute(atoms, probe: 0.0).should be > total
    BS::SASA.radius(BS::Atom.new("XX", v(0, 0, 0), element: "Xx")).should eq BS::SASA::DEFAULT_RADIUS
    BS::SASA.radius(carbon(0, 0, 0), {"C" => 2.5}).should eq 2.5
  end

  it "rejects bad parameters and handles no atoms" do
    expect_raises(ArgumentError, /Probe/) { BS::SASA.compute([carbon(0, 0, 0)], probe: -1.0) }
    expect_raises(ArgumentError, /at least 1/) { BS::SASA.sphere_points(0) }
    BS::SASA.compute([] of BS::Atom).should eq 0.0
  end

  it "spreads sphere points over the sphere" do
    pts = BS::SASA.sphere_points(1000)
    pts.each(&.norm.should(be_close(1.0, 1e-12)))
    mean = pts.reduce(BS::Vec3::ZERO) { |a, p| a + p } / pts.size
    mean.norm.should be < 1e-3
  end
end

private def residue_with(id, ca : BS::Vec3, cb : BS::Vec3? = nil)
  r = BS::Residue.new({" ", id, ' '}, "ALA")
  r.add(BS::Atom.new("CA", ca, element: "C"))
  r.add(BS::Atom.new("CB", cb, element: "C")) if cb
  r
end

describe BS::Exposure do
  it "counts CB half-spheres exactly" do
    rs = [
      residue_with(1, v(0, 0, 0), v(0, 0, 1.5)),
      residue_with(2, v(0, 0, 5)),  # up
      residue_with(3, v(0, 0, -5)), # down
      residue_with(4, v(5, 0, 0)),  # on the plane: down
      residue_with(5, v(0, 0, 20)), # beyond 13 Å
      residue_with(6, v(0, 0, 13)), # exactly on the radius: counted, up
    ]
    res = BS::Exposure.half_sphere(rs, radius: 13.0)
    res[0].not_nil!.up.should eq 2
    res[0].not_nil!.down.should eq 2
    res[0].not_nil!.contacts.should eq 4
    # residues without CB and without N, C have no direction
    res[1].should be_nil
  end

  it "uses the bisector of the chain for the CA variant" do
    rs = [
      residue_with(1, v(2.12, 2.12, 0)),
      residue_with(2, v(0, 0, 0)),
      residue_with(3, v(-2.12, 2.12, 0)),
      residue_with(4, v(0, -5, 0)),
      residue_with(5, v(0, 5, 0)),
    ]
    res = BS::Exposure.half_sphere(rs, direction: BS::Exposure::Direction::CA)
    res[1].not_nil!.up.should eq 1 # (0,-5,0), away from the bend
    res[1].not_nil!.down.should eq 3
    res[0].should be_nil # chain terminus
    res[4].should be_nil
  end

  it "builds a pseudo CB for glycine from N, CA, and C" do
    chain = build_backbone([{-57.0, -47.0}] * 5)
    res = BS::Exposure.half_sphere(chain.residues, radius: 20.0)
    res.all?(Nil).should be_false
    res.each(&.not_nil!.contacts.should(eq(4)))
  end

  it "gives sane totals on a real structure" do
    s = BS::PDBFile.read_file(fixture_path("pdb", "1UBQ.pdb"))
    rs = s[0]["A"].residues.select(&.amino_acid?)
    res = BS::Exposure.half_sphere(rs)
    res.size.should eq 76
    res.compact.size.should eq 76
    # the up and down counts of a residue add to the number of CA within 13 Å
    cas = rs.map(&.["CA"].coord)
    rs.each_index do |i|
      brute = cas.each_index.count { |j| j != i && cas[j].distance(cas[i]) <= 13.0 }
      res[i].not_nil!.contacts.should eq brute
    end
  end
end

describe BS::ResidueDepth do
  it "gives r + probe for a lone atom" do
    r = residue_with(1, v(0, 0, 0))
    d = BS::ResidueDepth.compute([r], points: 50)
    d[r].depth.should be_close(3.1, 1e-9)
    d[r].ca_depth.not_nil!.should be_close(3.1, 1e-9)
  end

  it "orders buried atoms below surface ones" do
    r = BS::Residue.new({" ", 1, ' '}, "ALA")
    5.times do |i|
      5.times do |j|
        5.times do |k|
          name = "C#{i}#{j}#{k}"
          r.add(BS::Atom.new(name, v(i * 1.5, j * 1.5, k * 1.5), element: "C"))
        end
      end
    end
    center = r["C222"]
    corner = r["C000"]
    surface = BS::SASA.surface_points(r.atoms, points: 100)
    tree = BS::KDTree.new(surface)
    dc = tree.nearest(center.coord).not_nil![1]
    dk = tree.nearest(corner.coord).not_nil![1]
    dc.should be > dk
    dc.should be > 4.0
    # the residue depth is the mean of its atom depths
    d = BS::ResidueDepth.compute([r], points: 100)
    expected = r.atoms.sum { |a| tree.nearest(a.coord).not_nil![1] } / r.atoms.size
    d[r].depth.should be_close(expected, 1e-9)
    d[r].ca_depth.should be_nil
  end

  it "skips empty residues and handles none" do
    empty = BS::Residue.new({" ", 1, ' '}, "ALA")
    full = residue_with(2, v(0, 0, 0))
    r = BS::ResidueDepth.compute([empty, full], points: 20)
    r.has_key?(empty).should be_false
    expect_raises(ArgumentError) { BS::ResidueDepth.compute([empty]) }
  end
end
