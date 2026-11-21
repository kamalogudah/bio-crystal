require "../../support/structure"

private def v(x, y, z)
  BS::Vec3.new(x, y, z)
end

private def cell(a, b, c, al = 90.0, be = 90.0, ga = 90.0)
  BS::Cell.new(a.to_f, b.to_f, c.to_f, al.to_f, be.to_f, ga.to_f)
end

describe "unit-cell conversions" do
  it "matches closed forms for the special lattices" do
    cubic = cell(10, 10, 10)
    cubic.volume.should be_close(1000.0, 1e-9)
    cubic.to_cartesian(v(0.5, 0.25, 1.0)).close?(v(5, 2.5, 10), 1e-12).should be_true
    # Hexagonal axes: V = a^2 c sqrt(3)/2, and b lies at 120 degrees to a.
    hex = cell(4.0, 4.0, 7.0, 90, 90, 120)
    hex.volume.should be_close(16.0 * 7.0 * Math.sqrt(3) / 2, 1e-9)
    hex.to_cartesian(v(0, 1, 0)).close?(v(-2.0, 4.0 * Math.sqrt(3) / 2, 0.0), 1e-12).should be_true
    # Monoclinic (unique axis b): c leaves the xy plane by the angle beta.
    mono = cell(5, 6, 7, 90, 120, 90)
    c = mono.to_cartesian(v(0, 0, 1))
    c.x.should be_close(7 * Math.cos(2 * Math::PI / 3), 1e-12)
    c.y.should be_close(0.0, 1e-12)
    c.z.should be_close(7 * Math.sin(2 * Math::PI / 3), 1e-12)
    mono.volume.should be_close(5 * 6 * 7 * Math.sin(2 * Math::PI / 3), 1e-9)
    # Rhombohedral axes, 60 degrees: the volume of the primitive fcc cell is a^3 / sqrt(2)... (a^3 sqrt(1 - 3/4 + 2/8) = a^3 / sqrt(2)).
    cell(4, 4, 4, 60, 60, 60).volume.should be_close(64.0 / Math.sqrt(2), 1e-9)
  end

  it "puts a along x and b in the xy plane for every cell" do
    [cell(11, 13, 17, 80, 95, 70), cell(30, 20, 10, 100, 110, 120), cell(5, 5, 5, 60, 60, 60)].each do |c|
      m = c.orthogonalization
      m[1, 0].should eq 0.0
      m[2, 0].should eq 0.0
      m[2, 1].should eq 0.0
      m[0, 0].should be_close(c.a, 1e-12)
      c.to_cartesian(v(1, 0, 0)).norm.should be_close(c.a, 1e-9)
      c.to_cartesian(v(0, 1, 0)).norm.should be_close(c.b, 1e-9)
      c.to_cartesian(v(0, 0, 1)).norm.should be_close(c.c, 1e-9)
      (c.to_cartesian(v(0, 1, 0)).angle(c.to_cartesian(v(0, 0, 1))) * 180 / Math::PI).should be_close(c.alpha, 1e-9)
      (c.to_cartesian(v(1, 0, 0)).angle(c.to_cartesian(v(0, 0, 1))) * 180 / Math::PI).should be_close(c.beta, 1e-9)
      (c.to_cartesian(v(1, 0, 0)).angle(c.to_cartesian(v(0, 1, 0))) * 180 / Math::PI).should be_close(c.gamma, 1e-9)
    end
  end

  it "round-trips fractional and Cartesian coordinates, including far outside the cell" do
    [cell(11, 13, 17, 80, 95, 70), cell(50.84, 42.78, 29.91), cell(4, 4, 7, 90, 90, 120), cell(8, 9, 10, 30, 40, 50)].each do |c|
      [v(0, 0, 0), v(0.3, -0.2, 0.9), v(-5.5, 7.25, 100.125), v(1e-9, -1e-9, 1.0)].each do |f|
        c.to_fractional(c.to_cartesian(f)).close?(f, 1e-9).should be_true
      end
      m = c.orthogonalization * c.fractionalization
      m.max_diff(BS::Mat3.identity).should be < 1e-12
    end
  end

  it "keeps the volume as the determinant of the orthogonalization matrix" do
    [cell(11, 13, 17, 80, 95, 70), cell(3, 4, 5, 33, 44, 55), cell(6, 6, 6)].each do |c|
      c.orthogonalization.det.should be_close(c.volume, 1e-9 * c.volume)
    end
  end

  it "gives the metric tensor, and distances from it" do
    c = cell(11, 13, 17, 80, 95, 70)
    g = c.metric_tensor
    g[0, 0].should be_close(121.0, 1e-9)
    g[0, 1].should be_close(11 * 13 * Math.cos(70 * Math::PI / 180), 1e-9)
    g[0, 2].should be_close(11 * 17 * Math.cos(95 * Math::PI / 180), 1e-9)
    g[1, 2].should be_close(13 * 17 * Math.cos(80 * Math::PI / 180), 1e-9)
    g.det.should be_close(c.volume ** 2, 1e-6 * c.volume ** 2)
    f1 = v(0.1, 0.2, 0.3)
    f2 = v(0.7, -0.4, 1.3)
    c.distance(f1, f2).should be_close(c.to_cartesian(f1).distance(c.to_cartesian(f2)), 1e-9)
    c.distance(f1, f1).should eq 0.0
  end

  it "gives the reciprocal cell, which is its own inverse" do
    cubic = cell(10, 10, 10).reciprocal
    {cubic.a, cubic.b, cubic.c}.each(&.should(be_close(0.1, 1e-12)))
    {cubic.alpha, cubic.beta, cubic.gamma}.each(&.should(be_close(90.0, 1e-9)))
    hex = cell(4, 4, 7, 90, 90, 120).reciprocal
    hex.gamma.should be_close(60.0, 1e-9) # the reciprocal of 120 degrees
    hex.a.should be_close(1.0 / (4 * Math.sin(Math::PI / 3)), 1e-12)
    [cell(11, 13, 17, 80, 95, 70), cell(8, 9, 10, 30, 40, 50), cell(20, 30, 40, 90, 100, 90)].each do |c|
      back = c.reciprocal.reciprocal
      {back.a, back.b, back.c}.zip({c.a, c.b, c.c}).each { |x, y| x.should be_close(y, 1e-9) }
      {back.alpha, back.beta, back.gamma}.zip({c.alpha, c.beta, c.gamma}).each { |x, y| x.should be_close(y, 1e-9) }
      c.reciprocal.volume.should be_close(1.0 / c.volume, 1e-12)
    end
    s = cell(11, 13, 17, 80, 95, 70).plane_spacings
    s.each { |x| x.should be > 0 }
    sp = cell(10, 20, 30).plane_spacings
    {sp[0], sp[1], sp[2]}.zip({10.0, 20.0, 30.0}).each { |x, y| x.should be_close(y, 1e-9) }
  end

  it "wraps fractional coordinates into [0, 1)" do
    c = cell(10, 10, 10)
    c.wrap(v(1.25, -0.25, 3.0)).close?(v(0.25, 0.75, 0.0)).should be_true
    c.wrap(v(1.0, 0.0, -1.0)).close?(v(0.0, 0.0, 0.0)).should be_true
    c.wrap(v(-1e-17, 0.9999999999, 2.5)).x.should be < 1.0
    c.wrap(v(-1e-17, 0, 0)).x.should be >= 0.0
  end

  describe "degenerate and invalid cells" do
    it "rejects what is not a parallelepiped" do
      [
        cell(0, 10, 10), cell(10, -1, 10), cell(10, 10, Float64::NAN), cell(Float64::INFINITY, 1, 1),
        cell(10, 10, 10, 0, 90, 90), cell(10, 10, 10, 90, 180, 90), cell(10, 10, 10, 90, 90, 181), cell(10, 10, 10, -90, 90, 90),
        cell(10, 10, 10, 120, 120, 120), # three coplanar vectors: zero volume
        cell(10, 10, 10, 10, 50, 130),   # no solid angle has these face angles (130 - 50 > 10)
        cell(10, 10, 10, Float64::NAN, 90, 90),
      ].each do |c|
        c.valid?.should be_false
        expect_raises(ArgumentError, /Not a valid unit cell/) { c.to_cartesian(v(1, 1, 1)) }
        expect_raises(ArgumentError, /Not a valid unit cell/) { c.to_fractional(v(1, 1, 1)) }
        expect_raises(ArgumentError, /Not a valid unit cell/) { c.reciprocal }
      end
    end

    it "accepts the boundaries that are valid" do
      cell(10, 10, 10, 90, 90, 90).valid?.should be_true
      cell(1e-3, 1e3, 5, 89.999, 90.001, 90).valid?.should be_true
      cell(10, 10, 10, 60, 60, 60).valid?.should be_true      # the sum of angles may be below 360
      cell(10, 10, 10, 120, 120, 119.9).valid?.should be_true # just short of coplanar
      cell(10, 10, 10, 1, 1, 1).valid?.should be_true         # needle: valid but nearly degenerate
      cell(10, 10, 10, 179.9, 90, 90).valid?.should be_true
    end

    it "round-trips a needle-like cell only to a looser tolerance" do
      c = cell(10, 10, 10, 1.0, 1.0, 1.0)
      f = v(0.3, 0.4, 0.5)
      c.to_fractional(c.to_cartesian(f)).close?(f, 1e-6).should be_true
    end
  end

  describe "crystal systems and Bravais lattices" do
    it "checks each system's restrictions at the boundary of the tolerance" do
      cell(10, 10, 10).compatible_with?(BS::CrystalSystem::Cubic).should be_true
      cell(10, 10, 10.02).compatible_with?(BS::CrystalSystem::Cubic).should be_false # beyond 1e-3 relative
      cell(10, 10, 10.0009).compatible_with?(BS::CrystalSystem::Cubic).should be_true
      cell(10, 10, 10, 90, 90, 90.09).compatible_with?(BS::CrystalSystem::Cubic).should be_true # 0.1 degree
      cell(10, 10, 10, 90, 90, 90.2).compatible_with?(BS::CrystalSystem::Cubic).should be_false
      cell(10, 10, 10, 90, 90, 90.2).compatible_with?(BS::CrystalSystem::Cubic, angle_tol: 0.5).should be_true
      cell(10, 10, 12).compatible_with?(BS::CrystalSystem::Tetragonal).should be_true
      cell(10, 11, 12).compatible_with?(BS::CrystalSystem::Tetragonal).should be_false
      cell(10, 11, 12).compatible_with?(BS::CrystalSystem::Orthorhombic).should be_true
      cell(10, 11, 12, 90, 100, 90).compatible_with?(BS::CrystalSystem::Orthorhombic).should be_false
      cell(10, 11, 12, 90, 100, 90).compatible_with?(BS::CrystalSystem::Monoclinic).should be_true
      cell(10, 11, 12, 100, 90, 90).compatible_with?(BS::CrystalSystem::Monoclinic).should be_false # unique axis c is not accepted
      cell(10, 11, 12, 80, 95, 70).compatible_with?(BS::CrystalSystem::Triclinic).should be_true
      cell(4, 4, 7, 90, 90, 120).compatible_with?(BS::CrystalSystem::Hexagonal).should be_true
      cell(4, 4, 7, 90, 90, 60).compatible_with?(BS::CrystalSystem::Hexagonal).should be_false
      cell(4, 4, 7, 90, 90, 120).compatible_with?(BS::CrystalSystem::Trigonal).should be_true # hexagonal axes
      cell(4, 4, 4, 70, 70, 70).compatible_with?(BS::CrystalSystem::Trigonal).should be_true  # rhombohedral axes
      cell(4, 4, 5, 70, 70, 70).compatible_with?(BS::CrystalSystem::Trigonal).should be_false
      cell(4, 4, 4, 70, 70, 71).compatible_with?(BS::CrystalSystem::Trigonal).should be_false
    end

    it "reports the highest metric symmetry, without reducing the cell" do
      cell(10, 10, 10).metric_system.should eq BS::CrystalSystem::Cubic
      cell(4, 4, 7, 90, 90, 120).metric_system.should eq BS::CrystalSystem::Hexagonal
      cell(10, 10, 12).metric_system.should eq BS::CrystalSystem::Tetragonal
      cell(10, 11, 12).metric_system.should eq BS::CrystalSystem::Orthorhombic
      cell(10, 11, 12, 90, 101, 90).metric_system.should eq BS::CrystalSystem::Monoclinic
      cell(10, 11, 12, 80, 90, 90).metric_system.should eq BS::CrystalSystem::Triclinic # only unique axis b is recognised
      cell(10, 11, 12, 80, 95, 70).metric_system.should eq BS::CrystalSystem::Triclinic
      # A primitive cell of fcc is rhombohedral, not cubic, in these axes.
      cell(4, 4, 4, 60, 60, 60).metric_system.should eq BS::CrystalSystem::Triclinic
    end

    it "returns a Bravais lattice only for a cell that fits" do
      cell(10, 10, 10).bravais(BS::CrystalSystem::Cubic, 'F').should eq BS::Bravais::CF
      cell(10, 11, 12).bravais(BS::CrystalSystem::Orthorhombic, 'C').should eq BS::Bravais::OC
      cell(4, 4, 7, 90, 90, 120).bravais(BS::CrystalSystem::Trigonal, 'R').should eq BS::Bravais::HR
      expect_raises(ArgumentError, /is not Cubic/) { cell(10, 10, 11).bravais(BS::CrystalSystem::Cubic) }
      expect_raises(ArgumentError, /not a Bravais lattice/) { cell(10, 10, 10).bravais(BS::CrystalSystem::Cubic, 'C') }
    end

    it "prints the cell" do
      cell(10, 20, 30, 90, 100, 90).to_s.should eq "10.0 20.0 30.0 90.0 100.0 90.0 P 1"
    end
  end
end

describe BS::Lattice do
  it "lists lattice points per Bravais type" do
    BS::Lattice.points(2, 3, 4).size.should eq 24
    BS::Lattice.points(1, 1, 1).should eq [v(0, 0, 0)]
    BS::Lattice.points(2, 2, 2, BS::Bravais::CI).size.should eq 16
    BS::Lattice.points(2, 1, 3, BS::Bravais::CF).size.should eq 24
    BS::Lattice.points(1, 1, 1, BS::Bravais::HR).map(&.to_a).should eq [[0.0, 0.0, 0.0], [2.0 / 3, 1.0 / 3, 1.0 / 3], [1.0 / 3, 2.0 / 3, 2.0 / 3]]
    pts = BS::Lattice.points(3, 3, 3, BS::Bravais::OC)
    pts.map(&.to_a).uniq.size.should eq pts.size # no point twice
    expect_raises(ArgumentError, /at least 1/) { BS::Lattice.points(0, 1, 1) }
    expect_raises(ArgumentError, /at least 1/) { BS::Lattice.points(1, -2, 1) }
  end

  it "gives Cartesian lattice points" do
    c = cell(4, 4, 7, 90, 90, 120)
    pts = BS::Lattice.cartesian_points(c, 2, 2, 1)
    pts.size.should eq 4
    pts.last.close?(c.to_cartesian(v(1, 1, 0))).should be_true
  end

  it "copies a structure into a supercell" do
    s = BS::PDBFile.read(File.read(fixture_path("pdb", "1CRN.pdb")))
    atoms = s.atoms.size
    big = BS::Lattice.supercell(s, 2, 1, 3)
    big.atoms.size.should eq(atoms * 6)
    big[0].chains.map(&.id).should eq ["A", "A-2", "A-3", "A-4", "A-5", "A-6"]
    cell = s.cell.not_nil!
    # The copy translated by one c vector is that vector away, atom for atom.
    first = big[0]["A"].atoms
    shifted = big[0]["A-2"].atoms
    d = cell.to_cartesian(v(0, 0, 1))
    first.zip(shifted).all? { |a, b| (b.coord - a.coord).close?(d, 1e-9) }.should be_true
    big.cell.should eq s.cell
    expect_raises(ArgumentError, /at least 1/) { BS::Lattice.supercell(s, 0, 1, 1) }
    expect_raises(ArgumentError, /no unit cell/) { BS::Lattice.supercell(BS::Structure.new("x"), 1, 1, 1) }
  end
end
