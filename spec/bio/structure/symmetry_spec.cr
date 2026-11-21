require "../../support/structure"

private def op(text)
  BS::SymmetryOperation.parse(text)
end

describe BS::SymmetryOperation do
  it "parses the xyz notation in every written form" do
    o = op("-x+1/2, y+1/2, -z")
    o.rotation.to_a.should eq([[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]])
    o.translation.close?(BS::Vec3.new(0.5, 0.5, 0.0)).should be_true
    op("1/2+X,y,-Z").translation.x.should eq 0.5
    op("x-y,x,z+1/6").rotation.row(0).to_a.should eq([1.0, -1.0, 0.0])
    op("2x,y,z").rotation[0, 0].should eq 2.0 # not crystallographic, but parsed
    op("x,y,z+0.25").translation.z.should eq 0.25
    op("+x,+y,+z").identity?.should be_true
    op("z,x,y").rotation.row(0).to_a.should eq([0.0, 0.0, 1.0])
  end

  it "writes the notation back, reading its own output" do
    ["x,y,z", "-x+1/2,-y,z+1/2", "-y,x-y,z+1/3", "y+3/4,x+1/4,-z+3/4", "-x,-y,-z", "x+2/3,y+1/3,z+1/3", "x,y,z+5/6"].each do |text|
      op(text).to_s.should eq text
    end
    op("-x+1,y,z").to_s.should eq "-x+1,y,z"                        # a whole lattice vector is kept as given
    op("x,y,z+0.1").to_s.should eq "x,y,z+0.1"                      # no short fraction: decimal
    BS::SymmetryOperation.new(BS::Mat3.zero).to_s.should eq "0,0,0" # a row with no terms still prints
  end

  it "rejects malformed text" do
    ["", "x,y", "x,y,z,w", "x,,z", "x,y,q", "x,y,1/0", "x,y,z+", "x,y,+", "x,y,z+-1", "x,y,1/", "x y z", "x,y,z;"].each do |bad|
      expect_raises(ArgumentError) { op(bad) }
    end
  end

  it "composes, inverts, and tests equality" do
    a = op("-x+1/2,-y,z+1/2")
    b = op("-x,y+1/2,-z+1/2")
    c = a.compose(b) # apply b, then a
    c.rotation.to_a.should eq([[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
    c.equivalent?(op("x+1/2,-y+1/2,-z")).should be_true # P212121's third axis, up to a lattice vector
    c.translation.close?(BS::Vec3.new(0.5, -0.5, 1.0)).should be_true
    a.compose(a.inverse).identity?.should be_true
    c.inverse.compose(c).identity?.should be_true
    op("-x,-y,-z").inverse.to_s.should eq "-x,-y,-z"
    op("-y,x,z+1/4").inverse.compose(op("-y,x,z+1/4")).identity?.should be_true
    a.close?(op("-x+1/2,-y,z+1/2")).should be_true
    a.close?(b).should be_false
    op("x,y,z+1").equivalent?(BS::SymmetryOperation.identity).should be_true
    op("x,y,z+1/2").equivalent?(BS::SymmetryOperation.identity).should be_false
    op("x,y,z+1").identity?.should be_false # a pure lattice translation is not the identity operation itself
    expect_raises(ArgumentError, /Singular/) { BS::SymmetryOperation.new(BS::Mat3.zero).inverse }
  end

  it "reports determinant, order, and crystallographic character" do
    op("-x,-y,z").determinant.should eq 1
    op("-x,-y,-z").determinant.should eq -1
    op("x,y,-z").determinant.should eq -1
    op("-y,x,z").order.should eq 4
    op("x-y,x,z").order.should eq 6
    op("-y,x-y,z").order.should eq 3
    op("-x,-y,z").order.should eq 2
    op("x,y,z").order.should eq 1
    op("-x,-y,z+1/2").order.should eq 2  # a screw: its square is a lattice translation
    op("x,y,z+1/2").order.should eq 2    # a lattice translation by half a cell: its square is a whole cell
    op("x,y,z+1/13").order.should be_nil # beyond 12 steps
    op("-y,x,z").crystallographic?.should be_true
    op("2x,y,z").crystallographic?.should be_false
    BS::SymmetryOperation.new(BS::Mat3.rotation(BS::Vec3.new(0, 0, 1), 0.3)).crystallographic?.should be_false
  end

  it "acts on fractional positions" do
    op("-x+1/2,y+1/2,-z").apply(BS::Vec3.new(0.1, 0.2, 0.3)).close?(BS::Vec3.new(0.4, 0.7, -0.3)).should be_true
  end

  it "converts to Cartesian coordinates for any cell" do
    cell = BS::Cell.new(20.0, 30.0, 40.0, 90.0, 100.0, 90.0)
    o = op("-x,y+1/2,-z")
    t = o.to_transform(cell)
    p = BS::Vec3.new(3.0, 4.0, 5.0)
    f = cell.to_fractional(p)
    t.apply(p).close?(cell.to_cartesian(o.apply(f)), 1e-9).should be_true
    # A rotation of a non-orthogonal cell is still a rigid motion in Cartesian space.
    t.rotation.det.should be_close(1.0, 1e-12)
    (t.rotation * t.rotation.transpose).max_diff(BS::Mat3.identity).should be < 1e-12
    # The identity of any cell is the identity transform.
    BS::SymmetryOperation.identity.to_transform(cell).rotation.max_diff(BS::Mat3.identity).should be < 1e-12
    # A mirror has determinant -1 in Cartesian space too.
    op("x,-y,z").to_transform(BS::Cell.new(10, 12, 14, 90, 110, 90)).rotation.det.should be_close(-1.0, 1e-12)
  end
end

describe BS::SpaceGroup do
  it "knows all 65 chiral groups and six others, each a group of the right size" do
    numbers = BS::SpaceGroup.known_numbers
    numbers.size.should eq 71
    numbers.uniq.size.should eq numbers.size
    chiral = [] of Int32
    numbers.each do |n|
      g = BS::SpaceGroup.find(n)
      g.closed?.should be_true
      g.multiplicity.should eq BS::SpaceGroup.expected_multiplicity(n).not_nil!
      g.operations.first.identity?.should be_true
      g.operations.map(&.to_s).uniq.size.should eq g.multiplicity
      chiral << n if g.chiral?
      g.operations.all?(&.crystallographic?).should be_true
    end
    # The Sohncke groups: 1 + 3-5, 16-24, 75-80, 89-98, 143-146, 149-155, 168-173, 177-182, 195-199, 207-214.
    expected = [1, 3, 4, 5] + (16..24).to_a + (75..80).to_a + (89..98).to_a + (143..146).to_a + (149..155).to_a + (168..173).to_a +
               (177..182).to_a + (195..199).to_a + (207..214).to_a
    chiral.sort.should eq expected.sort
    chiral.size.should eq 65
    (numbers - chiral).sort.should eq [2, 12, 14, 15, 61, 62]
  end

  it "has the multiplicities that macromolecular crystallography relies on" do
    {"P 1" => 1, "P 21" => 2, "C 2" => 4, "P 21 21 21" => 4, "C 2 2 21" => 8, "I 2 2 2" => 8, "F 2 2 2" => 16,
     "P 41 21 2" => 8, "I 41 2 2" => 16, "P 31 2 1" => 6, "R 3" => 9, "R 3 2" => 18, "P 61 2 2" => 12,
     "P 21 3" => 12, "F 4 3 2" => 96, "I 41 3 2" => 48, "P 43 3 2" => 24}.each do |name, n|
      BS::SpaceGroup.find(name).multiplicity.should eq n
    end
  end

  it "finds groups by symbol spelling and number" do
    a = BS::SpaceGroup.find("P 21 21 21")
    BS::SpaceGroup.find("P212121").should be a
    BS::SpaceGroup.find("p 21 21 21").should be a
    BS::SpaceGroup.find("P 2(1) 2(1) 2(1)").should be a
    BS::SpaceGroup.find("P_21_21_21").should be a
    BS::SpaceGroup.find(19).should be a
    BS::SpaceGroup.find("P 1 21 1").should be BS::SpaceGroup.find("P21")
    BS::SpaceGroup.find("C 1 2 1").should be BS::SpaceGroup.find("C2")
    BS::SpaceGroup.find("H 3").should be BS::SpaceGroup.find("R 3") # CRYST1 uses H for hexagonal axes
    BS::SpaceGroup.find("R 3 2 :H").should be BS::SpaceGroup.find("R32")
    BS::SpaceGroup.find("P 21/c").number.should eq 14
    BS::SpaceGroup.find?("P 21 21 2 A").should be_nil # a nonstandard setting is not guessed
    BS::SpaceGroup.find?("").should be_nil
    BS::SpaceGroup.find?(231).should be_nil
    BS::SpaceGroup.find?(0).should be_nil
    expect_raises(KeyError, /Unknown space group/) { BS::SpaceGroup.find("X 9") }
  end

  it "produces the published general positions for a few groups" do
    # P 21 21 21 (No. 19), P 31 2 1 (No. 152), and P 4 2 2 (No. 89), as listed by the wwPDB for
    # entries in these groups (spacegroup_table_spec.cr compares every group).
    ops = ->(name : String) { BS::SpaceGroup.find(name).operations.map(&.to_s).sort }
    ops.call("P 21 21 21").should eq ["-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2", "x,y,z", "x+1/2,-y+1/2,-z"].sort
    ops.call("P 31 2 1").should eq ["x,y,z", "-y,x-y,z+1/3", "-x+y,-x,z+2/3", "y,x,-z", "x-y,-y,-z+2/3", "-x,-x+y,-z+1/3"].sort
    ops.call("P 4 2 2").should eq ["x,y,z", "-x,-y,z", "-y,x,z", "y,-x,z", "x,-y,-z", "-x,y,-z", "y,x,-z", "-y,-x,-z"].sort
  end

  it "adds centering translations" do
    c2 = BS::SpaceGroup.find("C 2")
    c2.operations.map(&.to_s).sort.should eq ["-x+1/2,y+1/2,-z", "-x,y,-z", "x+1/2,y+1/2,z", "x,y,z"].sort
    f = BS::SpaceGroup.find("F 2 2 2").operations.select(&.rotation.max_diff(BS::Mat3.identity).<(1e-9))
    f.map(&.translation.to_a).sort.should eq [[0.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]]
    r = BS::SpaceGroup.find("R 3").operations.select(&.rotation.max_diff(BS::Mat3.identity).<(1e-9))
    r.size.should eq 3
    r.map { |o| o.translation.x }.map(&.round(6)).sort.should eq [0.0, 0.333333, 0.666667]
  end

  it "reports system, lattice, and chirality" do
    g = BS::SpaceGroup.find("P 21 21 21")
    {g.system, g.bravais, g.centering, g.chiral?, g.centrosymmetric?}.should eq({BS::CrystalSystem::Orthorhombic, BS::Bravais::OP, 'P', true, false})
    BS::SpaceGroup.find("R 3").bravais.should eq BS::Bravais::HR
    BS::SpaceGroup.find("C 2").bravais.should eq BS::Bravais::MC
    BS::SpaceGroup.find("F 4 3 2").bravais.should eq BS::Bravais::CF
    BS::SpaceGroup.find("P -1").centrosymmetric?.should be_true
    BS::SpaceGroup.find("P n m a").chiral?.should be_false
  end

  it "builds any group from explicit operations and closes them" do
    g = BS::SpaceGroup.from_operations([op("-x,-y,z"), op("-x,y,-z")], symbol: "P 2 2 2")
    g.multiplicity.should eq 4
    g.closed?.should be_true
    # A glide plane that is not in the table: P 2/c is built from its two generators.
    BS::SpaceGroup.from_operations([op("-x,y,-z+1/2"), op("-x,-y,-z")]).multiplicity.should eq 4
    # Explicitly listed operations that differ only by a lattice vector collapse.
    BS::SpaceGroup.from_operations([op("-x,y,-z"), op("-x+1,y,-z")]).multiplicity.should eq 2
    # Not a space group: an operation of infinite order in the lattice.
    expect_raises(ArgumentError, /more than 192/) { BS::SpaceGroup.from_operations([op("x,y,z+0.001"), op("-y,x,z")]).multiplicity }
  end

  it "detects a set that is not closed" do
    bad = BS::SpaceGroup.new(0, "?", 'P', [BS::SymmetryOperation.identity, op("-y,x,z")])
    bad.closed?.should be_false
    BS::SpaceGroup.new(0, "?", 'P', [op("-x,-y,z")]).closed?.should be_false # no identity
  end
end

describe BS::CrystalSystem do
  it "maps every space-group number, with boundaries at each range" do
    {1 => "Triclinic", 2 => "Triclinic", 3 => "Monoclinic", 15 => "Monoclinic", 16 => "Orthorhombic", 74 => "Orthorhombic",
     75 => "Tetragonal", 142 => "Tetragonal", 143 => "Trigonal", 167 => "Trigonal", 168 => "Hexagonal", 194 => "Hexagonal",
     195 => "Cubic", 230 => "Cubic"}.each do |n, name|
      BS::CrystalSystem.of_space_group(n).to_s.should eq name
    end
    expect_raises(ArgumentError, /out of range/) { BS::CrystalSystem.of_space_group(0) }
    expect_raises(ArgumentError, /out of range/) { BS::CrystalSystem.of_space_group(231) }
    expect_raises(ArgumentError, /out of range/) { BS::CrystalSystem.of_space_group(-3) }
  end
end

describe BS::Bravais do
  it "gives the fourteen lattices and rejects the rest" do
    all = [] of BS::Bravais
    {BS::CrystalSystem::Triclinic => "P", BS::CrystalSystem::Monoclinic => "PC", BS::CrystalSystem::Orthorhombic => "PCIF",
     BS::CrystalSystem::Tetragonal => "PI", BS::CrystalSystem::Trigonal => "R", BS::CrystalSystem::Hexagonal => "P",
     BS::CrystalSystem::Cubic => "PIF"}.each do |system, letters|
      letters.each_char { |c| all << BS::Bravais.of(system, c) }
    end
    all.uniq.size.should eq 14 # aP mP mC oP oC oI oF tP tI hR hP cP cI cF
    all.each { |b| b.points_per_cell.should be >= 1 }
    BS::Bravais::HR.system.should eq BS::CrystalSystem::Hexagonal
    BS::Bravais.of(BS::CrystalSystem::Orthorhombic, 'a').should eq BS::Bravais::OC # A, B, C face centering are one lattice
    BS::Bravais.of(BS::CrystalSystem::Monoclinic, 'I').should eq BS::Bravais::MC
    BS::Bravais.of(BS::CrystalSystem::Hexagonal, 'p').should eq BS::Bravais::HP
    [{BS::CrystalSystem::Tetragonal, 'F'}, {BS::CrystalSystem::Cubic, 'C'}, {BS::CrystalSystem::Triclinic, 'I'}, {BS::CrystalSystem::Hexagonal, 'R'},
     {BS::CrystalSystem::Monoclinic, 'F'}].each do |(system, c)|
      expect_raises(ArgumentError, /not a Bravais lattice/) { BS::Bravais.of(system, c) }
    end
  end

  it "counts lattice points per cell and lists centering vectors" do
    {BS::Bravais::AP => 1, BS::Bravais::OC => 2, BS::Bravais::CI => 2, BS::Bravais::HR => 3, BS::Bravais::CF => 4}.each do |b, n|
      b.points_per_cell.should eq n
      b.centering_vectors.size.should eq(n - 1)
    end
    BS::Bravais::HR.centering_vectors.map(&.to_a).should eq [[2.0 / 3, 1.0 / 3, 1.0 / 3], [1.0 / 3, 2.0 / 3, 2.0 / 3]]
  end
end
