require "digest/sha256"
require "../../support/structure"

private def crystal_fixture(name : String) : String
  File.read(fixture_path("structure", "crystal", name))
end

private def v(x, y, z)
  BS::Vec3.new(x, y, z)
end

# The operators of an entry's _pdbx_struct_oper_list as published: xyz text, matrix, vector.
private def published_operators(text : String)
  t = BS::CIF.parse(text).first["pdbx_struct_oper_list"]
  t.size.times.map do |r|
    num = ->(c : String) { t[r, c].to_f }
    m = BS::Mat3.new(num.call("matrix[1][1]"), num.call("matrix[1][2]"), num.call("matrix[1][3]"),
      num.call("matrix[2][1]"), num.call("matrix[2][2]"), num.call("matrix[2][3]"),
      num.call("matrix[3][1]"), num.call("matrix[3][2]"), num.call("matrix[3][3]"))
    {t[r, "symmetry_operation"], BS::Transform.new(m, v(num.call("vector[1]"), num.call("vector[2]"), num.call("vector[3]")))}
  end.to_a
end

describe BS::Symmetry do
  {"1AIE" => "P 4 2 2", "3SSI" => "P 31 2 1", "1UBQ" => "P 21 21 21", "1PGA" => "P 21 21 21"}.each do |id, symbol|
    it "reproduces the published Cartesian operators of #{id} (#{symbol}) from the cell and the xyz text" do
      text = crystal_fixture("#{id}.cif")
      s = BS::MMCIFFile.read(text)
      cell = s.cell.not_nil!
      cell.space_group.should eq symbol
      cell.valid?.should be_true
      group = BS::Symmetry.space_group(s)
      group.symbol.should eq symbol
      published_operators(text).each do |xyz, published|
        op = BS::SymmetryOperation.parse(xyz)
        computed = op.to_transform(cell)
        computed.rotation.max_diff(published.rotation).should be < 1e-6
        computed.translation.close?(published.translation, 1e-6).should be_true
        # Each published operator is an operator of the group, up to a lattice vector.
        group.operations.any?(&.equivalent?(op)).should be_true
      end
    end
  end

  it "uses the file's explicit operators in preference to a symbol" do
    text = <<-CIF
      data_x
      _cell.length_a 10
      _cell.length_b 12
      _cell.length_c 14
      _cell.angle_alpha 90
      _cell.angle_beta 90
      _cell.angle_gamma 90
      _symmetry.space_group_name_H-M 'P 21 21 2 A'
      loop_
      _space_group_symop.id
      _space_group_symop.operation_xyz
      1 x,y,z
      2 -x,-y,z
      3 -x+1/2,y+1/2,-z
      4 x+1/2,-y+1/2,-z
      loop_
      _atom_site.group_PDB
      _atom_site.id
      _atom_site.type_symbol
      _atom_site.label_atom_id
      _atom_site.label_comp_id
      _atom_site.auth_asym_id
      _atom_site.auth_seq_id
      _atom_site.Cartn_x
      _atom_site.Cartn_y
      _atom_site.Cartn_z
      ATOM 1 C CA ALA A 1 1.0 2.0 3.0
      CIF
    s = BS::MMCIFFile.read(text)
    s.symmetry_operations.size.should eq 4
    BS::SpaceGroup.find?("P 21 21 2 A").should be_nil
    g = BS::Symmetry.space_group(s)
    g.multiplicity.should eq 4
    g.closed?.should be_true
    g.symbol.should eq "P 21 21 2 A"
    BS::Symmetry.space_group(s.copy).multiplicity.should eq 4 # copying keeps the operators
  end

  it "reads the older _symmetry_equiv category and rejects a bad operator" do
    text = "data_x\nloop_\n_symmetry_equiv.id\n_symmetry_equiv.pos_as_xyz\n1 x,y,z\n2 -x,-y,-z\n"
    BS::MMCIFFile.read(text).symmetry_operations.map(&.to_s).should eq ["x,y,z", "-x,-y,-z"]
    err = expect_raises(Bio::ParseError, /Bad symmetry operation/) { BS::MMCIFFile.read("data_x\nloop_\n_space_group_symop.id\n_space_group_symop.operation_xyz\n1 x,y\n") }
    err.line_number.should eq 1
  end

  it "reports a structure without a cell or with an unknown group" do
    expect_raises(ArgumentError, /no unit cell/) { BS::Symmetry.space_group(BS::Structure.new("x")) }
    s = BS::Structure.new("x")
    s.cell = BS::Cell.new(10.0, 10.0, 10.0, 90.0, 90.0, 90.0, "P 21 21 2 A")
    expect_raises(KeyError, /SpaceGroup.from_operations/) { BS::Symmetry.space_group(s) }
  end

  describe ".mates" do
    it "finds the neighbouring copies the published tetramer is made of" do
      text = crystal_fixture("1AIE.cif")
      s = BS::MMCIFFile.read(text)
      mates = BS::Symmetry.mates(s, 4.0)
      mates.should_not be_empty
      mates.map(&.distance).should eq mates.map(&.distance).sort
      mates.all? { |m| m.distance > 0.0 && m.distance <= 4.0 }.should be_true
      mates.none? { |m| m.operation.identity? }.should be_true
      # Operators 2, 3, 4 of the published assembly are all among the contacts: same rotation, same translation.
      published = published_operators(text)[1..]
      published.each do |xyz, _|
        want = BS::SymmetryOperation.parse(xyz)
        mates.any?(&.operation.close?(want, 1e-9)).should be_true
      end
      # The Cartesian transform of a mate is what the cell and operator give.
      cell = s.cell.not_nil!
      mates.each { |m| m.transform.rotation.max_diff(m.operation.to_transform(cell).rotation).should be < 1e-12 }
    end

    it "finds the dimer partner of 3SSI across its two-fold axis" do
      text = crystal_fixture("3SSI.cif")
      s = BS::MMCIFFile.read(text)
      mates = BS::Symmetry.mates(s, 4.0)
      want = BS::SymmetryOperation.parse(published_operators(text)[1][0])
      mates.any?(&.operation.close?(want, 1e-9)).should be_true
    end

    it "grows with the cutoff, and is empty when nothing is near" do
      s = BS::MMCIFFile.read(crystal_fixture("1UBQ.cif"))
      small = BS::Symmetry.mates(s, 3.0).size
      mid = BS::Symmetry.mates(s, 4.5).size
      big = BS::Symmetry.mates(s, 8.0).size
      {small <= mid, mid <= big, big > small}.should eq({true, true, true})
      BS::Symmetry.mates(s, 0.01).should be_empty
      BS::Symmetry.mates(s, 0.0).should be_empty
      expect_raises(ArgumentError, /negative/) { BS::Symmetry.mates(s, -1.0) }
    end

    it "agrees with a brute-force search of every operator and translation" do
      full = BS::MMCIFFile.read(crystal_fixture("1PGA.cif"))
      # The first 20 residues keep the brute force quick; the molecule is smaller than a cell.
      s = BS::Structure.new("part")
      s.cell = full.cell
      chain = s.add(BS::Model.new(0)).add(BS::Chain.new("A"))
      full[0]["A"].residues.first(20).each { |r| chain.add(r.copy) }
      cell = s.cell.not_nil!
      group = BS::Symmetry.space_group(s)
      atoms = s[0].atoms
      coords = atoms.map(&.coord)
      cutoff = 4.0
      brute = Set(String).new
      group.operations.each do |op|
        (-2..2).each do |i|
          (-2..2).each do |j|
            (-2..2).each do |k|
              next if i == 0 && j == 0 && k == 0 && op.identity?
              t = op.translated(v(i, j, k)).to_transform(cell)
              near = coords.any? { |c| p = t.apply(c); coords.any? { |b| (b - p).norm2 <= cutoff * cutoff } }
              brute << [group.operations.index!(op), i, j, k].to_s if near
            end
          end
        end
      end
      found = BS::Symmetry.mates(s, cutoff).map { |m| [m.index, m.shift[0], m.shift[1], m.shift[2]].to_s }.to_set
      brute.should_not be_empty
      found.should eq brute
    end

    it "validates its arguments" do
      s = BS::MMCIFFile.read(crystal_fixture("1PGA.cif"))
      expect_raises(IndexError, /no model 5/) { BS::Symmetry.mates(s, 3.0, model: 5) }
      expect_raises(ArgumentError, /no unit cell/) { BS::Symmetry.mates(BS::Structure.new("x"), 3.0) }
      empty = BS::Structure.new("e")
      empty.cell = s.cell
      empty.add(BS::Model.new(0))
      BS::Symmetry.mates(empty, 5.0, space_group: BS::SpaceGroup.find("P 1")).should be_empty
    end

    it "builds a structure of the mates" do
      s = BS::MMCIFFile.read(crystal_fixture("1AIE.cif"))
      mates = BS::Symmetry.mates(s, 4.0)
      built = BS::Symmetry.build(s, mates)
      built.atoms.size.should eq(mates.size * s[0].atoms.size)
      built.chains.size.should eq mates.size
      built.cell.should eq s.cell
    end
  end

  describe ".unit_cell" do
    it "gives one copy per operator, each centred inside the home cell" do
      s = BS::MMCIFFile.read(crystal_fixture("3SSI.cif"))
      cell = s.cell.not_nil!
      copies = BS::Symmetry.unit_cell(s)
      copies.size.should eq 6
      atoms = s[0].atoms
      copies.each do |m|
        c = atoms.reduce(v(0, 0, 0)) { |sum, a| sum + cell.to_fractional(m.transform.apply(a.coord)) } / atoms.size
        {c.x, c.y, c.z}.each { |x| (x >= -1e-9 && x < 1.0 + 1e-9).should be_true }
      end
      # No two copies coincide.
      copies.map { |m| m.operation.to_s }.uniq.size.should eq 6
      BS::Symmetry.build(s, copies).atoms.size.should eq(6 * atoms.size)
    end

    it "gives the asymmetric unit itself in P 1" do
      s = BS::PDBFile.read(File.read(fixture_path("pdb", "1CRN.pdb")))
      s.cell = BS::Cell.new(40.0, 20.0, 25.0, 90.0, 90.0, 90.0, "P 1")
      copies = BS::Symmetry.unit_cell(s)
      copies.size.should eq 1
      copies[0].operation.identity?.should be_true
    end

    it "reports a missing cell, model, or atoms" do
      expect_raises(ArgumentError, /no unit cell/) { BS::Symmetry.unit_cell(BS::Structure.new("x")) }
      s = BS::MMCIFFile.read(crystal_fixture("1PGA.cif"))
      expect_raises(IndexError, /no model 3/) { BS::Symmetry.unit_cell(s, model: 3) }
      empty = BS::Structure.new("e")
      empty.cell = s.cell
      empty.add(BS::Model.new(0))
      expect_raises(ArgumentError, /no atoms/) { BS::Symmetry.unit_cell(empty, space_group: BS::SpaceGroup.find("P 1")) }
    end
  end
end

describe "provenance of the crystallography fixtures" do
  it "keeps the recorded bytes of every file under spec/fixtures/structure/crystal" do
    root = File.expand_path("../../..", __DIR__)
    section = File.read(File.join(root, "LICENSES", "provenance.md")).split("## Biological assemblies, DSSP, and crystallography (issue #50)", 2)[1]
    rows = section.scan(/^\|[^\n]*\| `(spec\/fixtures\/structure\/crystal\/[^`]+)` \| `([0-9a-f]{64})` \|$/m)
    paths = rows.map(&.[1])
    paths.uniq.size.should eq paths.size
    on_disk = Dir.glob(File.join(root, "spec", "fixtures", "structure", "crystal", "**", "*")).select { |p| File.file?(p) }.map { |p| Path[p].relative_to(Path[root]).to_s }
    paths.sort.should eq on_disk.sort
    rows.each { |r| Digest::SHA256.hexdigest(File.read(File.join(root, r[1]))).should eq r[2] }
  end
end
