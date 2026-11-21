require "../../support/structure"

private def v(x, y, z)
  BS::Vec3.new(x, y, z)
end

# Deterministic pseudo-random numbers in [-1, 1).
private class Lcg
  def initialize(@state : UInt64 = 12345_u64)
  end

  def next : Float64
    @state = @state &* 6364136223846793005_u64 &+ 1442695040888963407_u64
    ((@state >> 11).to_f64 / (1_u64 << 53).to_f64) * 2.0 - 1.0
  end
end

private def random_points(n, seed = 1_u64, scale = 10.0)
  r = Lcg.new(seed)
  Array.new(n) { v(r.next * scale, r.next * scale, r.next * scale) }
end

describe "Vec3" do
  it "does arithmetic" do
    (v(1, 2, 3) + v(4, 5, 6)).should eq v(5, 7, 9)
    (v(1, 2, 3) - v(4, 5, 6)).should eq v(-3, -3, -3)
    (-v(1, -2, 3)).should eq v(-1, 2, -3)
    (v(1, 2, 3) * 2).should eq v(2, 4, 6)
    (v(2, 4, 6) / 2).should eq v(1, 2, 3)
    v(1, 0, 0).cross(v(0, 1, 0)).should eq v(0, 0, 1)
    v(1, 2, 3).dot(v(4, 5, 6)).should eq 32.0
    v(3, 4, 0).norm.should eq 5.0
    v(1, 1, 1).distance(v(2, 2, 2)).should be_close(Math.sqrt(3), 1e-15)
    v(1, 2, 3)[2].should eq 3.0
    expect_raises(IndexError) { v(1, 2, 3)[3] }
  end

  it "rejects the zero vector where a direction is needed" do
    expect_raises(ArgumentError) { v(0, 0, 0).normalize }
    expect_raises(ArgumentError) { v(0, 0, 0).angle(v(1, 0, 0)) }
  end

  it "measures angles" do
    BS::Vec3.angle(v(1, 0, 0), v(0, 0, 0), v(0, 1, 0)).should be_close(Math::PI / 2, 1e-15)
    BS::Vec3.angle(v(1, 0, 0), v(0, 0, 0), v(-1, 0, 0)).should be_close(Math::PI, 1e-7)
    # a nearly parallel pair must not give NaN through rounding
    v(1, 1e-9, 0).angle(v(1, 0, 0)).nan?.should be_false
  end

  it "measures signed dihedrals in the IUPAC sense" do
    b = v(0, 0, 0)
    c = v(1, 0, 0)
    a = v(0, 1, 0)
    # looking from b to c, a clockwise turn of the far bond is positive
    BS::Vec3.dihedral(a, b, c, v(1, 0, 1)).should be_close(Math::PI / 2, 1e-12)
    BS::Vec3.dihedral(a, b, c, v(1, 0, -1)).should be_close(-Math::PI / 2, 1e-12)
    BS::Vec3.dihedral(a, b, c, v(1, 1, 0)).should be_close(0.0, 1e-12)           # cis
    BS::Vec3.dihedral(a, b, c, v(1, -1, 0)).abs.should be_close(Math::PI, 1e-12) # trans
    BS::Vec3.dihedral(v(1, 0, 0), v(0, 0, 0), v(0, 1, 0), v(0, 1, 1)).should be_close(-Math::PI / 2, 1e-12)
    # 60° exactly
    d = v(1, Math.cos(Math::PI / 3), Math.sin(Math::PI / 3))
    BS::Vec3.dihedral(a, b, c, d).should be_close(Math::PI / 3, 1e-12)
    expect_raises(ArgumentError, /collinear/) { BS::Vec3.dihedral(v(0, 0, 0), v(1, 0, 0), v(2, 0, 0), v(2, 1, 0)) }
  end
end

describe "Mat3" do
  it "multiplies, transposes, and takes determinants" do
    m = BS::Mat3.new(1, 2, 3, 4, 5, 6, 7, 8, 10)
    m.det.should be_close(-3.0, 1e-12)
    (m * BS::Mat3.identity).max_diff(m).should eq 0.0
    m.transpose.transpose.max_diff(m).should eq 0.0
    (m * v(1, 0, 0)).should eq v(1, 4, 7)
    expect_raises(ArgumentError) { BS::Mat3.new(1, 2, 3) }
  end

  it "builds rotations about an axis" do
    r = BS::Mat3.rotation(v(0, 0, 1), Math::PI / 2)
    (r * v(1, 0, 0)).close?(v(0, 1, 0), 1e-15).should be_true
    r.det.should be_close(1.0, 1e-15)
    (r * r.transpose).max_diff(BS::Mat3.identity).should be_close(0.0, 1e-15)
  end

  it "decomposes by SVD, including singular and zero matrices" do
    cases = [
      BS::Mat3.new(1, 2, 3, 4, 5, 6, 7, 8, 9),      # rank 2
      BS::Mat3.new(1, 0, 0, 2, 0, 0, 0, 0, 0),      # rank 1
      BS::Mat3.zero,                                # rank 0
      BS::Mat3.new(0, 0, 0, 0, 3, 0, 0, 0, -2),     # needs reordering
      BS::Mat3.new(1e-8, 0, 0, 0, 1e8, 0, 0, 0, 1), # wide dynamic range
      BS::Mat3.new(2, -1, 0, -1, 2, -1, 0, -1, 2),
    ]
    cases.each do |a|
      u, s, vv = a.svd
      d = BS::Mat3.new(s.x, 0, 0, 0, s.y, 0, 0, 0, s.z)
      scale = {a.m.max_of(&.abs), 1.0}.max
      (u * d * vv.transpose).max_diff(a).should be < 1e-9 * scale
      (u * u.transpose).max_diff(BS::Mat3.identity).should be < 1e-9
      (vv * vv.transpose).max_diff(BS::Mat3.identity).should be < 1e-9
      (s.x >= s.y && s.y >= s.z && s.z >= 0).should be_true
    end
    BS::Mat3.new(1, 2, 3, 4, 5, 6, 7, 8, 9).svd[1].z.should be < 1e-12
    BS::Mat3.new(2, -1, 0, -1, 2, -1, 0, -1, 2).svd[1].to_a.each_with_index do |sv, i|
      sv.should be_close([2 + Math.sqrt(2), 2.0, 2 - Math.sqrt(2)][i], 1e-12)
    end
  end

  it "diagonalizes symmetric matrices" do
    values, vectors = BS.symmetric_eigen([[2.0, 1.0], [1.0, 2.0]])
    values[0].should be_close(3.0, 1e-12)
    values[1].should be_close(1.0, 1e-12)
    (vectors[0][0].abs).should be_close(1 / Math.sqrt(2), 1e-12)
  end
end

describe "Transform" do
  it "applies, composes, and inverts" do
    t = BS::Transform.new(BS::Mat3.rotation(v(1, 1, 0), 0.7), v(1, 2, 3))
    p = v(0.3, -4, 5)
    t.inverse.apply(t.apply(p)).close?(p, 1e-12).should be_true
    u = BS::Transform.new(BS::Mat3.rotation(v(0, 1, 1), -0.2), v(-1, 0, 2))
    t.compose(u).apply(p).close?(t.apply(u.apply(p)), 1e-12).should be_true
  end
end

describe BS::Superposition do
  rot = BS::Mat3.rotation(v(1, 2, 3), 0.8)
  shift = v(10, -5, 3)

  {kabsch: ->(a : Array(BS::Vec3), b : Array(BS::Vec3)) { BS::Superposition.kabsch(a, b) },
   qcp:    ->(a : Array(BS::Vec3), b : Array(BS::Vec3)) { BS::Superposition.qcp(a, b) }}.each do |name, fit|
    describe name.to_s do
      it "recovers an exact rigid motion" do
        moving = random_points(30)
        fixed = moving.map { |p| rot * p + shift }
        r = fit.call(fixed, moving)
        r.rmsd.should be_close(0.0, 1e-6)
        r.rotation.max_diff(rot).should be < 1e-9
        r.translation.close?(shift, 1e-8).should be_true
        moving.each_with_index { |p, i| r.transform.apply(p).close?(fixed[i], 1e-7).should be_true }
      end

      it "returns a proper rotation for a mirror image" do
        fixed = [v(1, 0, 0), v(0, 2, 0), v(0, 0, 3), v(0, 0, 0)]
        mirrored = fixed.map { |p| v(-p.x, p.y, p.z) }
        r = fit.call(fixed, mirrored)
        r.rotation.det.should be_close(1.0, 1e-9)
        r.rmsd.should be > 0.1
        (r.rotation * r.rotation.transpose).max_diff(BS::Mat3.identity).should be < 1e-9
      end

      it "gives the analytic RMSD of a one-dimensional misfit" do
        # differences 0, 0, 0.3 along the only axis: rmsd = sqrt(var) = sqrt(0.02)
        r = fit.call([v(-1, 0, 0), v(0, 0, 0), v(1, 0, 0)], [v(-1, 0, 0), v(0, 0, 0), v(1.3, 0, 0)])
        r.rmsd.should be_close(Math.sqrt(0.02), 1e-9)
      end

      it "handles collinear and coplanar sets" do
        line = [v(0, 0, 0), v(1, 0, 0), v(2, 0, 0), v(3, 0, 0)]
        up = line.map { |p| v(0, p.x, 0) }
        r = fit.call(line, up)
        r.rmsd.should be_close(0.0, 1e-6)
        r.rotation.det.should be_close(1.0, 1e-9)
        flat = [v(1, 0, 0), v(0, 2, 0), v(-1, 0, 0), v(0, -2, 0), v(0.5, 0.5, 0)]
        flipped = flat.map { |p| v(p.x, -p.y, 0) } # a mirror image in the plane is a rotation of 180°
        fit.call(flat, flipped).rmsd.should be_close(0.0, 1e-6)
      end

      it "returns the identity for identical sets" do
        pts = random_points(10, 5_u64)
        r = fit.call(pts, pts)
        r.rmsd.should be_close(0.0, 1e-6)
        r.rotation.max_diff(BS::Mat3.identity).should be < 1e-9
      end

      it "rejects bad input" do
        expect_raises(ArgumentError, /differ in size/) { fit.call([v(0, 0, 0)] * 4, [v(0, 0, 0)] * 3) }
        expect_raises(ArgumentError, /At least 3/) { fit.call([v(0, 0, 0)] * 2, [v(0, 0, 0)] * 2) }
      end
    end
  end

  it "agrees between Kabsch and QCP on noisy data" do
    r = Lcg.new(7_u64)
    moving = random_points(50, 3_u64)
    fixed = moving.map { |p| rot * p + shift + v(r.next * 0.5, r.next * 0.5, r.next * 0.5) }
    k = BS::Superposition.kabsch(fixed, moving)
    q = BS::Superposition.qcp(fixed, moving)
    k.rmsd.should be > 0.05
    q.rmsd.should be_close(k.rmsd, 1e-9)
    q.rotation.max_diff(k.rotation).should be < 1e-8
    # RMSD of the transformed set matches the reported one
    BS::Superposition.rmsd(fixed, moving.map { |p| k.transform.apply(p) }).should be_close(k.rmsd, 1e-12)
    # and no random rotation beats it
    1.upto(20) do |i|
      alt = BS::Transform.new(BS::Mat3.rotation(v(i, 1, 2), 0.05 * i), k.translation)
      BS::Superposition.rmsd(fixed, moving.map { |p| alt.apply(p) }).should be >= k.rmsd
    end
  end

  it "computes the RMSD with no fitting" do
    BS::Superposition.rmsd([v(0, 0, 0), v(1, 0, 0)], [v(0, 0, 0), v(1, 2, 0)]).should be_close(Math.sqrt(2.0), 1e-15)
    expect_raises(ArgumentError) { BS::Superposition.rmsd([] of BS::Vec3, [] of BS::Vec3) }
  end

  it "superimposes atoms and moves entities, alternate locations included" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    moving = s.copy
    t = BS::Transform.new(rot, shift)
    moving.transform!(t)
    moving[0]["A"][2]["CB"].as(BS::DisorderedAtom).children.each_value { |a| a.coord.should_not eq s[0]["A"][2]["CB"].as(BS::DisorderedAtom).children[a.altloc].coord }
    fixed_atoms = s[0].atoms.select { |a| a.parent.id[0] == " " }
    moving_atoms = moving[0].atoms.select { |a| a.parent.id[0] == " " }
    {:kabsch, :qcp}.each do |method|
      sup = BS::Superimposer.new(fixed_atoms, moving_atoms, method: method)
      sup.rms.should be_close(0.0, 1e-6)
      copy = moving.copy
      sup.apply(copy)
      copy.atoms(true).zip(s.atoms(true)).each { |a, b| a.coord.close?(b.coord, 1e-6).should be_true }
    end
    expect_raises(ArgumentError, /Unknown superposition/) { BS::Superimposer.new(fixed_atoms, moving_atoms, method: :nope) }
  end
end
