require "../../support/structure"

private def cas(s : BS::Structure) : Array(BS::Atom)
  s[0]["A"].residues.select(&.amino_acid?).map { |r| r["CA"] }
end

describe BS::CEAlign do
  ubq = BS::PDBFile.read_file(fixture_path("pdb", "1UBQ.pdb"))
  base = cas(ubq)
  rot = BS::Mat3.rotation(BS::Vec3.new(1, 2, 3), 1.1)
  move = BS::Transform.new(rot, BS::Vec3.new(30, -10, 5))

  it "aligns a structure with a rotated and translated copy of itself residue for residue" do
    copy = ubq.copy
    copy.transform!(move)
    r = BS::CEAlign.align(base, cas(copy))
    r.size.should eq 76
    r.pairs.should eq (0...76).map { |i| {i, i} }
    r.rmsd.should be < 1e-6
    # the transform maps the copy back onto the original
    cas(copy).each_with_index { |a, i| r.transform.apply(a.coord).close?(base[i].coord, 1e-5).should be_true }
  end

  it "aligns across a deletion with a gap" do
    copy = ubq.copy
    copy.transform!(move)
    (30..35).each { |n| copy[0]["A"].delete({" ", n, ' '}) }
    moving = cas(copy)
    moving.size.should eq 70
    r = BS::CEAlign.align(base, moving)
    r.size.should eq 70
    r.rmsd.should be < 1e-4
    # residue numbers of the pairs agree
    r.pairs.each { |(i, j)| moving[j].parent.seq_number.should eq base[i].parent.seq_number }
    r.pairs.map(&.first).should eq r.pairs.map(&.first).sort!.uniq!
  end

  it "tolerates noise and keeps the alignment consistent" do
    rng = Random.new(42)
    copy = ubq.copy
    copy.transform!(move)
    cas(copy).each { |a| a.coord = a.coord + BS::Vec3.new(rng.rand - 0.5, rng.rand - 0.5, rng.rand - 0.5) * 0.6 }
    r = BS::CEAlign.align(base, cas(copy))
    r.size.should be >= 70
    r.rmsd.should be < 0.6
    r.pairs.each_cons(2) { |(a, b)| (a[0] < b[0] && a[1] < b[1]).should be_true }
    fit = BS::Superposition.rmsd(r.pairs.map { |(i, _)| base[i].coord }, r.pairs.map { |(_, j)| r.transform.apply(cas(copy)[j].coord) })
    fit.should be_close(r.rmsd, 1e-9)
  end

  it "returns an ordered, self-consistent alignment for unrelated structures" do
    crn = cas(BS::PDBFile.read_file(fixture_path("pdb", "1CRN.pdb")))
    r = BS::CEAlign.align(base, crn)
    r.pairs.each_cons(2) { |(a, b)| (a[0] < b[0] && a[1] < b[1]).should be_true }
    r.pairs.each { |(i, j)| (0 <= i < base.size && 0 <= j < crn.size).should be_true }
    if r.size >= 3
      fit = BS::Superposition.rmsd(r.pairs.map { |(i, _)| base[i].coord }, r.pairs.map { |(_, j)| r.transform.apply(crn[j].coord) })
      fit.should be_close(r.rmsd, 1e-9)
    end
  end

  it "returns an empty alignment when no fragments match" do
    line = (0..14).map { |i| BS::Atom.new("CA", BS::Vec3.new(i * 3.8, 0, 0), element: "C") }
    zig = (0..14).map { |i| BS::Atom.new("CA", BS::Vec3.new(Math.cos(i * 1.0) * 6, Math.sin(i * 1.0) * 6, i * 1.5), element: "C") }
    r = BS::CEAlign.align(line, zig, d0: 0.001)
    r.size.should eq 0
    r.rmsd.should eq 0.0
  end

  it "rejects chains shorter than the window and bad windows" do
    short = base.first(5)
    expect_raises(ArgumentError, /at least 8/) { BS::CEAlign.align(short, base) }
    expect_raises(ArgumentError, /at least 8/) { BS::CEAlign.align(base, short) }
    expect_raises(ArgumentError, /window/) { BS::CEAlign.align(base, base, window: 2) }
    BS::CEAlign.align(short, base, window: 5).size.should be >= 5
  end

  it "can skip refinement, which leaves whole fragments only" do
    r = BS::CEAlign.align(base, base, refine: false)
    (r.size % 8).should eq 0
    r.size.should be >= 72
  end
end
