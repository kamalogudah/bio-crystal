require "xml"
require "../../support/structure"

private def cas(s : BS::Structure, chain : String = "A") : Array(BS::Atom)
  s[0][chain].residues.select(&.amino_acid?).compact_map { |r| r["CA"]? }
end

private def circularly_permute(atoms : Array(BS::Atom), cut : Int32) : Array(BS::Atom)
  (atoms[cut..] + atoms[0...cut]).map(&.copy)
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
    r.tm_score.should be_close(1.0, 1e-6)
    r.z_score.should be > 5.0
    r.identity.should be_close(1.0, 1e-9)
    r.similarity.should be_close(1.0, 1e-9)
    r.circular_permutation?.should be_false
    r.blocks.size.should eq 1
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
    r.empty?.should be_true
    r.rmsd.should eq 0.0
    r.z_score.should eq 0.0
    r.blocks.should be_empty
  end

  it "rejects chains shorter than the window and bad parameters" do
    short = base.first(5)
    expect_raises(ArgumentError, /at least 8/) { BS::CEAlign.align(short, base) }
    expect_raises(ArgumentError, /at least 8/) { BS::CEAlign.align(base, short) }
    expect_raises(ArgumentError, /window/) { BS::CEAlign.align(base, base, window: 2) }
    expect_raises(ArgumentError, /max_gap/) { BS::CEAlign.align(base, base, max_gap: -1) }
    expect_raises(ArgumentError, /min_cp_length/) { BS::CEAlign.align_cp(base, base, min_cp_length: 0) }
    BS::CEAlign.align(short, base, window: 5).size.should be >= 5
  end

  it "can skip refinement, which leaves whole fragments only" do
    r = BS::CEAlign.align(base, base, refine: false)
    (r.size % 8).should eq 0
    r.size.should be >= 72
  end

  describe "fixed PDB benchmark and CE-CP" do
    it "matches RCSB CE alignment on 1UBQ:A vs 1NDD:A" do
      # RCSB Alignment API (ce, 2026-11-28): 74 pairs, RMSD 0.79 A, seq-id 0.57, TM 0.92 (on len 76)
      ubq_cif = cas(BS::MMCIFFile.read_file(fixture_path("structure", "crystal", "1UBQ.cif")))
      ndd_cif = cas(BS::MMCIFFile.read_file(fixture_path("structure", "alignment", "1NDD.cif")))
      r = BS::CEAlign.align(ubq_cif, ndd_cif)
      r.size.should eq 74
      r.rmsd.should be_close(0.79, 0.05)
      r.identity.should be_close(0.57, 0.02)
      r.z_score.should be > 5.0
      chain = r.to_afp_chain("1UBQ:A", "1NDD:A", ubq_cif, ndd_cif)
      chain.tm_score_1.should be_close(0.92, 0.02)
      chain.opt_length.should eq 74
      # Verify transform reproduces RMSD directly
      fit = BS::Superposition.rmsd(
        r.pairs.map { |(i, _)| ubq_cif[i].coord },
        r.pairs.map { |(_, j)| r.transform.apply(ndd_cif[j].coord) }
      )
      fit.should be_close(r.rmsd, 1e-9)
    end

    it "recovers an exact synthetic circular permutation of 1UBQ" do
      copy = ubq.copy
      copy.transform!(move)
      permuted = circularly_permute(cas(copy), 30)

      seq = BS::CEAlign.align(base, permuted)
      cp = BS::CEAlign.align_cp(base, permuted)

      seq.size.should be < 55
      cp.circular_permutation?.should be_true
      cp.blocks.size.should eq 2
      cp.size.should eq 76
      cp.rmsd.should be < 1e-5
      cp.tm_score.should be_close(1.0, 1e-5)

      # Every residue index of both chains appears at most once
      cp.pairs.map(&.[0]).uniq.size.should eq cp.size
      cp.pairs.map(&.[1]).uniq.size.should eq cp.size
      # Both blocks share the same rigid transform recovering original coords
      cp.blocks[0].transform.rotation.max_diff(cp.blocks[1].transform.rotation).should be < 1e-12
      cp.pairs.each do |(i, j)|
        cp.transform.apply(permuted[j].coord).close?(base[i].coord, 1e-4).should be_true
      end
    end

    it "detects the biological circular permutation between C2 domains 1RSY:A and 1RLW:A" do
      # RCSB Alignment API (2026-11-28):
      #   ce:    104 pairs, RMSD 1.98 A, TM 0.68
      #   ce-cp: 118 pairs, RMSD 1.97 A, TM 0.82
      rsy = cas(BS::MMCIFFile.read_file(fixture_path("structure", "alignment", "1RSY.cif")))
      rlw = cas(BS::MMCIFFile.read_file(fixture_path("structure", "alignment", "1RLW.cif")))

      seq = BS::CEAlign.align(rsy, rlw)
      cp = BS::CEAlign.align_cp(rsy, rlw)

      seq.circular_permutation?.should be_false
      cp.circular_permutation?.should be_true
      cp.blocks.size.should eq 2
      cp.size.should be > seq.size
      cp.size.should be >= 112
      cp.rmsd.should be < 2.2
      cp.tm_score.should be > seq.tm_score
      cp.tm_score.should be_close(0.82, 0.05)
      # No residue in either chain is used twice across the two CP blocks
      cp.pairs.map(&.[0]).uniq.size.should eq cp.size
      cp.pairs.map(&.[1]).uniq.size.should eq cp.size
      # Within each block, indices are strictly increasing
      cp.blocks.each do |blk|
        blk.pairs.each_cons(2) { |(x, y)| (x[0] < y[0] && x[1] < y[1]).should be_true }
      end
    end

    it "does not hallucinate a circular permutation on a non-permuted homolog" do
      ubq_cif = cas(BS::MMCIFFile.read_file(fixture_path("structure", "crystal", "1UBQ.cif")))
      ndd_cif = cas(BS::MMCIFFile.read_file(fixture_path("structure", "alignment", "1NDD.cif")))
      cp = BS::CEAlign.align_cp(ubq_cif, ndd_cif)
      cp.circular_permutation?.should be_false
      cp.blocks.size.should eq 1
      cp.size.should eq 74
      cp.rmsd.should be_close(0.79, 0.05)
    end
  end

  describe "AFPChain XML and CE text export" do
    it "exports well-formed AFPChain XML and CE text for CE and CE-CP" do
      rsy = cas(BS::MMCIFFile.read_file(fixture_path("structure", "alignment", "1RSY.cif")))
      rlw = cas(BS::MMCIFFile.read_file(fixture_path("structure", "alignment", "1RLW.cif")))
      cp = BS::CEAlign.align_cp(rsy, rlw)
      afp = cp.to_afp_chain("1RSY:A", "1RLW:A", rsy, rlw)

      xml_str = afp.to_xml
      doc = XML.parse(xml_str)
      root = doc.root.not_nil!
      root.name.should eq "AFPChain"
      root["method"].should eq "CE-CP"
      root["cp"].should eq "true"
      root["blockNum"].to_i.should eq 2
      root["optLength"].to_i.should eq cp.size
      root["totalRmsdOpt"].to_f.should be_close(cp.rmsd, 1e-3)

      blocks = root.children.select { |n| n.element? && n.name == "block" }
      blocks.size.should eq 2
      blocks.sum { |b| b.children.count { |n| n.element? && n.name == "eqr" } }.should eq cp.size
      blocks.each do |b|
        mat = b.children.find { |n| n.element? && n.name == "matrix" }.not_nil!
        sh = b.children.find { |n| n.element? && n.name == "shift" }.not_nil!
        mat["mat11"].to_f.should be_close(cp.transform.rotation[0, 0], 1e-5)
        sh["x"].to_f.should be_close(cp.transform.translation.x, 1e-5)
      end

      text = afp.to_ce_text(width: 60)
      text.should contain("Chain 1: 1RSY:A (Size=#{rsy.size})")
      text.should contain("Chain 2: 1RLW:A (Size=#{rlw.size})")
      text.should contain("Alignment length = #{cp.size}")
      text.should contain("Circular Permutation = yes (Blocks=2)")
      expect_raises(ArgumentError, /width/) { afp.to_ce_text(width: 0) }
    end
  end
end
