require "xml"
require "../../support/structure"

private def fatcat_cas(path : String, chain : String = "A") : Array(BS::Atom)
  s = BS::MMCIFFile.read_file(path)
  s[0][chain].residues.select(&.amino_acid?).compact_map { |r| r["CA"]? }
end

describe BS::FATCAT do
  ubq = fatcat_cas(fixture_path("structure", "crystal", "1UBQ.cif"))
  ndd = fatcat_cas(fixture_path("structure", "alignment", "1NDD.cif"))
  cll = fatcat_cas(fixture_path("structure", "alignment", "1CLL.cif"))
  prw = fatcat_cas(fixture_path("structure", "alignment", "1PRW.cif"))

  it "aligns a rigid homolog pair (1UBQ vs 1NDD) identically in rigid and flexible modes without spurious twists" do
    # RCSB Alignment API (fatcat-rigid, 2026-11-28): 74 pairs, RMSD 0.79 A, TM 0.92 (on len 76)
    rigid = BS::FATCAT.align_rigid(ubq, ndd)
    flex = BS::FATCAT.align_flexible(ubq, ndd)

    rigid.twists.should eq 0
    rigid.blocks.size.should eq 1
    rigid.size.should eq 74
    rigid.opt_rmsd.should be_close(0.79, 0.05)
    rigid.chain_rmsd.should be_close(rigid.opt_rmsd, 1e-9)
    rigid.p_value.should be < 1e-6

    flex.twists.should eq 0
    flex.blocks.size.should eq 1
    flex.size.should eq 74
    flex.opt_rmsd.should be_close(0.79, 0.05)

    afp = rigid.to_afp_chain("1UBQ:A", "1NDD:A", ubq, ndd, flexible: false)
    afp.tm_score_1.should be_close(0.92, 0.02)
  end

  it "detects the hinge twist in calmodulin (1CLL vs 1PRW) in flexible mode while staying rigid in rigid mode" do
    # RCSB Alignment API (2026-11-28):
    #   fatcat-flexible: 143 pairs, RMSD 2.12 A (1 twist across central linker)
    rigid = BS::FATCAT.align_rigid(cll, prw)
    flex = BS::FATCAT.align_flexible(cll, prw)

    rigid.twists.should eq 0
    rigid.blocks.size.should eq 1
    rigid.size.should be < 90

    flex.twists.should eq 1
    flex.blocks.size.should eq 2
    flex.size.should be >= 125
    flex.size.should be > rigid.size + 40
    flex.opt_rmsd.should be < 2.5
    # Global single-rigid-body RMSD over all aligned pairs is huge (> 10 A) because of the hinge bend
    flex.chain_rmsd.should be > 10.0
    flex.tm_score.should be > 0.75
    flex.p_value.should be < 1e-4

    # Verify each block's own transform reproduces its reported block RMSD
    flex.blocks.each do |blk|
      blk.size.should be >= 40
      fit = BS::Superposition.rmsd(
        blk.pairs.map { |(i, _)| cll[i].coord },
        blk.pairs.map { |(_, j)| blk.transform.apply(prw[j].coord) }
      )
      fit.should be_close(blk.rmsd, 1e-9)
    end
  end

  it "recovers exact per-domain transforms on a synthetic two-domain hinge motion" do
    # Build two copies of 1UBQ concatenated with a 6-residue linker; rotate domain 2 by 90 deg
    d1 = ubq.map(&.copy)
    offset = BS::Vec3.new(35.0, 0.0, 0.0)
    d2 = ubq.map do |a|
      c = a.copy
      c.coord = c.coord + offset
      c
    end
    ref_chain = d1 + d2

    t_global = BS::Transform.new(BS::Mat3.rotation(BS::Vec3.new(0, 1, 0), 0.7), BS::Vec3.new(10, -5, 3))
    hinge_rot = BS::Transform.new(BS::Mat3.rotation(BS::Vec3.new(0, 0, 1), Math::PI / 2.0), BS::Vec3.new(0, 20, 0))
    moving_d1 = d1.map do |a|
      c = a.copy
      c.coord = t_global.apply(c.coord)
      c
    end
    moving_d2 = d2.map do |a|
      c = a.copy
      c.coord = t_global.apply(hinge_rot.apply(c.coord))
      c
    end
    mov_chain = moving_d1 + moving_d2

    flex = BS::FATCAT.align_flexible(ref_chain, mov_chain)
    flex.twists.should eq 1
    flex.blocks.size.should eq 2
    flex.size.should be >= 148
    flex.opt_rmsd.should be < 1e-4
    flex.chain_rmsd.should be > 5.0
  end

  it "exports FATCAT text and AFPChain XML cleanly for multi-block flexible alignments" do
    flex = BS::FATCAT.align_flexible(cll, prw)
    afp = flex.to_afp_chain("1CLL:A", "1PRW:A", cll, prw, flexible: true)

    xml_str = afp.to_xml
    doc = XML.parse(xml_str)
    root = doc.root.not_nil!
    root.name.should eq "AFPChain"
    root["method"].should eq "FATCAT-flexible"
    root["twists"].to_i.should eq flex.twists
    root["blockNum"].to_i.should eq flex.blocks.size
    root["optLength"].to_i.should eq flex.size
    root["cp"].should eq "false"
    blocks = root.children.select { |n| n.element? && n.name == "block" }
    blocks.size.should eq 2

    txt = afp.to_fatcat_text(width: 60)
    txt.should contain("Align 1CLL:A #{cll.size} with 1PRW:A #{prw.size}")
    txt.should contain("Twists 1 ")
    txt.should contain("opt-equ #{flex.size}")
    txt.should contain("Block-num 2")
    # Block indicators '1' and '2' appear on match lines
    txt.should contain("11111")
    txt.should contain("22222")
    expect_raises(ArgumentError, /width/) { afp.to_fatcat_text(width: 0) }
  end

  it "handles empty AFP sets and rejects invalid arguments" do
    line = (0..14).map { |i| BS::Atom.new("CA", BS::Vec3.new(i * 3.8, 0, 0), element: "C") }
    zig = (0..14).map { |i| BS::Atom.new("CA", BS::Vec3.new(Math.cos(i * 1.0) * 6, Math.sin(i * 1.0) * 6, i * 1.5), element: "C") }
    empty = BS::FATCAT.align_rigid(line, zig, rmsd_cut: 0.0001)
    empty.empty?.should be_true
    empty.size.should eq 0
    empty.twists.should eq 0
    empty.p_value.should eq 1.0

    short = ubq.first(5)
    expect_raises(ArgumentError, /at least 8/) { BS::FATCAT.align_rigid(short, ubq) }
    expect_raises(ArgumentError, /fragment_length/) { BS::FATCAT.align_rigid(ubq, ndd, fragment_length: 2) }
    expect_raises(ArgumentError, /rmsd_cut/) { BS::FATCAT.align_rigid(ubq, ndd, rmsd_cut: 0.0) }
    expect_raises(ArgumentError, /max_twists/) { BS::FATCAT.align_flexible(ubq, ndd, max_twists: -1) }
    expect_raises(ArgumentError, /max_gap/) { BS::FATCAT.align_rigid(ubq, ndd, max_gap: -1) }
  end
end
