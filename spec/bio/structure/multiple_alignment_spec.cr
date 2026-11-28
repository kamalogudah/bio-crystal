require "xml"
require "../../support/structure"

private def msa_cas(path : String, chain : String = "A") : Array(BS::Atom)
  s = BS::MMCIFFile.read_file(path)
  s[0][chain].residues.select(&.amino_acid?).compact_map { |r| r["CA"]? }
end

describe BS::MultipleAlignment do
  ubq = msa_cas(fixture_path("structure", "crystal", "1UBQ.cif"))
  ndd = msa_cas(fixture_path("structure", "alignment", "1NDD.cif"))
  pga = msa_cas(fixture_path("structure", "crystal", "1PGA.cif"))

  it "recovers an exact alignment of rigidly transformed copies of 1UBQ" do
    t1 = BS::Transform.new(BS::Mat3.rotation(BS::Vec3.new(1, 0, 0), 0.9), BS::Vec3.new(15, -8, 4))
    t2 = BS::Transform.new(BS::Mat3.rotation(BS::Vec3.new(0, 1, 1), 2.1), BS::Vec3.new(-20, 12, 9))
    copy1 = ubq.map { |a| c = a.copy; c.coord = t1.apply(c.coord); c }
    copy2 = ubq.map { |a| c = a.copy; c.coord = t2.apply(c.coord); c }

    r = BS::MultipleAlignment.align([ubq, copy1, copy2], names: ["orig", "rot1", "rot2"])
    r.structure_count.should eq 3
    r.core_length.should eq 76
    r.core_rmsd.should be < 1e-5
    r.rmsd.should be < 1e-5
    r.tm_score.should be_close(1.0, 1e-5)
    r.core_blocks.size.should eq 1
    r.core_blocks.first.length.should eq 76
    r.core_blocks.first.core?.should be_true
    # Structure 0 stays in the canonical identity frame
    r.transforms[0].rotation.max_diff(BS::Mat3.identity).should be < 1e-12
    r.transforms[0].translation.norm.should be < 1e-12
    # Applying each transform brings copies onto structure 0
    ubq.each_with_index do |a, i|
      r.transforms[1].apply(copy1[i].coord).close?(a.coord, 1e-4).should be_true
      r.transforms[2].apply(copy2[i].coord).close?(a.coord, 1e-4).should be_true
    end
  end

  it "aligns the beta-grasp superfamily (1UBQ, 1NDD, 1PGA) into conserved core blocks" do
    r = BS::MultipleAlignment.align([ubq, ndd, pga], names: ["1UBQ:A", "1NDD:A", "1PGA:A"])
    r.structure_count.should eq 3
    r.core_length.should be >= 30
    r.core_rmsd.should be < 2.5
    r.tm_score.should be > 0.50
    r.core_blocks.should_not be_empty
    r.core_blocks.sum(&.length).should eq r.core_length

    # Every block is contiguous and ungapped for all its participating structures
    r.blocks.each do |blk|
      blk.columns.each_cons(2) do |(c1, c2)|
        blk.participants.each do |s|
          c2[s].not_nil!.should eq(c1[s].not_nil! + 1)
        end
      end
    end

    # Residue indices are strictly increasing per structure across all columns
    3.times do |s|
      seen = r.columns.compact_map { |col| col[s] }
      seen.each_cons(2) { |(a, b)| (a < b).should be_true }
    end
  end

  it "is deterministic under the default tie rule and under a stated MC seed" do
    r1 = BS::MultipleAlignment.align([ubq, ndd, pga], names: ["1UBQ:A", "1NDD:A", "1PGA:A"])
    r2 = BS::MultipleAlignment.align([ubq, ndd, pga], names: ["1UBQ:A", "1NDD:A", "1PGA:A"])
    r1.columns.should eq r2.columns
    r1.core_length.should eq r2.core_length
    r1.core_rmsd.should eq r2.core_rmsd
    r1.tm_score.should eq r2.tm_score
    r1.to_fasta.should eq r2.to_fasta
    r1.to_xml.should eq r2.to_xml

    mc1 = BS::MultipleAlignment.align([ubq, ndd, pga], mc_steps: 4, seed: 12345_i64)
    mc2 = BS::MultipleAlignment.align([ubq, ndd, pga], mc_steps: 4, seed: 12345_i64)
    mc1.columns.should eq mc2.columns
    mc1.core_rmsd.should eq mc2.core_rmsd
    mc1.seed.should eq 12345_i64
  end

  it "supports FatcatRigid pairwise backend, Chain overload, and FASTA/text/XML export" do
    s_ubq = BS::MMCIFFile.read_file(fixture_path("structure", "crystal", "1UBQ.cif"))
    s_ndd = BS::MMCIFFile.read_file(fixture_path("structure", "alignment", "1NDD.cif"))
    r = BS::MultipleAlignment.align([s_ubq[0]["A"], s_ndd[0]["A"]],
      names: ["1UBQ", "1NDD"], method: BS::MultipleAlignment::PairwiseMethod::FatcatRigid)
    r.core_length.should eq 74
    r.core_rmsd.should be_close(0.79, 0.05)

    fasta = r.to_fasta(width: 40)
    fasta.should contain(">1UBQ\n")
    fasta.should contain(">1NDD\n")
    txt = r.to_text(width: 40)
    txt.should contain("Multiple Structure Alignment (2 structures)")
    txt.should contain("CoreLength = 74")

    doc = XML.parse(r.to_xml)
    root = doc.root.not_nil!
    root.name.should eq "MultipleAlignment"
    root["structures"].to_i.should eq 2
    root["coreLength"].to_i.should eq 74
  end

  it "validates input counts, chain lengths, and options" do
    expect_raises(ArgumentError, /at least 2/) { BS::MultipleAlignment.align([ubq]) }
    expect_raises(ArgumentError, /Expected 2 names/) { BS::MultipleAlignment.align([ubq, ndd], names: ["only_one"]) }
    expect_raises(ArgumentError, /need at least 8/) { BS::MultipleAlignment.align([ubq.first(5), ndd]) }
    expect_raises(ArgumentError, /window/) { BS::MultipleAlignment.align([ubq, ndd], window: 2) }
    expect_raises(ArgumentError, /max_distance/) { BS::MultipleAlignment.align([ubq, ndd], max_distance: 0.0) }
    expect_raises(ArgumentError, /mc_steps/) { BS::MultipleAlignment.align([ubq, ndd], mc_steps: -1) }
  end
end
