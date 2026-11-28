require "digest/sha256"
require "http/client"
require "json"
require "xml"
require "../../support/structure"

private ALIGNMENT_FIXTURE_CHECKSUMS = {
  "1NDD.cif" => "5f38790eb4b31af615b05862565f307043374c72e8b0b29d2962aeecccce0f41",
  "1CLL.cif" => "a8be375d00d2d5d47ffacae491f775167d1c0488ab8485cabd269410e596d3aa",
  "1PRW.cif" => "5f963f7682dc5a5a942da0e6c85df1d6dc0f9e454799392b6a41b9155354881e",
  "1RSY.cif" => "496cbe4ac567c7729eaac7261480de8048028592da23b5f715ee15372490886a",
  "1RLW.cif" => "54c4a52e2969fed187d22355ca13fa0af7b716bf5705b0768d90f081563aa2c4",
  "1C26.cif" => "40f0d0f0461fc015ccdfee48490030ab16a9eaea900b54387715a84c4b1c34dd",
  "1HHO.cif" => "4d7b3ff09044c5d0a55f7adbfcfac71b0e33cbedd6c63896ecac5d865a05c434",
  "2HHB.cif" => "d41ec279c2fb8e9b53e6ab4c1e6ecca52e20346a3f3808a6d31d9e8307dd3810",
}

describe BS::QsAlign do
  aie_asm = BS::MMCIFFile.read_file(fixture_path("structure", "crystal", "1AIE-assembly1.cif"))
  ssi_asm = BS::MMCIFFile.read_file(fixture_path("structure", "crystal", "3SSI-assembly1.cif"))
  c26_raw = BS::MMCIFFile.read_file(fixture_path("structure", "alignment", "1C26.cif"))
  c26_asm = c26_raw.assemblies.first.build(c26_raw)
  hho_raw = BS::MMCIFFile.read_file(fixture_path("structure", "alignment", "1HHO.cif"))
  hhb_raw = BS::MMCIFFile.read_file(fixture_path("structure", "alignment", "2HHB.cif"))
  hho_asm = hho_raw.assemblies.first.build(hho_raw)
  hhb_asm = hhb_raw.assemblies.first.build(hhb_raw)

  it "verifies SHA-256 provenance checksums of all alignment benchmark fixtures" do
    ALIGNMENT_FIXTURE_CHECKSUMS.each do |file, expected|
      path = fixture_path("structure", "alignment", file)
      actual = Digest::SHA256.hexdigest(File.read(path))
      actual.should eq(expected)
    end
  end

  it "aligns a rotated, translated, and chain-permuted copy of the 1AIE tetramer exactly" do
    rot = BS::Mat3.rotation(BS::Vec3.new(1, 2, -1), 1.7)
    move = BS::Transform.new(rot, BS::Vec3.new(-12.0, 25.0, 7.0))
    copy = BS::Structure.new("1AIE-permuted")
    m = copy.add(BS::Model.new(0, 1))
    # Reverse chain order and apply rigid motion
    aie_asm[0].chains.reverse.each do |ch|
      c = ch.copy
      c.transform!(move)
      m.add(c)
    end

    r = BS::QsAlign.align(aie_asm, copy)
    r.relation.should eq BS::QsAlign::Relation::Equivalent
    r.matched_chain_count.should eq 4
    r.unmatched1.should be_empty
    r.unmatched2.should be_empty
    r.rmsd.should be < 1e-5
    r.tm_score.should be_close(1.0, 1e-5)
    r.qs_score.should be_close(1.0, 1e-6)
    r.sequence_identity.should be_close(1.0, 1e-9)
    # Transform maps copy back onto original across every matched chain
    r.chain_matches.each do |cm|
      cm.global_rmsd.should be < 1e-5
      c1 = aie_asm[0][cm.chain1_id].residues.select(&.amino_acid?).compact_map { |res| res["CA"]? }
      c2 = copy[0][cm.chain2_id].residues.select(&.amino_acid?).compact_map { |res| res["CA"]? }
      cm.pairs.each { |(i, j)| r.transform.apply(c2[j].coord).close?(c1[i].coord, 1e-4).should be_true }
    end
  end

  it "aligns homologous p53 homotetramers 1AIE and 1C26 as Equivalent with high QS-score" do
    r = BS::QsAlign.align(aie_asm, c26_asm)
    r.relation.should eq BS::QsAlign::Relation::Equivalent
    r.matched_chain_count.should eq 4
    r.aligned_length.should be >= 112
    r.rmsd.should be < 1.2
    r.tm_score.should be > 0.85
    r.qs_score.should be > 0.80
    r.unmatched1.should be_empty
    r.unmatched2.should be_empty
  end

  it "aligns oxy- vs deoxy-hemoglobin heterotetramers (1HHO vs 2HHB) preserving exact alpha/beta chain correspondence" do
    r = BS::QsAlign.align(hho_asm, hhb_asm)
    r.relation.should eq BS::QsAlign::Relation::Equivalent
    r.matched_chain_count.should eq 4
    r.aligned_length.should eq 574
    # Classic R-to-T state quaternary shift (~2.3 A across all 4 chains)
    r.rmsd.should be_close(2.35, 0.3)
    r.tm_score.should be > 0.88
    r.qs_score.should be > 0.75
    r.sequence_identity.should be_close(1.0, 1e-6)
    # Alpha chains (141 aa: A, A-2 in 1HHO; A, C in 2HHB) match alpha; beta (146 aa) match beta
    r.chain_matches.each do |cm|
      cm.sequence_identity.should be_close(1.0, 1e-6)
    end
  end

  it "classifies a dimer vs tetramer subcomplex as PartialComplete" do
    dimer = BS::Structure.new("1AIE-dimer")
    m = dimer.add(BS::Model.new(0, 1))
    aie_asm[0].chains.first(2).each { |ch| m.add(ch.copy) }

    r = BS::QsAlign.align(aie_asm, dimer)
    r.relation.should eq BS::QsAlign::Relation::PartialComplete
    r.matched_chain_count.should eq 2
    r.unmatched1.size.should eq 2
    r.unmatched2.should be_empty
    r.rmsd.should be < 1e-5
    r.qs_score.should be > 0.0
    r.qs_score.should be < 1.0
  end

  it "classifies partially overlapping complexes as PartialIncomplete" do
    ubq = BS::MMCIFFile.read_file(fixture_path("structure", "crystal", "1UBQ.cif"))
    pga = BS::MMCIFFile.read_file(fixture_path("structure", "crystal", "1PGA.cif"))

    mix1 = BS::Structure.new("mix1")
    m1 = mix1.add(BS::Model.new(0, 1))
    m1.add(aie_asm[0].chains[0].copy)
    m1.add(aie_asm[0].chains[1].copy)
    extra1 = BS::Chain.new("X")
    ubq[0]["A"].residues.each { |res| c = res.copy; c.transform!(BS::Transform.new(BS::Mat3.identity, BS::Vec3.new(60, 0, 0))); extra1.add(c) }
    m1.add(extra1)

    mix2 = BS::Structure.new("mix2")
    m2 = mix2.add(BS::Model.new(0, 1))
    m2.add(aie_asm[0].chains[0].copy)
    m2.add(aie_asm[0].chains[1].copy)
    extra2 = BS::Chain.new("Y")
    pga[0]["A"].residues.each { |res| c = res.copy; c.transform!(BS::Transform.new(BS::Mat3.identity, BS::Vec3.new(-60, 0, 0))); extra2.add(c) }
    m2.add(extra2)

    r = BS::QsAlign.align(mix1, mix2)
    r.relation.should eq BS::QsAlign::Relation::PartialIncomplete
    r.matched_chain_count.should eq 2
    r.unmatched1.should eq ["X"]
    r.unmatched2.should eq ["Y"]
  end

  it "classifies unrelated assemblies (1AIE tetramer vs 3SSI dimer) as Different" do
    r = BS::QsAlign.align(aie_asm, ssi_asm)
    r.relation.should eq BS::QsAlign::Relation::Different
    r.matched_chain_count.should eq 0
    r.aligned_length.should eq 0
    r.unmatched1.size.should eq 4
    r.unmatched2.size.should eq 2
  end

  it "is deterministic across repeated runs and exports well-formed XML and text" do
    r1 = BS::QsAlign.align(aie_asm, c26_asm)
    r2 = BS::QsAlign.align(aie_asm, c26_asm)
    r1.chain_map.should eq r2.chain_map
    r1.rmsd.should eq r2.rmsd
    r1.tm_score.should eq r2.tm_score
    r1.qs_score.should eq r2.qs_score
    r1.to_xml.should eq r2.to_xml
    r1.to_text.should eq r2.to_text

    doc = XML.parse(r1.to_xml)
    root = doc.root.not_nil!
    root.name.should eq "QsAlignment"
    root["relation"].should eq "Equivalent"
    root["matchedChains"].to_i.should eq 4
    root.children.count { |n| n.element? && n.name == "chainMatch" }.should eq 4
    r1.to_text.should contain("Relation = Equivalent")
    r1.to_text.should contain("QS-score =")
  end

  it "handles empty assemblies and invalid thresholds" do
    empty = BS::Structure.new("empty")
    empty.add(BS::Model.new(0, 1))
    r = BS::QsAlign.align(aie_asm, empty)
    r.relation.should eq BS::QsAlign::Relation::Different
    r.matched_chain_count.should eq 0

    no_model = BS::Structure.new("none")
    expect_raises(ArgumentError, /no models/) { BS::QsAlign.align(no_model, aie_asm) }
    expect_raises(ArgumentError, /min_chain_length/) { BS::QsAlign.align(aie_asm, c26_asm, min_chain_length: 2) }
    expect_raises(ArgumentError, /max_chain_rmsd/) { BS::QsAlign.align(aie_asm, c26_asm, max_chain_rmsd: 0.0) }
  end

  network_it "agrees with live RCSB Structure Alignment API for 1UBQ vs 1NDD" do
    ubq = BS::MMCIFFile.read_file(fixture_path("structure", "crystal", "1UBQ.cif"))[0]["A"]
      .residues.select(&.amino_acid?).compact_map { |r| r["CA"]? }
    ndd = BS::MMCIFFile.read_file(fixture_path("structure", "alignment", "1NDD.cif"))[0]["A"]
      .residues.select(&.amino_acid?).compact_map { |r| r["CA"]? }
    local = BS::CEAlign.align(ubq, ndd)

    query = {
      context: {
        mode:       "pairwise",
        method:     {name: "ce"},
        structures: [
          {entry_id: "1UBQ", selection: {asym_id: "A"}},
          {entry_id: "1NDD", selection: {asym_id: "A"}},
        ],
      },
    }.to_json
    resp = HTTP::Client.post("https://alignment.rcsb.org/api/v1/structures/submit",
      form: {"query" => query})
    resp.status_code.should eq 200
    ticket = resp.body.strip.strip('"')
    summary = nil
    20.times do
      sleep 1.second
      poll = HTTP::Client.get("https://alignment.rcsb.org/api/v1/structures/results?uuid=#{ticket}")
      next unless poll.status_code == 200
      data = JSON.parse(poll.body)
      if data["info"]["status"].as_s == "COMPLETE"
        summary = data["results"][0]["summary"]
        break
      end
    end
    summary.should_not be_nil
    rcsb_len = summary.not_nil!["n_aln_residue_pairs"].as_i
    rcsb_rmsd = summary.not_nil!["scores"].as_a.find { |s| s["type"] == "RMSD" }.not_nil!["value"].as_f
    local.size.should eq rcsb_len
    local.rmsd.should be_close(rcsb_rmsd, 0.05)
  end
end
