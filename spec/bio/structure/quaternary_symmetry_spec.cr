require "../../support/structure"

private def centroid_model(points : Array(BS::Vec3)) : BS::Model
  model = BS::Model.new(0, 1)
  points.each_with_index do |point, i|
    chain = BS::Chain.new(('A'.ord + i).chr.to_s)
    residue = BS::Residue.new({" ", 1, ' '}, "ALA")
    residue.add(BS::Atom.new("CA", point, element: "C"))
    chain.add(residue)
    model.add(chain)
  end
  model
end

describe BS::Stoichiometry do
  it "infers homomer and heteromer copy counts from chain sequences" do
    model = centroid_model([BS::Vec3.new(0, 0, 0), BS::Vec3.new(1, 0, 0), BS::Vec3.new(2, 0, 0)])
    result = BS::Stoichiometry.infer(model)
    result.total_chains.should eq(3)
    result.subunits.size.should eq(1)
    result.subunits.first.copy_count.should eq(3)
    result.formula.should eq("3×A")
    result.subunit_of("B").should_not be_nil
  end

  it "recovers stoichiometry from reference homomeric and heteromeric assemblies" do
    tetramer = BS.read(fixture_path("structure", "crystal", "1AIE.cif"))
    tetramer = tetramer.assemblies.first.build(tetramer)
    homomer = BS::Stoichiometry.infer(tetramer.models[0])
    homomer.formula.should eq("4×A")
    homomer.total_chains.should eq(4)
    homomer.subunits.first.copy_count.should eq(4)

    hemoglobin = BS.read(fixture_path("structure", "alignment", "2HHB.cif"))
    heteromer = BS::Stoichiometry.infer(hemoglobin.models[0])
    heteromer.formula.should eq("2×A 2×B")
    heteromer.subunits.map(&.copy_count).should eq([2, 2])
  end

  it "compares sequences through insertions and deletions" do
    BS::Stoichiometry.sequence_identity("ACDEFGHIK", "ACDEFGHIK").should eq(1.0)
    BS::Stoichiometry.sequence_identity("ACDEFGHIK", "ACDEHIK").should be > 0.7
    BS::Stoichiometry.sequence_identity("AAAA", "WWWW").should eq(0.0)
    BS::Stoichiometry.sequence_identity("", "").should eq(1.0)
  end
end

describe BS::QuaternarySymmetry do
  it "detects a cyclic arrangement and labels it as a prediction" do
    points = (0...3).map do |i|
      angle = i * 2.0 * Math::PI / 3
      BS::Vec3.new(10.0 * Math.cos(angle), 10.0 * Math.sin(angle), 0.0)
    end
    result = BS::QuaternarySymmetry.detect(centroid_model(points))
    result.kind.should eq(BS::QuaternarySymmetry::Kind::Cyclic)
    result.label.should eq("C3")
    result.predicted?.should be_true
  end

  it "rejects an asymmetric centroid arrangement" do
    result = BS::QuaternarySymmetry.detect(centroid_model([
      BS::Vec3.new(0, 0, 0), BS::Vec3.new(30, 2, 0), BS::Vec3.new(2, 5, 4), BS::Vec3.new(1, 20, 9),
    ]), tolerance: 0.1)
    result.kind.should eq(BS::QuaternarySymmetry::Kind::Asymmetric)
  end

  it "detects an operator-ordered helical arrangement" do
    points = (0...7).map do |i|
      angle = i * Math::PI / 3
      BS::Vec3.new(8.0 * Math.cos(angle), 8.0 * Math.sin(angle), i * 2.0)
    end
    result = BS::QuaternarySymmetry.detect(centroid_model(points))
    result.kind.should eq(BS::QuaternarySymmetry::Kind::Helical)
    result.rise.should be_close(2.0, 0.2)
  end

  it "classifies reference cyclic and dihedral assemblies" do
    p53 = BS.read(fixture_path("structure", "crystal", "1AIE.cif"))
    p53 = p53.assemblies.first.build(p53)
    dihedral = BS::QuaternarySymmetry.detect(p53.models[0])
    dihedral.kind.should eq(BS::QuaternarySymmetry::Kind::Dihedral)
    dihedral.label.should eq("D2")
    dihedral.order.should eq(2)
    dihedral.predicted?.should be_true

    dimer = BS.read(fixture_path("structure", "crystal", "3SSI.cif"))
    dimer = dimer.assemblies.first.build(dimer)
    cyclic = BS::QuaternarySymmetry.detect(dimer.models[0])
    cyclic.kind.should eq(BS::QuaternarySymmetry::Kind::Cyclic)
    cyclic.label.should eq("C2")
    cyclic.order.should eq(2)
  end

  it "leaves an asymmetric reference and a heterodimer unclassified" do
    ubiquitin = BS.read(fixture_path("structure", "crystal", "1UBQ.cif"))
    single = BS::QuaternarySymmetry.detect(ubiquitin.models[0])
    single.kind.should eq(BS::QuaternarySymmetry::Kind::Asymmetric)
    single.label.should eq("C1")
    single.symmetric?.should be_false

    hemoglobin = BS.read(fixture_path("structure", "alignment", "1HHO.cif"))
    heterodimer = BS::QuaternarySymmetry.detect(hemoglobin.models[0])
    heterodimer.kind.should eq(BS::QuaternarySymmetry::Kind::Asymmetric)
  end

  it "recognizes the C2 symmetry of the hemoglobin tetramer" do
    hemoglobin = BS.read(fixture_path("structure", "alignment", "2HHB.cif"))
    result = BS::QuaternarySymmetry.detect(hemoglobin.models[0])
    result.kind.should eq(BS::QuaternarySymmetry::Kind::Cyclic)
    result.label.should eq("C2")
    result.chain_ids.should contain("A")
    result.chain_ids.should contain("D")
  end
end

describe BS::InternalRepeats do
  it "finds a translated structural repeat and marks it as a prediction" do
    chain = BS::Chain.new("A")
    motif = [BS::Vec3.new(0, 0, 0), BS::Vec3.new(1, 0, 0), BS::Vec3.new(0, 1, 0)]
    (motif + motif.map { |point| point + BS::Vec3.new(8, 3, 2) }).each_with_index do |point, i|
      residue = BS::Residue.new({" ", i + 1, ' '}, "ALA")
      residue.add(BS::Atom.new("CA", point, element: "C"))
      chain.add(residue)
    end
    hits = BS::InternalRepeats.find(chain, min_length: 3, max_length: 3)
    hits.should_not be_empty
    hits.first.predicted?.should be_true
    hits.first.rmsd.should be < 1e-5
  end
end
