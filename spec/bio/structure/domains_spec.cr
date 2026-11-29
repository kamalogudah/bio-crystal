require "../../spec_helper"

describe Bio::Structure::CATH do
  it "parses domain IDs with and without classification mappings" do
    id = Bio::Structure::CATH.parse("1abcA00/1.10.8.10")
    id.domain_id.should eq("1abcA00")
    id.classification.should eq("1.10.8.10")
    Bio::Structure::CATH.parse("1abcA00").classification.should be_nil
  end

  it "parses versioned identifiers and bare classifications" do
    versioned = Bio::Structure::CATH.parse("1abcA00/1.10.8.10@4.3.0")
    versioned.version.should eq("4.3.0")
    versioned.classification.should eq("1.10.8.10")
    bare = Bio::Structure::CATH.parse_classification("1.10.8.10", version: "4.3.0")
    bare.domain_id.should eq("1.10.8.10")
    bare.classification.should eq("1.10.8.10")
    Bio::Structure::CATH.parse("1.10.8.10").classification.should eq("1.10.8.10")
    slashed = Bio::Structure::CATH.parse("1abcA00/1.10.8.10/4.3.0")
    slashed.version.should eq("4.3.0")
  end

  it "rejects malformed and incomplete classifications" do
    expect_raises(ArgumentError) { Bio::Structure::CATH.parse("1abcA00/1.10") }
    expect_raises(ArgumentError) { Bio::Structure::CATH.parse("bad") }
  end
end

describe Bio::Structure::ECOD do
  it "parses identifiers with missing mapping fields and versions" do
    Bio::Structure::ECOD.parse("e12345").family_id.should be_nil
    id = Bio::Structure::ECOD.parse("e12345.678@v1.2")
    id.domain_id.should eq("e12345")
    id.family_id.should eq("678")
    id.version.should eq("v1.2")
  end

  it "parses experimental and AlphaFold domain identifiers" do
    id = Bio::Structure::ECOD.parse("e1a0aA1")
    id.domain_id.should eq("e1a0aA1")
    id.pdb_id.should eq("1a0a")
    id.chain_id.should eq("A")
    id.domain_number.should eq(1)
    id.classification.should be_nil

    multi = Bio::Structure::ECOD.parse("e2q7zA10")
    multi.chain_id.should eq("A")
    multi.domain_number.should eq(10)

    af = Bio::Structure::ECOD.parse("A0A077Z1I8_F1_nD2")
    af.domain_number.should eq(2)
  end

  it "parses classifications and versioned domain IDs" do
    id = Bio::Structure::ECOD.parse("e1a0aA1/816.1.1.1@v294")
    id.version.should eq("v294")
    id.classification.should eq("816.1.1.1")
    id.family_id.should eq("816.1.1.1")
    id.x_group.should eq("816")
    id.h_group.should eq("816.1")
    id.t_group.should eq("816.1.1")
    id.f_group.should eq("816.1.1.1")

    bare = Bio::Structure::ECOD.parse("1.2.3.4@v1")
    bare.classification.should eq("1.2.3.4")
    bare.family_id.should eq("1.2.3.4")
    bare.version.should eq("v1")

    c = Bio::Structure::ECOD.parse_classification("1.2.3")
    c.x_group.should eq("1")
    c.h_group.should eq("1.2")
    c.t_group.should eq("1.2.3")
    c.f_group.should be_nil
    c.to_s.should eq("1.2.3")
  end

  it "rejects malformed identifiers" do
    expect_raises(ArgumentError) { Bio::Structure::ECOD.parse("12345") }
    expect_raises(ArgumentError) { Bio::Structure::ECOD.parse("e1a0a") }
  end
end

describe Bio::Structure::DomainAssignment do
  it "marks assignments as predictions by default and validates boundaries" do
    assignment = Bio::Structure::DomainAssignment.new("A", 1, 20)
    assignment.predicted?.should be_true
    assignment.source_annotation?.should be_false
    assignment.length.should eq(20)
    assignment.covers?(20).should be_true
    assignment.covers?(21).should be_false
    annotated = Bio::Structure::DomainAssignment.new("A", 1, 20, origin: Bio::Structure::DomainAssignment::Origin::SourceAnnotation)
    annotated.predicted?.should be_false
    annotated.source_annotation?.should be_true
    expect_raises(ArgumentError) { Bio::Structure::DomainAssignment.new("A", 0, 4) }
  end

  it "turns CATH and ECOD identifiers into source annotations" do
    cath = Bio::Structure::CATH.parse("1abcA00/1.10.8.10")
    assignment = cath.assignment("A", 2, 30)
    assignment.origin.should eq(Bio::Structure::DomainAssignment::Origin::SourceAnnotation)
    assignment.classification.should eq("1.10.8.10")

    ecod = Bio::Structure::ECOD.parse("e1a0aA1/1.2.3.4")
    annotated = ecod.assignment("A", 5, 40)
    annotated.source_annotation?.should be_true
    annotated.classification.should eq("1.2.3.4")
  end
end
