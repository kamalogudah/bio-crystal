require "../../spec_helper"
require "../../../src/bio-crystal/bio/motif/xms"

describe Bio::Motif::XMS do
  it "reads a motif set of weight matrices" do
    motifs = Bio::Motif::XMS.read(File.read(fixture_path("motif", "demo.xms")))
    motifs.map(&.name).should eq(["Demo", "Other"])
    motifs[0].counts.should eq([[0.75, 0.0, 0.25, 0.0], [0.0, 1.0, 0.0, 0.0]])
    motifs[1].counts.should eq([[0.0, 0.0, 0.0, 1.0]]) # a missing weight is 0
    Bio::Motif::XMS.open(fixture_path("motif", "demo.xms")).size.should eq(2)
  end

  it "round trips as frequencies" do
    motif = Bio::Motif::PFM.new([[7.0, 1.0, 1.0, 1.0], [0.0, 10.0, 0.0, 0.0]], name: "Demo")
    text = Bio::Motif::XMS.to_s([motif])
    text.should contain(%(<weightmatrix alphabet="DNA" columns="2">))
    text.should contain(%(<weight symbol="adenine">0.7</weight>))
    again = Bio::Motif::XMS.read(text).first
    again.name.should eq("Demo")
    again.counts.flatten.zip(motif.counts.map { |column| column.map { |v| v / column.sum } }.flatten) { |a, b| a.should be_close(b, 1e-12) }
  end

  it "reads a bare motif, single-letter symbols in any case, and columns out of order" do
    text = <<-XML
      <motif><name>m</name><weightmatrix><column pos="1"><weight symbol="C">1</weight></column>
      <column pos="0"><weight symbol="a">1</weight></column></weightmatrix></motif>
      XML
    motif = Bio::Motif::XMS.read(text).first
    motif.counts.should eq([[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0]])
  end

  it "places columns in order when they have no pos" do
    text = %(<motifset><motif><name>m</name><weightmatrix><column><weight symbol="A">1</weight></column><column><weight symbol="G">1</weight></column></weightmatrix></motif></motifset>)
    Bio::Motif::XMS.read(text).first.consensus.should eq("AG")
  end

  it "rejects malformed documents" do
    bad = ->(xml : String, pattern : Regex) { expect_raises(Bio::ParseError, pattern) { Bio::Motif::XMS.read(xml) } }
    bad.call("<motifset>", /Malformed XML/)
    bad.call("<other/>", /not motifset or motif/)
    bad.call("<motifset><motif><name>m</name></motif></motifset>", /no weightmatrix/)
    bad.call("<motifset><motif><name>m</name><weightmatrix/></motif></motifset>", /no columns/)
    bad.call(%(<motif><weightmatrix alphabet="protein"><column><weight symbol="A">1</weight></column></weightmatrix></motif>), /not supported/)
    bad.call(%(<motif><weightmatrix><column><weight symbol="X">1</weight></column></weightmatrix></motif>), /Unknown symbol "x"/)
    bad.call(%(<motif><weightmatrix><column><weight symbol="A">one</weight></column></weightmatrix></motif>), /Invalid weight "one"/)
    bad.call(%(<motif><weightmatrix><column><weight symbol="A">-1</weight></column></weightmatrix></motif>), /not negative/)
    bad.call(%(<motif><weightmatrix><column><weight>1</weight></column></weightmatrix></motif>), /no symbol/)
    bad.call(%(<motif><weightmatrix><column pos="0"><weight symbol="A">1</weight></column><column pos="0"><weight symbol="A">1</weight></column></weightmatrix></motif>), /repeated/)
    bad.call(%(<motif><weightmatrix><column pos="5"><weight symbol="A">1</weight></column></weightmatrix></motif>), /outside/)
    bad.call(%(<motif><weightmatrix><column pos="x"><weight symbol="A">1</weight></column></weightmatrix></motif>), /Invalid column position/)
  end

  it "does not load external entities" do
    xml = %(<?xml version="1.0"?><!DOCTYPE m [<!ENTITY x SYSTEM "file:///etc/passwd">]><motif><name>&x;</name><weightmatrix><column><weight symbol="A">1</weight></column></weightmatrix></motif>)
    motif = Bio::Motif::XMS.read(xml).first
    motif.name.should_not contain("root:")
  end

  it "refuses to write a protein motif" do
    expect_raises(ArgumentError, /DNA/) { Bio::Motif::XMS.to_s([Bio::Motif::PFM.new([[1.0, 1.0]], "AB")]) }
  end
end
