require "./kegg_spec_helper"
require "../../../../src/bio/db/kegg/kgml"

# BioRuby's test_kgml.rb cases on an original KGML document.
private def kgml_error(xml : String) : Bio::ParseError
  expect_raises(Bio::ParseError) { Bio::KEGG::KGML.new(xml) }
end

describe Bio::KEGG::KGML do
  kgml = Bio::KEGG::KGML.new(kegg_fixture("dmo99001.xml"))

  describe "TestKGMLPathway" do
    it "reads the pathway's attributes and counts" do
      {kgml.name, kgml.org, kgml.number, kgml.title}.should eq({"path:dmo99001", "dmo", "99001", "Demo metabolism"})
      kgml.image.should eq("https://example.org/pathway/dmo99001.png")
      kgml.link.should eq("https://example.org/show_pathway?dmo99001")
      {kgml.entries.size, kgml.relations.size, kgml.reactions.size}.should eq({6, 3, 2})
    end

    it "reads from an IO" do
      fixture_io("kegg", "dmo99001.xml") { |io| Bio::KEGG::KGML.new(io).entries.map(&.id) }.should eq([10, 11, 12, 13, 14, 15])
    end
  end

  describe "entries (TestKGMLEntry1234, TestKGMLEntry1, TestKGMLEntry567, deprecated readers)" do
    gene, compound, _, map, ortholog, group = kgml.entries

    it "reads a gene entry and its graphics" do
      {gene.id, gene.entry_id, gene.type, gene.category}.should eq({10, 10, "gene", "gene"})
      gene.name.should eq("dmo:dmo0042 dmo:dmo0043")
      gene.names.should eq(["dmo:dmo0042", "dmo:dmo0043"])
      {gene.link, gene.reaction, gene.pathway}.should eq({"https://example.org/entry/dmo:dmo0042", "rn:R99001", nil})
      gene.graphics.should eq([Bio::KEGG::KGML::Graphics.new(name: "demA, dmoA", fgcolor: "#000000",
        bgcolor: "#BFFFBF", type: "rectangle", x: 120, y: 240, width: 46, height: 17)])
      {gene.label, gene.shape, gene.x, gene.y, gene.width, gene.height}.should eq({"demA, dmoA", "rectangle", 120, 240, 46, 17})
      {gene.fgcolor, gene.bgcolor}.should eq({"#000000", "#BFFFBF"})
      gene.components.should be_empty
    end

    it "reads a compound and a map link" do
      {compound.type, compound.graphics.first.type}.should eq({"compound", "circle"})
      {map.type, map.pathway, map.link}.should eq({"map", "dmo99002", nil})
    end

    it "reads line graphics, the last of which the shortcut readers use" do
      ortholog.graphics.map(&.coords).should eq([[{60, 240}, {120, 240}, {200, 240}], [{10, 20}, {30, 40}]])
      {ortholog.graphics.size, ortholog.x, ortholog.width, ortholog.fgcolor, ortholog.shape}.should eq({2, nil, nil, nil, "line"})
    end

    it "reads a group's components" do
      {group.name, group.type, group.components}.should eq({"undefined", "group", [10, 14]})
      {group.label, group.x, group.height}.should eq({nil, 150, 40})
    end
  end

  describe "relations (TestKGMLRelation, deprecated readers)" do
    ecrel, maplink, pprel = kgml.relations

    it "reads entries, type, and subtypes" do
      {ecrel.entry1, ecrel.entry2, ecrel.type, ecrel.name, ecrel.value}.should eq({10, 14, "ECrel", "compound", "12"})
      {ecrel.node1, ecrel.node2, ecrel.rel, ecrel.edge}.should eq({10, 14, "ECrel", 12})
      maplink.subtypes.should eq([Bio::KEGG::KGML::Subtype.new("compound", "11"),
                                  Bio::KEGG::KGML::Subtype.new("activation", "-->")])
      {maplink.name, maplink.value, maplink.edge}.should eq({"activation", "-->", nil})
      {pprel.subtypes.empty?, pprel.name, pprel.edge}.should eq({true, nil, nil})
    end
  end

  describe "reactions (TestKGMLReaction, TestKGMLSubstrate, TestKGMLProduct)" do
    reversible, irreversible = kgml.reactions

    it "reads substrates, products, and alternatives" do
      {reversible.id, reversible.name, reversible.type}.should eq({10, "rn:R99001 rn:R99002", "reversible"})
      {reversible.entry_id, reversible.direction, reversible.names}.should eq(
        {"rn:R99001 rn:R99002", "reversible", ["rn:R99001", "rn:R99002"]})
      reversible.substrates.should eq([Bio::KEGG::KGML::Substrate.new(11, "cpd:C99001", ["cpd:G99001"])])
      reversible.products.should eq([Bio::KEGG::KGML::Product.new(12, "cpd:C99002")])
      reversible.alt.should eq({"cpd:C99001" => ["cpd:G99001"]})
    end

    it "reads a reaction and a substrate without IDs" do
      {irreversible.id, irreversible.type}.should eq({nil, "irreversible"})
      irreversible.substrates.first.id.should be_nil
      irreversible.alt.should eq({"cpd:C99001" => ["cpd:D99001", "cpd:C99009"]})
    end
  end

  describe "errors" do
    it "raises on malformed XML with its line" do
      error = kgml_error(%(<pathway name="p">\n<entry id="1" name="a" type="b">\n</pathway>))
      error.message.to_s.should contain("Malformed XML")
      {error.format, error.line_number}.should eq({"KGML", 3_i64})
    end

    it "raises on another root element and on an empty document" do
      kgml_error(%(<BlastOutput/>)).message.to_s.should contain("Expected <pathway>, found <BlastOutput>")
      kgml_error("").message.to_s.should contain("Empty KGML document")
    end

    it "raises on a missing required attribute, naming the entry" do
      error = kgml_error(%(<pathway>\n  <entry id="7" name="cpd:C1"/>\n</pathway>))
      error.message.to_s.should contain("Missing type attribute")
      {error.line_number, error.entry_id}.should eq({2_i64, "7"})
      kgml_error(%(<pathway><relation entry1="1" type="PPrel"/></pathway>)).message.to_s.should contain("Missing entry2")
      kgml_error(%(<pathway><reaction name="rn:R1"/></pathway>)).message.to_s.should contain("Missing type")
      kgml_error(%(<pathway><reaction name="r" type="t"><substrate id="1"/></reaction></pathway>)).message.to_s.should contain("<substrate> has no name")
    end

    it "raises on a non-integer, with the attribute" do
      error = kgml_error(%(<pathway>\n<entry id="7" name="a" type="b">\n<graphics x="1.5"/></entry></pathway>))
      error.message.to_s.should contain(%(x is not an integer: "1.5"))
      {error.line_number, error.entry_id}.should eq({3_i64, "7"})
      kgml_error(%(<pathway><entry id="7" name="a" type="b"><graphics coords="1,2,3"/></entry></pathway>))
        .message.to_s.should contain("odd number")
      kgml_error(%(<pathway><entry id="x" name="a" type="b"/></pathway>)).message.to_s.should contain(%(id is not an integer: "x"))
    end

    it "refuses external entities instead of loading them" do
      xml = %(<?xml version="1.0"?><!DOCTYPE pathway [<!ENTITY e SYSTEM "file:///etc/passwd">]><pathway title="&e;"/>)
      error = kgml_error(xml)
      error.message.to_s.should contain("external entity")
      error.message.to_s.should_not contain("root:")
    end
  end
end
