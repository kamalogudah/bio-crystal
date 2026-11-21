require "../../spec_helper"
require "../../../src/bio-crystal/bio/phylo/xml"

# Original specs; the fixtures are hand-written to the documented semantics
# (see LICENSES/provenance.md). They are not files from another project.

private def fixture(name : String) : String
  File.read(fixture_path("phylo", name))
end

private def nw(tree : Bio::Tree) : String
  tree.to_newick(support: :label)
end

describe Bio::Phylo::PhyloXML do
  it "reads each phylogeny with names, lengths in either form, support, species, and rooting" do
    trees = Bio::Phylo::PhyloXML.read(fixture("mammals.phyloxml"))
    trees.size.should eq(2)
    first = trees[0]
    first.rooted.should eq(true)
    # The attribute and element forms of branch_length are the same; the root has none.
    # The first confidence is the bootstrap one (98); rodents has only a probability (0.76).
    first.to_newick(nhx: false).should eq("[&R] ((human:0.5,chimp:0.5)apes:0.25[98],(mouse:1,rat:1,vole:2)rodents:0.75[0.76]);\n")
    first.node_named("human").not_nil!.nhx("S").should eq("Homo sapiens")
    first.nodes.find { |n| n.name == "rodents" }.not_nil!.nhx("confidence_type").should eq("probability")
    first.nodes.find { |n| n.name == "apes" }.not_nil!.nhx("confidence_type").should be_nil
    trees[1].rooted.should eq(false)
    trees[1].root_distance.should eq(0.1)
    trees[1].to_newick.should eq("[&U] (x:1,y:2):0.1;\n")
  end

  it "round-trips a tree" do
    tree = Bio::Newick.parse("(((a:1,b:2)90:0.5,c:3)70:1,(d:4,e:5)80:2):0.1;", internal_labels: :support)
    xml = Bio::Phylo::PhyloXML.write(tree)
    xml.should contain("<branch_length>0.5</branch_length>")
    xml.should contain(%(<confidence type="bootstrap">90.0</confidence>))
    nw(Bio::Phylo::PhyloXML.read(xml)[0]).should eq(nw(tree))
  end

  it "writes in schema order and keeps species and confidence type" do
    node = Bio::Tree::Node.new("x", support: 0.9, nhx: [{"S", "Homo sapiens"}, {"confidence_type", "probability"}])
    root = Bio::Tree::Node.new
    xml = Bio::Phylo::PhyloXML.write(Bio::Tree.new(root, [Bio::Tree::Edge.new(root, node, 2.0)], rooted: true))
    xml.index("<name>x</name>").not_nil!.should be < xml.index("<branch_length>").not_nil!
    xml.index("<branch_length>").not_nil!.should be < xml.index("<confidence").not_nil!
    xml.index("<confidence").not_nil!.should be < xml.index("<taxonomy>").not_nil!
    xml.should contain(%(<confidence type="probability">0.9</confidence>))
    again = Bio::Phylo::PhyloXML.read(xml)[0].node_named("x").not_nil!
    again.nhx("S").should eq("Homo sapiens")
    again.nhx("confidence_type").should eq("probability")
    again.support.should eq(0.9)
  end

  it "distinguishes an empty name from none, and escapes text" do
    root = Bio::Tree::Node.new
    tree = Bio::Tree.new(root, [Bio::Tree::Edge.new(root, Bio::Tree::Node.new(""), 1.0), Bio::Tree::Edge.new(root, Bio::Tree::Node.new("a<&>\"b"))])
    xml = Bio::Phylo::PhyloXML.write(tree)
    xml.should contain("a&lt;&amp;&gt;&quot;b")
    back = Bio::Phylo::PhyloXML.read(xml)[0]
    back.leaves.map(&.name).should eq(["", "a<&>\"b"])
    expect_raises(ArgumentError, /control character/) do
      Bio::Phylo::PhyloXML.write(Bio::Tree.new(Bio::Tree::Node.new("a\u0001")))
    end
  end

  it "keeps a tree of one clade, and reads nesting up to libxml2's limit of 256" do
    one = Bio::Phylo::PhyloXML.read(Bio::Phylo::PhyloXML.write(Bio::Newick.parse("a:1;")))[0]
    one.size.should eq(1)
    deep = Bio::Newick.parse("(" * 200 + "x" + ")" * 200 + ";")
    Bio::Phylo::PhyloXML.read(Bio::Phylo::PhyloXML.write(deep))[0].size.should eq(deep.size)
    # Writing has no limit (it is iterative); reading a deeper file is a ParseError, not a crash.
    too_deep = Bio::Newick.parse("(" * 3000 + "x" + ")" * 3000 + ";")
    expect_raises(Bio::ParseError, /depth/) { Bio::Phylo::PhyloXML.read(Bio::Phylo::PhyloXML.write(too_deep)) }
  end

  it "rejects malformed input" do
    wrong_root = %(<?xml version="1.0"?><other/>)
    expect_raises(Bio::ParseError, /phyloxml root/) { Bio::Phylo::PhyloXML.read(wrong_root) }
    expect_raises(Bio::ParseError, /Malformed XML/) { Bio::Phylo::PhyloXML.read("<phyloxml><phylogeny>") }
    expect_raises(Bio::ParseError, /exactly one clade/) { Bio::Phylo::PhyloXML.read("<phyloxml><phylogeny/></phyloxml>") }
    expect_raises(Bio::ParseError, /exactly one clade/) { Bio::Phylo::PhyloXML.read("<phyloxml><phylogeny><clade/><clade/></phylogeny></phyloxml>") }
    expect_raises(Bio::ParseError, /not a number/) { Bio::Phylo::PhyloXML.read("<phyloxml><phylogeny><clade><clade><branch_length>x</branch_length></clade></clade></phylogeny></phyloxml>") }
    expect_raises(Bio::ParseError, /not finite/) { Bio::Phylo::PhyloXML.read("<phyloxml><phylogeny><clade><clade><confidence>nan</confidence></clade></clade></phylogeny></phyloxml>") }
    expect_raises(Bio::ParseError, /twice/) { Bio::Phylo::PhyloXML.read(%(<phyloxml><phylogeny><clade><clade branch_length="1"><branch_length>2</branch_length></clade></clade></phylogeny></phyloxml>)) }
  end

  it "does not load external entities" do
    xml = %(<?xml version="1.0"?><!DOCTYPE phyloxml [<!ENTITY x SYSTEM "file:///etc/passwd">]><phyloxml><phylogeny><clade><clade><name>&x;</name></clade></clade></phylogeny></phyloxml>)
    begin
      name = Bio::Phylo::PhyloXML.read(xml)[0].leaves[0].name.to_s
      name.should_not contain("root:")
    rescue Bio::ParseError
    end
  end
end

describe Bio::Phylo::NeXML do
  it "reads otu labels, node labels, support, root marker, and lengths" do
    tree = Bio::Phylo::NeXML.read(fixture("mammals.nexml"))[0]
    tree.rooted.should eq(true)
    # The otu label wins over the node's own; an otu without a label is named by its id.
    tree.to_newick.should eq("[&R] ((human:0.5,chimp:0.5)apes:0.25[98],mouse:1.5,t4);\n")
    tree.node_named("ignored").should be_nil
  end

  it "round-trips a tree" do
    tree = Bio::Newick.parse("(((a:1,b:2)90:0.5,c:3)70:1,(d:4,e:5)80:2);", internal_labels: :support)
    xml = Bio::Phylo::NeXML.write(tree)
    xml.should contain(%(<otu id="otu1" label="a"/>))
    xml.should contain(%(property="cdao:has_Support_Value"))
    back = Bio::Phylo::NeXML.read(xml)[0]
    nw(back).should eq(nw(tree))
    back.rooted.should be_nil # not written for an unmarked tree
    Bio::Phylo::NeXML.read(Bio::Phylo::NeXML.write(tree.root_at_midpoint))[0].rooted.should eq(true)
  end

  it "keeps several trees and their separate taxa" do
    a = Bio::Newick.parse("(x:1,y:2);")
    b = Bio::Newick.parse("((p,q),r);")
    trees = Bio::Phylo::NeXML.read(Bio::Phylo::NeXML.write([a, b]))
    trees.map { |t| t.leaves.map(&.name) }.should eq([["x", "y"], ["p", "q", "r"]])
  end

  it "rejects networks, a missing node, two parents, two roots, and bad lengths" do
    head = %(<nexml xmlns="http://www.nexml.org/2009" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"><trees id="t">)
    tail = "</trees></nexml>"
    nodes = %(<node id="a"/><node id="b"/><node id="c"/>)
    expect_raises(Bio::ParseError, /Networks/) { Bio::Phylo::NeXML.read(head + %(<tree id="x" xsi:type="FloatNetwork">#{nodes}</tree>) + tail) }
    expect_raises(Bio::ParseError, /Networks/) { Bio::Phylo::NeXML.read(head + "<network/>" + tail) }
    expect_raises(Bio::ParseError, /does not exist/) { Bio::Phylo::NeXML.read(head + %(<tree id="x">#{nodes}<edge source="a" target="z"/></tree>) + tail) }
    expect_raises(Bio::ParseError, /more than one parent/) do
      Bio::Phylo::NeXML.read(head + %(<tree id="x">#{nodes}<edge source="a" target="c"/><edge source="b" target="c"/></tree>) + tail)
    end
    expect_raises(Bio::ParseError, /one root, found 2/) { Bio::Phylo::NeXML.read(head + %(<tree id="x">#{nodes}<edge source="a" target="b"/></tree>) + tail) }
    expect_raises(Bio::ParseError, /not a number/) { Bio::Phylo::NeXML.read(head + %(<tree id="x">#{nodes}<edge source="a" target="b" length="x"/><edge source="a" target="c"/></tree>) + tail) }
    expect_raises(Bio::ParseError, /no nodes/) { Bio::Phylo::NeXML.read(head + %(<tree id="x"/>) + tail) }
    expect_raises(Bio::ParseError, /nexml root/) { Bio::Phylo::NeXML.read("<a/>") }
    expect_raises(Bio::ParseError, /repeated/) { Bio::Phylo::NeXML.read(head + %(<tree id="x"><node id="a"/><node id="a"/></tree>) + tail) }
  end

  it "reads a lone node as a one-node tree" do
    xml = %(<nexml xmlns="http://www.nexml.org/2009"><trees id="t"><tree id="x"><node id="a" label="only"/></tree></trees></nexml>)
    Bio::Phylo::NeXML.read(xml)[0].root.name.should eq("only")
  end
end

describe Bio::Phylo::CDAO do
  it "reads the documented profile" do
    tree = Bio::Phylo::CDAO.read(fixture("mammals.cdao.xml"))[0]
    tree.rooted.should eq(true)
    tree.to_newick.should eq("[&R] ((human:0.5,chimp)apes:0.25[98],mouse:1.5);\n")
  end

  it "round-trips a tree, a rooted flag, and an unrooted flag" do
    tree = Bio::Newick.parse("(((a:1,b:2)90:0.5,c:3)70:1,(d:4,e:5)80:2);", internal_labels: :support)
    back = Bio::Phylo::CDAO.read(Bio::Phylo::CDAO.write(tree))[0]
    nw(back).should eq(nw(tree))
    back.rooted.should be_nil
    Bio::Phylo::CDAO.write(tree.unroot).should contain("cdao:UnrootedTree")
    Bio::Phylo::CDAO.read(Bio::Phylo::CDAO.write(tree.root_at_midpoint))[0].rooted.should eq(true)
    Bio::Phylo::CDAO.read(Bio::Phylo::CDAO.write(tree.unroot))[0].rooted.should eq(false)
  end

  it "reads several trees by their belongs_to_Tree" do
    trees = Bio::Phylo::CDAO.read(Bio::Phylo::CDAO.write([Bio::Newick.parse("(x,y);"), Bio::Newick.parse("(p,(q,r));")]))
    trees.map { |t| t.leaves.map(&.name) }.should eq([["x", "y"], ["p", "q", "r"]])
  end

  it "rejects structure it cannot read" do
    head = %(<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:cdao="http://www.evolutionaryontology.org/cdao/1.0/cdao.owl#">)
    tree = %(<cdao:Tree rdf:ID="t"/>)
    node = ->(id : String) { %(<cdao:Node rdf:ID="#{id}"><cdao:belongs_to_Tree rdf:resource="#t"/></cdao:Node>) }
    edge = ->(p : String, c : String) { %(<cdao:DirectedEdge rdf:ID="#{p}#{c}"><cdao:belongs_to_Tree rdf:resource="#t"/><cdao:has_Parent_Node rdf:resource="##{p}"/><cdao:has_Child_Node rdf:resource="##{c}"/></cdao:DirectedEdge>) }
    expect_raises(Bio::ParseError, /rdf:RDF/) { Bio::Phylo::CDAO.read("<a/>") }
    expect_raises(Bio::ParseError, /no nodes/) { Bio::Phylo::CDAO.read(head + tree + "</rdf:RDF>") }
    expect_raises(Bio::ParseError, /not in tree/) { Bio::Phylo::CDAO.read(head + tree + node.call("a") + edge.call("a", "z") + "</rdf:RDF>").to_s }
    expect_raises(Bio::ParseError, /one root, found 2/) { Bio::Phylo::CDAO.read(head + tree + node.call("a") + node.call("b") + "</rdf:RDF>") }
    expect_raises(Bio::ParseError, /more than one parent/) do
      Bio::Phylo::CDAO.read(head + tree + node.call("a") + node.call("b") + node.call("c") + edge.call("a", "c") + edge.call("b", "c") + "</rdf:RDF>")
    end
    expect_raises(Bio::ParseError, /needs a parent and a child/) do
      Bio::Phylo::CDAO.read(head + tree + node.call("a") + %(<cdao:DirectedEdge rdf:ID="e"><cdao:belongs_to_Tree rdf:resource="#t"/></cdao:DirectedEdge>) + "</rdf:RDF>")
    end
    expect_raises(Bio::ParseError, /which tree/) do
      Bio::Phylo::CDAO.read(head + tree + %(<cdao:Tree rdf:ID="u"/>) + %(<cdao:Node rdf:ID="n"/>) + "</rdf:RDF>")
    end
  end
end
