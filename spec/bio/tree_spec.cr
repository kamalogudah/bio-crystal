require "../spec_helper"

# Original test trees; not upstream data.

private alias Node = Bio::Tree::Node
private alias Edge = Bio::Tree::Edge

# ((human:0.5,chimp:0.5)apes:0.25,(mouse:1,rat:1,vole:2)rodents:0.75);
private record Mammals, tree : Bio::Tree, root : Node, apes : Node, human : Node, chimp : Node,
  rodents : Node, mouse : Node, rat : Node, vole : Node

private def mammals : Mammals
  root = Node.new
  apes = Node.new("apes", support: 98.0)
  human = Node.new("human")
  chimp = Node.new("chimp")
  rodents = Node.new("rodents")
  mouse = Node.new("mouse")
  rat = Node.new("rat")
  vole = Node.new("vole")
  tree = Bio::Tree.new(root, [
    Edge.new(root, apes, 0.25),
    Edge.new(apes, human, 0.5),
    Edge.new(apes, chimp, 0.5),
    Edge.new(root, rodents, 0.75),
    Edge.new(rodents, mouse, 1.0),
    Edge.new(rodents, rat, 1.0),
    Edge.new(rodents, vole, 2.0),
  ])
  Mammals.new(tree, root, apes, human, chimp, rodents, mouse, rat, vole)
end

describe Bio::Tree::Node do
  it "holds a name, support, NHX tags, and comments" do
    node = Node.new("ADH", support: 98.0, nhx: [{"S", "human"}, {"E", "1.1.1.1"}], comments: ["&rate=1"])
    node.name.should eq("ADH")
    node.support.should eq(98.0)
    node.nhx.to_a.should eq([{"S", "human"}, {"E", "1.1.1.1"}])
    node.nhx("E").should eq("1.1.1.1")
    node.nhx("T").should be_nil
    node.comments.to_a.should eq(["&rate=1"])
    node.to_s.should eq("ADH")
    node.inspect.should eq(%(#<Bio::Tree::Node "ADH" support=98.0>))
  end

  it "defaults to no name and empty lists" do
    node = Node.new
    node.name.should be_nil
    node.support.should be_nil
    node.nhx.should be_empty
    node.comments.should be_empty
    node.to_s.should eq("")
    node.inspect.should eq("#<Bio::Tree::Node (unnamed)>")
  end

  it "is compared by identity" do
    a = Node.new("x")
    b = Node.new("x")
    (a == b).should be_false
    (a == a).should be_true
    {a => 1, b => 2}.size.should eq(2)
  end

  it "copies its lists, which are read-only" do
    comments = ["one"]
    node = Node.new(comments: comments)
    comments << "two"
    node.comments.to_a.should eq(["one"])
    expect_raises(Exception) { node.comments[0] = "x" }
  end

  it "rejects a support value that is not finite" do
    expect_raises(ArgumentError, /finite/) { Node.new(support: Float64::NAN) }
  end
end

describe Bio::Tree::Edge do
  it "joins a parent to a child with an optional length" do
    a = Node.new("a")
    b = Node.new("b")
    Edge.new(a, b, 0.5).distance.should eq(0.5)
    Edge.new(a, b).distance.should be_nil
    Edge.new(a, b, -0.1).distance.should eq(-0.1)
    Edge.new(a, b, 0.5).should eq(Edge.new(a, b, 0.5))
  end

  it "rejects loops and lengths that are not finite" do
    a = Node.new
    expect_raises(ArgumentError, /itself/) { Edge.new(a, a) }
    expect_raises(ArgumentError, /finite/) { Edge.new(a, Node.new, Float64::INFINITY) }
  end
end

describe Bio::Tree do
  describe "structure" do
    it "lists nodes and edges in preorder, children in edge order" do
      m = mammals
      m.tree.root.should be(m.root)
      m.tree.size.should eq(8)
      m.tree.nodes.map(&.name).to_a.should eq([nil, "apes", "human", "chimp", "rodents", "mouse", "rat", "vole"])
      m.tree.to_a.should eq(m.tree.nodes.to_a)
      m.tree.edges.map(&.child.name).to_a.should eq(["apes", "human", "chimp", "rodents", "mouse", "rat", "vole"])
      m.tree.postorder.map(&.name).should eq(["human", "chimp", "apes", "mouse", "rat", "vole", "rodents", nil])
    end

    it "answers parent, children, and leaf queries" do
      m = mammals
      m.tree.parent(m.root).should be_nil
      m.tree.parent_edge(m.root).should be_nil
      m.tree.parent(m.human).should be(m.apes)
      m.tree.parent_edge(m.vole).should eq(Edge.new(m.rodents, m.vole, 2.0))
      m.tree.children(m.root).should eq([m.apes, m.rodents])
      m.tree.children(m.rodents).should eq([m.mouse, m.rat, m.vole])
      m.tree.child_edges(m.apes).map(&.distance).should eq([0.5, 0.5])
      m.tree.children(m.human).should be_empty
      m.tree.leaf?(m.human).should be_true
      m.tree.leaf?(m.apes).should be_false
      m.tree.leaves.map(&.name).should eq(["human", "chimp", "mouse", "rat", "vole"])
      m.tree.includes?(m.human).should be_true
      m.tree.includes?(Node.new("human")).should be_false
    end

    it "does not let callers change it" do
      m = mammals
      m.tree.children(m.root).clear
      m.tree.child_edges(m.root).clear
      m.tree.children(m.root).size.should eq(2)
      expect_raises(Exception) { m.tree.nodes[0] = Node.new }
      expect_raises(Exception) { m.tree.edges[0] = Edge.new(m.root, Node.new) }
    end

    it "keeps the root's own branch length" do
      root = Node.new
      Bio::Tree.new(root, root_distance: 0.1).root_distance.should eq(0.1)
      Bio::Tree.new(root).root_distance.should be_nil
    end

    it "holds a single node, which is its own leaf" do
      root = Node.new("only")
      tree = Bio::Tree.new(root)
      tree.size.should eq(1)
      tree.leaves.should eq([root])
      tree.edges.should be_empty
      tree.postorder.should eq([root])
    end

    it "allows nodes with one child, and shares nodes between trees" do
      root = Node.new
      middle = Node.new
      leaf = Node.new("a")
      first = Bio::Tree.new(root, [Edge.new(root, middle), Edge.new(middle, leaf)])
      second = Bio::Tree.new(middle, [Edge.new(middle, leaf, 1.0)])
      first.children(middle).should eq([leaf])
      second.root.should be(middle)
      second.parent(leaf).should be(middle)
      first.parent_edge(leaf).try(&.distance).should be_nil
      second.parent_edge(leaf).try(&.distance).should eq(1.0)
    end

    it "builds from edges in any order" do
      root = Node.new
      inner = Node.new
      a = Node.new("a")
      b = Node.new("b")
      tree = Bio::Tree.new(root, [Edge.new(inner, a), Edge.new(root, inner), Edge.new(inner, b)])
      tree.nodes.to_a.should eq([root, inner, a, b])
    end

    it "builds a deep tree without recursion" do
      root = Node.new
      edges = [] of Edge
      parent = root
      20_000.times do
        child = Node.new
        edges << Edge.new(parent, child, 1.0)
        parent = child
      end
      tree = Bio::Tree.new(root, edges)
      tree.depth(parent).should eq(20_000)
      tree.distance(root, parent).should eq(20_000.0)
      tree.postorder.first.should be(parent)
      tree.descendants(root).size.should eq(20_000)
    end
  end

  describe "validation" do
    it "rejects a node with two parents" do
      root = Node.new
      a = Node.new
      b = Node.new
      expect_raises(ArgumentError, /more than one parent/) do
        Bio::Tree.new(root, [Edge.new(root, a), Edge.new(root, b), Edge.new(a, b)])
      end
    end

    it "rejects an edge into the root" do
      root = Node.new
      a = Node.new
      expect_raises(ArgumentError, /root/) { Bio::Tree.new(root, [Edge.new(root, a), Edge.new(a, root)]) }
    end

    it "rejects edges not connected to the root, including cycles" do
      root = Node.new
      a = Node.new
      b = Node.new
      expect_raises(ArgumentError, /1 edge\(s\) are not connected/) do
        Bio::Tree.new(root, [Edge.new(a, b)])
      end
      expect_raises(ArgumentError, /2 edge\(s\) are not connected/) do
        Bio::Tree.new(root, [Edge.new(a, b), Edge.new(b, a)])
      end
    end

    it "rejects a root branch length that is not finite" do
      expect_raises(ArgumentError, /finite/) { Bio::Tree.new(Node.new, root_distance: Float64::NAN) }
    end

    it "raises KeyError for a node that is not in the tree" do
      m = mammals
      stranger = Node.new("human")
      expect_raises(KeyError, /not in this tree/) { m.tree.parent(stranger) }
      expect_raises(KeyError) { m.tree.children(stranger) }
      expect_raises(KeyError) { m.tree.distance(m.human, stranger) }
    end
  end

  describe "paths and distances" do
    it "lists ancestors, descendants, and depth" do
      m = mammals
      m.tree.ancestors(m.human).should eq([m.apes, m.root])
      m.tree.ancestors(m.root).should be_empty
      m.tree.descendants(m.root).map(&.name).should eq(["apes", "human", "chimp", "rodents", "mouse", "rat", "vole"])
      m.tree.descendants(m.rodents).should eq([m.mouse, m.rat, m.vole])
      m.tree.descendants(m.vole).should be_empty
      m.tree.depth(m.root).should eq(0)
      m.tree.depth(m.vole).should eq(2)
    end

    it "finds the edge between adjacent nodes in either direction" do
      m = mammals
      m.tree.edge(m.human, m.apes).should eq(Edge.new(m.apes, m.human, 0.5))
      m.tree.edge(m.apes, m.human).should eq(Edge.new(m.apes, m.human, 0.5))
      m.tree.edge(m.human, m.root).should be_nil
      m.tree.edge(m.human, m.chimp).should be_nil
    end

    it "follows the path through the lowest common ancestor" do
      m = mammals
      m.tree.path(m.human, m.vole).should eq([m.human, m.apes, m.root, m.rodents, m.vole])
      m.tree.path(m.human, m.chimp).should eq([m.human, m.apes, m.chimp])
      m.tree.path(m.root, m.rat).should eq([m.root, m.rodents, m.rat])
      m.tree.path(m.rat, m.root).should eq([m.rat, m.rodents, m.root])
      m.tree.path(m.mouse, m.mouse).should eq([m.mouse])
    end

    it "sums branch lengths, and gives nil when one is unknown" do
      m = mammals
      m.tree.distance(m.human, m.vole).should eq(0.5 + 0.25 + 0.75 + 2.0)
      m.tree.distance(m.mouse, m.rat).should eq(2.0)
      m.tree.distance(m.mouse, m.mouse).should eq(0.0)

      root = Node.new
      a = Node.new
      b = Node.new
      tree = Bio::Tree.new(root, [Edge.new(root, a, 1.0), Edge.new(root, b)])
      tree.distance(root, a).should eq(1.0)
      tree.distance(a, b).should be_nil
    end

    it "finds the first node with a name, in preorder" do
      m = mammals
      m.tree.node_named("rat").should be(m.rat)
      m.tree.node_named("cat").should be_nil

      root = Node.new
      first = Node.new("x")
      second = Node.new("x")
      Bio::Tree.new(root, [Edge.new(root, first), Edge.new(root, second)]).node_named("x").should be(first)
    end
  end
end
