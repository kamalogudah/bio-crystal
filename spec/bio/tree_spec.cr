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

# A chain of *length* single-child nodes below a root, each branch 1.0 long.
private def chain(length : Int32) : {Bio::Tree, Array(Node)}
  nodes = [Node.new]
  edges = [] of Edge
  length.times do
    child = Node.new
    edges << Edge.new(nodes.last, child, 1.0)
    nodes << child
  end
  {Bio::Tree.new(nodes.first, edges), nodes}
end

describe Bio::Tree do
  describe "rootedness" do
    it "records whether the source said the tree is rooted" do
      root = Node.new
      Bio::Tree.new(root).rooted.should be_nil
      Bio::Tree.new(root, rooted: true).rooted.should be_true
      Bio::Tree.new(root, rooted: false).rooted.should be_false
    end
  end

  describe "lowest common ancestors" do
    it "finds the deepest shared ancestor of two nodes" do
      m = mammals
      m.tree.lowest_common_ancestor(m.human, m.chimp).should be(m.apes)
      m.tree.lowest_common_ancestor(m.human, m.vole).should be(m.root)
      m.tree.lowest_common_ancestor(m.vole, m.human).should be(m.root)
    end

    it "counts a node as its own ancestor" do
      m = mammals
      m.tree.lowest_common_ancestor(m.mouse, m.mouse).should be(m.mouse)
      m.tree.lowest_common_ancestor(m.rodents, m.rat).should be(m.rodents)
      m.tree.lowest_common_ancestor(m.rat, m.rodents).should be(m.rodents)
      m.tree.lowest_common_ancestor(m.root, m.human).should be(m.root)
    end

    it "finds the ancestor of a list of nodes" do
      m = mammals
      m.tree.lowest_common_ancestor([m.mouse, m.rat, m.vole]).should be(m.rodents)
      m.tree.lowest_common_ancestor([m.mouse, m.rat, m.chimp]).should be(m.root)
      m.tree.lowest_common_ancestor([m.chimp]).should be(m.chimp)
      expect_raises(ArgumentError, /No nodes/) { m.tree.lowest_common_ancestor([] of Node) }
    end

    it "raises KeyError for a node from another tree" do
      m = mammals
      expect_raises(KeyError) { m.tree.lowest_common_ancestor(m.human, Node.new) }
      expect_raises(KeyError) { m.tree.lowest_common_ancestor([m.human, Node.new]) }
    end

    it "works on a single node and on a deep chain" do
      root = Node.new
      Bio::Tree.new(root).lowest_common_ancestor(root, root).should be(root)
      tree, nodes = chain(20_000)
      tree.lowest_common_ancestor(nodes.last, nodes[5]).should be(nodes[5])
      tree.path(nodes.last, nodes.first).size.should eq(20_001)
    end
  end

  describe "neighbourhood queries" do
    it "lists the leaves of a clade, a leaf being its own" do
      m = mammals
      m.tree.leaves(m.rodents).should eq([m.mouse, m.rat, m.vole])
      m.tree.leaves(m.root).should eq(m.tree.leaves)
      m.tree.leaves(m.human).should eq([m.human])
    end

    it "lists adjacent nodes, parent first, and counts them" do
      m = mammals
      m.tree.adjacent_nodes(m.rodents).should eq([m.root, m.mouse, m.rat, m.vole])
      m.tree.adjacent_nodes(m.root).should eq([m.apes, m.rodents])
      m.tree.adjacent_nodes(m.human).should eq([m.apes])
      m.tree.degree(m.rodents).should eq(4)
      m.tree.degree(m.root).should eq(2)
      m.tree.degree(m.human).should eq(1)
      Bio::Tree.new(m.human).degree(m.human).should eq(0)
    end
  end

  describe "distances" do
    it "sums every branch, without the root's own length" do
      m = mammals
      m.tree.total_distance.should eq(0.25 + 0.5 + 0.5 + 0.75 + 1.0 + 1.0 + 2.0)
      Bio::Tree.new(Node.new, root_distance: 3.0).total_distance.should eq(0.0)
      root = Node.new
      Bio::Tree.new(root, [Edge.new(root, Node.new, 1.0), Edge.new(root, Node.new)]).total_distance.should be_nil
    end

    it "builds a symmetric distance matrix, by default of the leaves" do
      m = mammals
      matrix = m.tree.distance_matrix
      matrix.size.should eq(5)
      matrix[0].should eq([0.0, 1.0, 2.5, 2.5, 3.5])
      matrix.each_with_index { |row, i| row.each_with_index { |value, j| value.should eq(matrix[j][i]) } }
      m.tree.distance_matrix([m.apes, m.vole]).should eq([[0.0, 3.0], [3.0, 0.0]])
      m.tree.distance_matrix([] of Node).should be_empty
    end

    it "gives nil where a length is missing, and 0.0 on the diagonal" do
      root = Node.new
      a = Node.new("a")
      b = Node.new("b")
      c = Node.new("c")
      tree = Bio::Tree.new(root, [Edge.new(root, a, 1.0), Edge.new(root, b), Edge.new(root, c, 2.0)])
      tree.distance_matrix.should eq([[0.0, nil, 3.0], [nil, 0.0, nil], [3.0, nil, 0.0]])
      expect_raises(KeyError) { tree.distance_matrix([a, Node.new]) }
    end
  end

  describe "adjacency matrix" do
    it "holds the edge between adjacent nodes in both directions" do
      m = mammals
      matrix = m.tree.adjacency_matrix([m.apes, m.human, m.root, m.vole])
      matrix.should eq([
        [nil, Edge.new(m.apes, m.human, 0.5), Edge.new(m.root, m.apes, 0.25), nil],
        [Edge.new(m.apes, m.human, 0.5), nil, nil, nil],
        [Edge.new(m.root, m.apes, 0.25), nil, nil, nil],
        [nil, nil, nil, nil],
      ])
      m.tree.adjacency_matrix.size.should eq(8)
      m.tree.adjacency_matrix.sum(&.count(&.itself)).should eq(14)
    end

    it "maps each edge through a block" do
      m = mammals
      m.tree.adjacency_matrix([m.rodents, m.mouse, m.vole], &.distance).should eq([
        [nil, 1.0, 2.0], [1.0, nil, nil], [2.0, nil, nil],
      ])
      m.tree.adjacency_matrix { 1 }[0].should eq([nil, 1, nil, nil, 1, nil, nil, nil])
    end

    it "rejects a node listed twice or not in the tree" do
      m = mammals
      expect_raises(ArgumentError, /twice/) { m.tree.adjacency_matrix([m.human, m.human]) }
      expect_raises(KeyError) { m.tree.adjacency_matrix([Node.new]) }
    end
  end

  describe "subtrees" do
    it "extracts a clade with the branch above it as its root distance" do
      m = mammals
      clade = m.tree.subtree(m.rodents)
      clade.root.should be(m.rodents)
      clade.nodes.to_a.should eq([m.rodents, m.mouse, m.rat, m.vole])
      clade.edges.to_a.should eq(m.tree.child_edges(m.rodents))
      clade.root_distance.should eq(0.75)
      m.tree.subtree(m.vole).nodes.to_a.should eq([m.vole])
      m.tree.subtree(m.vole).root_distance.should eq(2.0)
      whole = m.tree.subtree(m.root)
      whole.edges.should eq(m.tree.edges)
      whole.root_distance.should be_nil
    end

    it "keeps the root distance and rooting of the whole tree" do
      root = Node.new
      leaf = Node.new
      tree = Bio::Tree.new(root, [Edge.new(root, leaf)], root_distance: 0.5, rooted: true)
      tree.subtree(root).root_distance.should eq(0.5)
      tree.subtree(leaf).root_distance.should be_nil
      tree.subtree(leaf).rooted.should be_true
    end

    it "extracts a connected set of nodes" do
      m = mammals
      tree = m.tree.subtree([m.vole, m.root, m.rodents, m.apes, m.vole])
      tree.root.should be(m.root)
      tree.nodes.to_a.should eq([m.root, m.apes, m.rodents, m.vole])
      tree.parent_edge(m.vole).try(&.distance).should eq(2.0)
      m.tree.subtree([m.human]).size.should eq(1)
    end

    it "rejects nodes that are not connected, or none" do
      m = mammals
      expect_raises(ArgumentError, /not connected/) { m.tree.subtree([m.mouse, m.rodents, m.human]) }
      expect_raises(ArgumentError, /not connected/) { m.tree.subtree([m.human, m.chimp]) }
      expect_raises(ArgumentError, /No nodes/) { m.tree.subtree([] of Node) }
      expect_raises(KeyError) { m.tree.subtree([Node.new]) }
    end

    it "extracts the smallest subtree joining nodes" do
      m = mammals
      tree = m.tree.subtree_with_all_paths([m.mouse, m.human])
      tree.nodes.to_a.should eq([m.root, m.apes, m.human, m.rodents, m.mouse])
      tree.distance(m.mouse, m.human).should eq(m.tree.distance(m.mouse, m.human))
      tree.root_distance.should be_nil

      clade = m.tree.subtree_with_all_paths([m.rat, m.vole])
      clade.nodes.to_a.should eq([m.rodents, m.rat, m.vole])
      clade.root_distance.should eq(0.75)
      m.tree.subtree_with_all_paths([m.chimp]).nodes.to_a.should eq([m.chimp])
      m.tree.subtree_with_all_paths([m.rodents, m.rat]).nodes.to_a.should eq([m.rodents, m.rat])
      expect_raises(ArgumentError) { m.tree.subtree_with_all_paths([] of Node) }
    end

    it "extracts subtrees of a deep chain" do
      tree, nodes = chain(20_000)
      tree.subtree(nodes[10]).size.should eq(19_991)
      tree.subtree_with_all_paths([nodes[3], nodes.last]).size.should eq(19_998)
    end
  end

  describe "#remove_nonsense_nodes" do
    it "removes nodes with one child and joins their branches" do
      root = Node.new("root")
      a = Node.new("a")
      inner = Node.new("inner")
      lone = Node.new("lone", support: 50.0)
      deeper = Node.new("deeper")
      b = Node.new("b")
      c = Node.new("c")
      tree = Bio::Tree.new(root, [
        Edge.new(root, a, 1.0),
        Edge.new(root, lone, 0.5),
        Edge.new(lone, deeper, 0.25),
        Edge.new(deeper, inner, 0.125),
        Edge.new(inner, b, 2.0),
        Edge.new(inner, c, 3.0),
      ], rooted: true)
      cleaned = tree.remove_nonsense_nodes
      cleaned.nodes.to_a.should eq([root, a, inner, b, c])
      cleaned.parent_edge(inner).should eq(Edge.new(root, inner, 0.875))
      cleaned.parent_edge(b).should eq(tree.parent_edge(b))
      cleaned.rooted.should be_true
      tree.size.should eq(7)
    end

    it "gives nil when a joined branch has no length" do
      root = Node.new
      lone = Node.new
      leaf = Node.new
      tree = Bio::Tree.new(root, [Edge.new(root, Node.new, 1.0), Edge.new(root, lone), Edge.new(lone, leaf, 1.0)])
      tree.remove_nonsense_nodes.parent_edge(leaf).should eq(Edge.new(root, leaf, nil))
    end

    it "replaces a root with one child by the first branching node" do
      root = Node.new
      top = Node.new
      fork = Node.new
      a = Node.new
      b = Node.new
      edges = [Edge.new(root, top, 1.0), Edge.new(top, fork, 2.0), Edge.new(fork, a), Edge.new(fork, b)]
      cleaned = Bio::Tree.new(root, edges).remove_nonsense_nodes
      cleaned.root.should be(fork)
      cleaned.root_distance.should eq(3.0)
      cleaned.size.should eq(3)
      Bio::Tree.new(root, edges, root_distance: 0.5).remove_nonsense_nodes.root_distance.should eq(3.5)
      unknown = [Edge.new(root, top), Edge.new(top, fork, 2.0), Edge.new(fork, a), Edge.new(fork, b)]
      Bio::Tree.new(root, unknown).remove_nonsense_nodes.root_distance.should be_nil
    end

    it "collapses a chain to its leaf, and leaves branching trees alone" do
      tree, nodes = chain(20_000)
      cleaned = tree.remove_nonsense_nodes
      cleaned.size.should eq(1)
      cleaned.root.should be(nodes.last)
      cleaned.root_distance.should eq(20_000.0)

      m = mammals
      same = m.tree.remove_nonsense_nodes
      same.nodes.should eq(m.tree.nodes)
      same.edges.should eq(m.tree.edges)
    end
  end

  describe "#unroot" do
    it "merges a child of a two-child root into the root" do
      m = mammals
      tree = m.tree.unroot
      tree.rooted.should be_false
      tree.root.should be(m.root)
      tree.children(m.root).should eq([m.human, m.chimp, m.rodents])
      tree.parent_edge(m.rodents).try(&.distance).should eq(1.0)
      tree.includes?(m.apes).should be_false
      tree.distance(m.human, m.vole).should eq(m.tree.distance(m.human, m.vole))
    end

    it "removes the first child that has children of its own" do
      root = Node.new
      leaf = Node.new("leaf")
      inner = Node.new("inner")
      a = Node.new
      b = Node.new
      tree = Bio::Tree.new(root, [Edge.new(root, leaf, 1.0), Edge.new(root, inner),
                                  Edge.new(inner, a, 1.0), Edge.new(inner, b, 1.0)]).unroot
      tree.children(root).should eq([leaf, a, b])
      tree.parent_edge(leaf).try(&.distance).should be_nil
    end

    it "keeps the shape of a root with three children or two leaves" do
      root = Node.new
      edges = [Edge.new(root, Node.new), Edge.new(root, Node.new), Edge.new(root, Node.new)]
      tree = Bio::Tree.new(root, edges, rooted: true).unroot
      tree.edges.to_a.should eq(edges)
      tree.rooted.should be_false
      Bio::Tree.new(root, edges[0, 2]).unroot.size.should eq(3)
      Bio::Tree.new(root).unroot.size.should eq(1)
    end
  end
end

# BioRuby's `test/unit/bio/test_tree.rb` `TestTree2` algorithm cases, restated
# with an original tree of the same shape (see LICENSES/coverage.md).
private record Placentals, tree : Bio::Tree, nodes : Array(Node), edges : Array(Edge),
  vole : Node, lemming : Node, voles : Node, gorilla : Node, orangutan : Node, apes : Node, placentals : Node

private def placentals : Placentals
  vole = Node.new("vole")
  lemming = Node.new("lemming")
  voles = Node.new("voles")
  gorilla = Node.new("gorilla")
  orangutan = Node.new("orangutan")
  apes = Node.new("apes")
  placentals = Node.new("placentals")
  edges = [
    Edge.new(voles, vole, 0.0625),
    Edge.new(voles, lemming, 0.125),
    Edge.new(placentals, voles, 0.25),
    Edge.new(apes, gorilla, 0.03125),
    Edge.new(apes, orangutan, 0.046875),
    Edge.new(placentals, apes, 0.1875),
  ]
  tree = Bio::Tree.new(placentals, edges)
  Placentals.new(tree, [vole, lemming, voles, gorilla, orangutan, apes, placentals], edges,
    vole, lemming, voles, gorilla, orangutan, apes, placentals)
end

describe "BioRuby test_tree.rb" do
  it "joins branch lengths (test_get_edge_merged), through remove_nonsense_nodes" do
    root = Node.new
    middle = Node.new
    leaf = Node.new
    tree = Bio::Tree.new(root, [Edge.new(root, Node.new), Edge.new(root, middle, 12.25), Edge.new(middle, leaf, 56.5)])
    tree.remove_nonsense_nodes.parent_edge(leaf).try(&.distance).should eq(12.25 + 56.5)
  end

  it "rejects a disconnected subtree (test_subtree)" do
    p = placentals
    expect_raises(ArgumentError) { p.tree.subtree([p.vole, p.voles, p.gorilla]) }
    tree = p.tree.subtree([p.vole, p.voles])
    tree.size.should eq(2)
    tree.edges.to_a.should eq([p.edges[0]])
  end

  it "joins nodes through every path (test_subtree_with_all_paths)" do
    p = placentals
    tree = p.tree.subtree_with_all_paths([p.vole, p.voles, p.gorilla])
    tree.size.should eq(5)
    tree.nodes.to_a.sort_by!(&.object_id).should eq([p.vole, p.voles, p.placentals, p.apes, p.gorilla].sort_by!(&.object_id))
    tree.edges.to_a.sort_by!(&.child.object_id).should eq(
      [p.edges[0], p.edges[2], p.edges[5], p.edges[3]].sort_by!(&.child.object_id))
  end

  it "lists the leaves below a node (test_leaves)" do
    p = placentals
    p.tree.leaves(p.placentals).should eq([p.vole, p.lemming, p.gorilla, p.orangutan])
  end

  it "lists adjacent nodes and their number (test_adjacent_nodes, test_out_degree)" do
    p = placentals
    p.tree.adjacent_nodes(p.voles).should eq([p.placentals, p.vole, p.lemming])
    p.tree.adjacent_nodes(p.vole).should eq([p.voles])
    p.tree.degree(p.voles).should eq(3)
    p.tree.degree(p.vole).should eq(1)
  end

  it "finds the lowest common ancestor (test_lowest_common_ancestor)" do
    p = placentals
    p.tree.lowest_common_ancestor(p.vole, p.lemming).should be(p.voles)
  end

  it "sums every branch (test_total_distance)" do
    # Every length is a binary fraction, so the sums are exact.
    placentals.tree.total_distance.should eq(0.703125)
  end

  it "builds a distance matrix (test_distance_matrix)" do
    p = placentals
    matrix = p.tree.distance_matrix([p.vole, p.lemming, p.gorilla, p.orangutan])
    matrix.should eq([
      [0.0, 0.1875, 0.53125, 0.546875],
      [0.1875, 0.0, 0.59375, 0.609375],
      [0.53125, 0.59375, 0.0, 0.078125],
      [0.546875, 0.609375, 0.078125, 0.0],
    ])
  end

  it "builds an adjacency matrix (test_adjacency_matrix, test_adjacency_matrix_with_block)" do
    p = placentals
    e = p.edges
    p.tree.adjacency_matrix(p.nodes).should eq([
      [nil, nil, e[0], nil, nil, nil, nil],
      [nil, nil, e[1], nil, nil, nil, nil],
      [e[0], e[1], nil, nil, nil, nil, e[2]],
      [nil, nil, nil, nil, nil, e[3], nil],
      [nil, nil, nil, nil, nil, e[4], nil],
      [nil, nil, nil, e[3], e[4], nil, e[5]],
      [nil, nil, e[2], nil, nil, e[5], nil],
    ])
    p.tree.adjacency_matrix(p.nodes) { |edge| edge.distance.try { |length| "%.15g" % length } }[2].should eq(
      ["0.0625", "0.125", nil, nil, nil, nil, "0.25"])
  end

  it "keeps a two-child root, which unroot removes (test_remove_nonsense_nodes)" do
    p = placentals
    p.tree.remove_nonsense_nodes.size.should eq(7)
    unrooted = p.tree.unroot.remove_nonsense_nodes
    unrooted.size.should eq(6)
    (p.nodes - unrooted.nodes.to_a).should eq([p.voles])
  end
end
