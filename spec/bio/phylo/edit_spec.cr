require "../../spec_helper"

# Original specs; every expected tree was derived by hand (see the comments).

private def parse(text : String) : Bio::Tree
  Bio::Newick.parse(text, internal_labels: :support)
end

private def leaf(tree : Bio::Tree, name : String) : Bio::Tree::Node
  tree.node_named(name).not_nil!
end

private def with_support(tree : Bio::Tree, value : Float64) : Bio::Tree::Node
  tree.nodes.find { |n| n.support == value }.not_nil!
end

private def nw(tree : Bio::Tree) : String
  tree.to_newick(support: :label)
end

# ((a:1,b:2)90:0.5,c:3)70:1 and (d:4,e:5)80:2 under a root of two children.
private ROOTED = "(((a:1,b:2)90:0.5,c:3)70:1,(d:4,e:5)80:2);"
# Three children at the root: an unrooted tree.
private UNROOTED = "((a:1,b:2)90:0.5,(c:3,d:4)80:0.25,e:5);"

describe "Bio::Tree#trace" do
  it "lists the nodes after the start up to and including the end" do
    t = parse(ROOTED)
    t.trace(leaf(t, "a"), leaf(t, "d")).map(&.name).should eq([nil, nil, nil, nil, "d"])
    t.trace(leaf(t, "a"), leaf(t, "a")).should be_empty
    t.trace(t.root, leaf(t, "b")).size.should eq(3)
  end
end

describe "Bio::Tree rooting" do
  it "roots on a branch at a fraction of its length, moving support with the branch" do
    t = parse(UNROOTED)
    # b's branch (2) is cut: b gets 1, the other side 1. The old root hangs below
    # the node (a,b), carrying that node's old support 90; the new (a,...) node has
    # b's (none).
    nw(t.root_on_branch(leaf(t, "b"))).should eq("[&R] (b:1,(a:1,((c:3,d:4)80:0.25,e:5)90:0.5):1);\n")
    nw(t.root_on_branch(leaf(t, "b"), 0.25)).should eq("[&R] (b:0.5,(a:1,((c:3,d:4)80:0.25,e:5)90:0.5):1.5);\n")
  end

  it "keeps the support of a cut branch on both halves" do
    t = parse(UNROOTED)
    x = with_support(t, 80.0)
    # The new root splits the branch above (c,d) (0.25): both halves are 0.125 and
    # the old root, now the other half, takes the 80.
    nw(t.root_on_branch(x)).should eq("[&R] ((c:3,d:4)80:0.125,((a:1,b:2)90:0.5,e:5)80:0.125);\n")
  end

  it "treats the two branches of a two-child root as one" do
    t = parse(ROOTED)
    # 80's branch (2) and 70's (1) make 3; 80 gets half of it.
    nw(t.root_on_branch(with_support(t, 80.0))).should eq("[&R] (((a:1,b:2)90:0.5,c:3)70:1.5,(d:4,e:5)80:1.5);\n")
    nw(t.root_on_branch(with_support(t, 70.0), 0.0)).should eq("[&R] (((a:1,b:2)90:0.5,c:3)70:0,(d:4,e:5)80:3);\n")
    nw(t.root_on_branch(with_support(t, 70.0), 1.0)).should eq("[&R] (((a:1,b:2)90:0.5,c:3)70:3,(d:4,e:5)80:0);\n")
  end

  it "removes the old root when it is left with two neighbors" do
    t = parse(ROOTED)
    # Outgroup a: the old root (two children) is spliced out, 70 and 80 joined by
    # 1 + 2; the node that was 90 is now above (c,(d,e)) and carries 90 for the
    # split {c,d,e} | {a,b}.
    nw(t.root_with_outgroup([leaf(t, "a")])).should eq("[&R] (a:0.5,(b:2,(c:3,(d:4,e:5)80:3)90:0.5):0.5);\n")
  end

  it "roots at an internal node, making the former parent its last child" do
    t = parse(UNROOTED)
    rooted = t.root_at(with_support(t, 80.0))
    nw(rooted).should eq("[&R] (c:3,d:4,((a:1,b:2)90:0.5,e:5)80:0.25);\n")
    rooted.rooted.should eq(true)
    # Joining a two-child old root: the branches 1 and 2 become one of length 3.
    r = parse(ROOTED)
    nw(r.root_at(with_support(r, 90.0))).should eq("[&R] (a:1,b:2,(c:3,(d:4,e:5)80:3)90:0.5);\n")
  end

  it "keeps distances between leaves when rerooting" do
    t = parse(ROOTED)
    before = t.distance_matrix
    after = t.root_at_midpoint.distance_matrix
    before.each_with_index { |row, i| row.each_with_index { |d, j| after[i][j].not_nil!.should be_close(d.not_nil!, 1e-12) } }
    # leaf order can differ after rerooting, so compare by name
    u = t.root_with_outgroup([leaf(t, "d"), leaf(t, "e")])
    u.distance(leaf(u, "a"), leaf(u, "e")).should eq(t.distance(leaf(t, "a"), leaf(t, "e")))
  end

  it "rejects the root, a leaf as root, bad fractions, and bad outgroups" do
    t = parse(UNROOTED)
    expect_raises(ArgumentError, /no branch/) { t.root_on_branch(t.root) }
    expect_raises(ArgumentError, /Fraction/) { t.root_on_branch(leaf(t, "a"), 1.5) }
    expect_raises(ArgumentError, /leaf/) { t.root_at(leaf(t, "a")) }
    expect_raises(ArgumentError, /empty/) { t.root_with_outgroup([] of Bio::Tree::Node) }
    expect_raises(ArgumentError, /not a clade/) { t.root_with_outgroup([leaf(t, "a"), leaf(t, "c")]) }
    expect_raises(ArgumentError, /whole tree/) { t.root_with_outgroup(t.leaves) }
    expect_raises(ArgumentError, /not a clade/) { t.root_with_outgroup([leaf(t, "a")] + [leaf(t, "b"), leaf(t, "c")]) }
  end

  it "leaves the original tree unchanged" do
    t = parse(UNROOTED)
    text = nw(t)
    t.root_on_branch(leaf(t, "b"))
    t.root_at_midpoint
    nw(t).should eq(text)
  end

  it "leaves a branch length unknown when either half is unknown" do
    t = Bio::Newick.parse("((a,b),c:1);")
    t.root_on_branch(t.node_named("a").not_nil!).edges.first.distance.should be_nil
  end
end

describe "Bio::Tree#root_at_midpoint" do
  it "roots in the middle of the longest leaf-to-leaf path" do
    # c-e is longest (3 + 1 + 2 + 5 = 11): 5.5 from c is 0.5 from the node 80.
    nw(parse(ROOTED).root_at_midpoint).should eq("[&R] (((a:1,b:2)90:0.5,c:3)70:2.5,(d:4,e:5)80:0.5);\n")
  end

  it "roots at a node when the midpoint falls on one" do
    nw(parse("((a:1,b:1)50:1,(c:1,d:1)60:1);").root_at_midpoint).should eq("[&R] ((a:1,b:1)50:1,(c:1,d:1)60:1);\n")
    # a-c = 5, midpoint 1.5 into the branch above 50 (3).
    nw(parse("((a:1,b:1)50:3,c:1,d:1);").root_at_midpoint).should eq("[&R] ((a:1,b:1)50:1.5,(c:1,d:1)50:1.5);\n")
  end

  it "handles two leaves, a long pendant branch, and no length at all" do
    parse("(a:1,b:3);").root_at_midpoint.to_newick.should eq("[&R] (a:2,b:2);\n")
    parse("(a:1,b:3,c:1);").root_at_midpoint.to_newick.should eq("[&R] (b:2,(a:1,c:1):1);\n")
    parse("(a:0,b:0);").root_at_midpoint.to_newick.should eq("(a:0,b:0);\n")
    parse("a;").root_at_midpoint.size.should eq(1)
  end

  it "needs every branch length" do
    expect_raises(ArgumentError, /unknown/) { parse("((a,b),c);").root_at_midpoint }
  end
end

describe "Bio::Tree#ladderize" do
  it "puts the smaller clades first, keeping the order of equal ones" do
    t = parse("(((a:1,b:2)90:0.5,c:3)70:1,(d:4,e:5)80:2,f:1);")
    # root: f (1 leaf), (d,e) (2), the 70 clade (3); inside it c (1) before (a,b) (2).
    nw(t.ladderize).should eq("(f:1,(d:4,e:5)80:2,(c:3,(a:1,b:2)90:0.5)70:1);\n")
    # Largest first is the order this tree is already in.
    nw(t.ladderize(descending: true)).should eq("(((a:1,b:2)90:0.5,c:3)70:1,(d:4,e:5)80:2,f:1);\n")
    nw(parse("(a:1,b:1,(c:1,d:1)50:1);").ladderize).should eq("(a:1,b:1,(c:1,d:1)50:1);\n")
  end

  it "changes nothing but order" do
    t = parse(ROOTED)
    l = t.ladderize
    l.leaves.map(&.name).to_set.should eq(t.leaves.map(&.name).to_set)
    l.total_distance.should eq(t.total_distance)
    nw(l.ladderize).should eq(nw(l))
  end
end

describe "Bio::Tree#prune" do
  it "joins the branches of a node left with one child" do
    t = parse(ROOTED)
    # (a,b)90 keeps only b: b's branch becomes 2 + 0.5.
    nw(t.prune([leaf(t, "a")])).should eq("((b:2.5,c:3)70:1,(d:4,e:5)80:2);\n")
  end

  it "makes a lone child the root, keeping the branch above it as root length" do
    t = parse(ROOTED)
    pruned = t.prune([leaf(t, "d"), leaf(t, "e")])
    nw(pruned).should eq("((a:1,b:2)90:0.5,c:3)70:1;\n")
    pruned.root_distance.should eq(1.0)
  end

  it "drops internal nodes left childless" do
    t = parse(ROOTED)
    # (a,b) goes; 70 is left with c alone, so c's branch is 3 + 1.
    nw(t.prune([leaf(t, "a"), leaf(t, "b")])).should eq("(c:4,(d:4,e:5)80:2);\n")
  end

  it "leaves one leaf as a one-node tree" do
    t = parse(ROOTED)
    one = t.prune(t.leaves.reject { |l| l.name == "e" })
    one.size.should eq(1)
    one.root.name.should eq("e")
    one.root_distance.should eq(7.0)
  end

  it "keeps a node that already had a single child" do
    t = Bio::Newick.parse("((a:1)x:1,b:1,c:1);")
    t.prune([t.node_named("c").not_nil!]).to_newick.should eq("((a:1)x:1,b:1);\n")
  end

  it "rejects an internal node, every leaf, and a foreign node" do
    t = parse(ROOTED)
    expect_raises(ArgumentError, /not a leaf/) { t.prune([with_support(t, 90.0)]) }
    expect_raises(ArgumentError, /no leaves/) { t.prune(t.leaves) }
    expect_raises(KeyError) { t.prune([Bio::Tree::Node.new("z")]) }
  end
end

describe "Bio::Tree collapsing" do
  it "removes an internal node, its children joining the parent with lengths added" do
    t = parse(ROOTED)
    nw(t.collapse([with_support(t, 90.0)])).should eq("((a:1.5,b:2.5,c:3)70:1,(d:4,e:5)80:2);\n")
  end

  it "collapses short branches and weak support" do
    t = parse(ROOTED)
    nw(t.collapse_short(0.6)).should eq("((a:1.5,b:2.5,c:3)70:1,(d:4,e:5)80:2);\n")
    nw(t.collapse_short(0.5)).should eq(nw(t)) # strictly below
    # 70 and 80 are below 85: their children join the root with 1 and 2 added.
    nw(t.collapse_support(85.0)).should eq("((a:1,b:2)90:1.5,c:4,d:6,e:7);\n")
  end

  it "never collapses an unknown length or support" do
    u = Bio::Newick.parse("((a:1,b:1),c:1);")
    u.collapse_short(10.0).to_newick.should eq("((a:1,b:1),c:1);\n")
    u.collapse_support(50.0).size.should eq(5)
  end

  it "rejects the root and leaves" do
    t = parse(ROOTED)
    expect_raises(ArgumentError, /root/) { t.collapse([t.root]) }
    expect_raises(ArgumentError, /leaf/) { t.collapse([leaf(t, "a")]) }
  end
end
