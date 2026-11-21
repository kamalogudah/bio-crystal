require "../../spec_helper"

# Original specs; the Adam examples follow the definition (Adams 1972) and were
# worked by hand.

private def t(text : String) : Bio::Tree
  Bio::Newick.parse(text)
end

private def clade_names(tree : Bio::Tree) : Set(Set(String))
  tree.nodes.reject { |n| tree.leaf?(n) || n.same?(tree.root) }.map { |n| tree.leaves(n).map(&.name.not_nil!).to_set }.to_set
end

private TREES = [
  t("((A:1,B:1):1,(C:1,D:1):1,E:2);"),
  t("((A:1,B:1):2,(C:1,E:1):1,D:2);"),
  t("((A:1,B:1):3,(C:1,D:1):1,E:2);"),
]

describe Bio::Phylo::Consensus do
  describe ".strict" do
    it "keeps only the clades in every tree, with mean lengths" do
      c = Bio::Phylo::Consensus.strict(TREES)
      clade_names(c).should eq(Set{Set{"A", "B"}})
      c.rooted.should eq(true)
      # (A,B) is 1, 2, 3 long; D is 1, 2, 1 long.
      c.to_newick(support: :label).should eq("[&R] ((A:1,B:1)100:2,C:1,D:1.3333333333333333,E:1.6666666666666667);\n")
    end

    it "returns the tree itself for one tree, and a star for disagreeing trees" do
      clade_names(Bio::Phylo::Consensus.strict([TREES[0]])).should eq(clade_names(TREES[0]))
      c = Bio::Phylo::Consensus.strict([t("((A,B),(C,D));"), t("((A,C),(B,D));")])
      clade_names(c).should be_empty
      c.leaves.size.should eq(4)
    end

    it "gives no length when a branch is unknown in one tree" do
      c = Bio::Phylo::Consensus.strict([t("((A:1,B:1):1,C:1);"), t("((A:1,B:1),C:1);")])
      c.parent_edge(c.nodes.find { |n| !c.leaf?(n) && !n.same?(c.root) }.not_nil!).not_nil!.distance.should be_nil
    end
  end

  describe ".majority" do
    it "keeps clades in more than half of the trees, with their percentage as support" do
      c = Bio::Phylo::Consensus.majority(TREES)
      clade_names(c).should eq(Set{Set{"A", "B"}, Set{"C", "D"}})
      cd = c.nodes.find { |n| c.leaves(n).map(&.name).to_set == Set{"C", "D"} && !c.leaf?(n) }.not_nil!
      cd.support.not_nil!.should be_close(200.0 / 3, 1e-9)
    end

    it "excludes a clade in exactly half the trees" do
      c = Bio::Phylo::Consensus.majority([t("((A,B),(C,D));"), t("((A,B),C,D);")] + [t("((A,C),(B,D));"), t("((A,C),B,D);")])
      clade_names(c).should be_empty
    end

    it "takes a higher threshold and rejects one below one half or above one" do
      clade_names(Bio::Phylo::Consensus.majority(TREES, 0.7)).should eq(Set{Set{"A", "B"}})
      clade_names(Bio::Phylo::Consensus.majority(TREES, 1.0)).should be_empty
      expect_raises(ArgumentError, /between 0.5 and 1.0/) { Bio::Phylo::Consensus.majority(TREES, 0.4) }
      expect_raises(ArgumentError, /between 0.5 and 1.0/) { Bio::Phylo::Consensus.majority(TREES, 1.1) }
    end

    it "compares splits when unrooted, so rooting does not matter" do
      # The same unrooted tree rooted in three places: (A,B)|(C,D,E).
      trees = [t("((A,B),(C,(D,E)));"), t("(A,(B,(C,(D,E))));"), t("(((A,B),C),(D,E));")]
      rooted = Bio::Phylo::Consensus.majority(trees)
      unrooted = Bio::Phylo::Consensus.majority(trees, rooted: false)
      clade_names(rooted).should_not eq(clade_names(unrooted))
      unrooted.rooted.should eq(false)
      unrooted.children(unrooted.root).size.should be >= 3
      # {A,B} (as the side without A: {C,D,E}) and {D,E} are in every tree.
      clade_names(unrooted).should eq(Set{Set{"C", "D", "E"}, Set{"D", "E"}})
      unrooted.nodes.select { |n| !unrooted.leaf?(n) && !n.same?(unrooted.root) }.map(&.support).compact.each { |s| s.should be > 50.0 }
    end
  end

  describe ".greedy" do
    it "adds compatible clades by frequency" do
      trees = [t("((A,B),(C,D),E);"), t("((A,B),(C,D),E);"), t("((A,C),(B,D),E);")]
      clade_names(Bio::Phylo::Consensus.greedy(trees)).should eq(Set{Set{"A", "B"}, Set{"C", "D"}})
      # A third of the trees each: all three clades conflict pairwise, the first by order wins; here only the
      # compatible ones are added.
      all = [t("((A,B),C,D);"), t("((C,D),A,B);"), t("((A,C),B,D);")]
      clade_names(Bio::Phylo::Consensus.greedy(all)).should eq(Set{Set{"A", "B"}, Set{"C", "D"}})
    end
  end

  describe ".adam" do
    it "refines the root partitions of the trees" do
      # Root partitions AB|CD and A|BCD meet in A|B|CD.
      Bio::Phylo::Consensus.adam([t("((A,B),(C,D));"), t("(A,(B,(C,D)));")]).to_newick.should eq("[&R] (A,B,(C,D));\n")
    end

    it "can hold a clade that is in none of the trees" do
      # ((AB)C)D and ((AC)B)D: both root ABC|D; inside ABC the partitions AB|C and AC|B meet in A|B|C.
      c = Bio::Phylo::Consensus.adam([t("(((A,B),C),D);"), t("(((A,C),B),D);")])
      c.to_newick.should eq("[&R] ((A,B,C),D);\n")
    end

    it "gives a tree for identical input and keeps leaves for conflicting input" do
      one = t("((A,B),(C,(D,E)));")
      clade_names(Bio::Phylo::Consensus.adam([one, one])).should eq(clade_names(one))
      c = Bio::Phylo::Consensus.adam([t("((A,B),C);"), t("((B,C),A);")])
      c.leaves.map(&.name).to_set.should eq(Set{"A", "B", "C"})
    end

    it "carries no lengths or support" do
      c = Bio::Phylo::Consensus.adam([t("((A:1,B:1):1,C:1);")])
      c.edges.all? { |e| e.distance.nil? }.should be_true
    end
  end

  describe ".frequencies" do
    it "lists clades by decreasing share" do
      Bio::Phylo::Consensus.frequencies(TREES).should eq([{["A", "B"], 1.0}, {["C", "D"], 2.0 / 3}, {["C", "E"], 1.0 / 3}])
    end
  end

  it "needs the same uniquely named leaves in every tree" do
    expect_raises(ArgumentError, /No trees/) { Bio::Phylo::Consensus.strict([] of Bio::Tree) }
    expect_raises(ArgumentError, /same leaves/) { Bio::Phylo::Consensus.strict([t("((A,B),C);"), t("((A,B),D);")]) }
    expect_raises(ArgumentError, /unique/) { Bio::Phylo::Consensus.strict([t("((A,A),C);")]) }
    expect_raises(ArgumentError, /name/) { Bio::Phylo::Consensus.strict([t("((A,),C);")]) }
  end

  it "does not depend on the order of leaves in the trees" do
    Bio::Phylo::Consensus.strict([t("((A,B),(C,D));"), t("((D,C),(B,A));")]).leaves.size.should eq(4)
    clade_names(Bio::Phylo::Consensus.strict([t("((A,B),(C,D));"), t("((D,C),(B,A));")])).should eq(Set{Set{"A", "B"}, Set{"C", "D"}})
  end
end
