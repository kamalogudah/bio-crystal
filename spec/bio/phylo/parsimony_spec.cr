require "../../spec_helper"

# Original specs; scores were counted by hand column by column.

private def aln(pairs : Hash(String, String))
  Bio::Alignment.new(pairs)
end

# Four taxa, six columns. Columns 1-4 each split A,B | C,D; column 5 is constant;
# column 6 splits A,C | B,D.
private FOUR = {"A" => "AAGGTT", "B" => "AAGGTA", "C" => "GGAATT", "D" => "GGAATA"}

private def splits(tree : Bio::Tree) : Set(Set(String))
  tree.unroot.nodes.reject { |n| tree.leaf?(n) || n.same?(tree.unroot.root) }.map { |n| tree.unroot.leaves(n).map(&.name.not_nil!).to_set }.to_set
end

describe Bio::Phylo::Parsimony do
  it "counts the minimum changes in each column (Fitch)" do
    a = aln(FOUR)
    good = Bio::Newick.parse("((A,B),(C,D));")
    Bio::Phylo::Parsimony.site_scores(good, a).should eq([1, 1, 1, 1, 0, 2])
    Bio::Phylo::Parsimony.score(good, a).should eq(6)
    # ((A,C),(B,D)): columns 1-4 cost 2 each, column 6 costs 1.
    Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,C),(B,D));"), a).should eq(9)
  end

  it "does not depend on where the tree is rooted" do
    a = aln(FOUR)
    Bio::Phylo::Parsimony.score(Bio::Newick.parse("(A,(B,(C,D)));"), a).should eq(6)
    Bio::Phylo::Parsimony.score(Bio::Newick.parse("(A,B,(C,D));"), a).should eq(6)
  end

  it "handles a polytomy with Hartigan's rule" do
    # Star tree on four taxa: column 1 (A A G G) costs 2 (two children differ from the majority of 2 vs 2: pick one, 2 others).
    a = aln(FOUR)
    Bio::Phylo::Parsimony.site_scores(Bio::Newick.parse("(A,B,C,D);"), a).should eq([2, 2, 2, 2, 0, 2])
  end

  it "treats gaps and missing data as matching any state" do
    a = aln({"A" => "A", "B" => "-", "C" => "G", "D" => "G"})
    Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,B),(C,D));"), a).should eq(1)
    n = aln({"A" => "A", "B" => "N", "C" => "G", "D" => "G"})
    Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,C),(B,D));"), n).should eq(1)
  end

  it "expands nucleotide ambiguity codes" do
    # R is A or G, so it matches either neighbor at no cost.
    a = aln({"A" => "A", "B" => "R", "C" => "G", "D" => "G"})
    Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,B),(C,D));"), a).should eq(1)
    b = aln({"A" => "A", "B" => "R", "C" => "A", "D" => "A"})
    Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,B),(C,D));"), b).should eq(0)
    # Y (C or T) cannot match A: a change.
    c = aln({"A" => "A", "B" => "Y", "C" => "A", "D" => "A"})
    Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,B),(C,D));"), c).should eq(1)
  end

  it "scores protein alignments by letter" do
    a = Bio::Alignment.new({"A" => "MK", "B" => "MK", "C" => "LR", "D" => "LR"}, alphabet: Bio::Alignment::Alphabet::Protein)
    Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,B),(C,D));"), a).should eq(2)
    Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,C),(B,D));"), a).should eq(4)
  end

  it "ignores case" do
    Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,B),(C,D));"), aln({"A" => "a", "B" => "A", "C" => "g", "D" => "G"})).should eq(1)
  end

  it "needs leaf names to match the rows exactly" do
    a = aln(FOUR)
    expect_raises(ArgumentError, /not an alignment row/) { Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,B),(C,Z));"), a) }
    expect_raises(ArgumentError, /3 leaves/) { Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,B),C);"), a) }
    expect_raises(ArgumentError, /repeated/) { Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,B),(C,C));"), a) }
    expect_raises(ArgumentError, /needs a name/) { Bio::Phylo::Parsimony.score(Bio::Newick.parse("((A,B),(C,));"), a) }
  end

  describe ".weighted_score" do
    it "equals the Fitch score for unit costs" do
      a = aln(FOUR)
      t = Bio::Newick.parse("((A,B),(C,D));")
      Bio::Phylo::Parsimony.weighted_score(t, a) { |_, _| 1 }.should eq(6)
    end

    it "weighs transversions above transitions" do
      # A-G is a transition (1), A-C a transversion (2).
      a = aln({"A" => "A", "B" => "G", "C" => "C", "D" => "C"})
      cost = ->(x : Char, y : Char) { ("AG".includes?(x) && "AG".includes?(y)) || ("CT".includes?(x) && "CT".includes?(y)) ? 1 : 2 }
      t = Bio::Newick.parse("((A,B),(C,D));")
      # A,B: one transition (1). Root: ancestor of (A,B) is A or G; to C costs 2: total 3.
      Bio::Phylo::Parsimony.weighted_score(t, a) { |x, y| cost.call(x, y) }.should eq(3)
    end
  end

  describe ".stepwise" do
    it "adds each taxon where the score is lowest" do
      t = Bio::Phylo::Parsimony.stepwise(aln(FOUR))
      Bio::Phylo::Parsimony.score(t, aln(FOUR)).should eq(6)
      t.rooted.should eq(false)
      t.leaves.map(&.name).to_set.should eq(Set{"A", "B", "C", "D"})
      t.edges.all? { |e| e.distance.nil? }.should be_true
    end

    it "is deterministic and follows the given order" do
      a = aln(FOUR)
      Bio::Phylo::Parsimony.stepwise(a).to_newick.should eq(Bio::Phylo::Parsimony.stepwise(a).to_newick)
      Bio::Phylo::Parsimony.stepwise(a, %w(D C B A)).leaves.map(&.name).to_set.size.should eq(4)
      expect_raises(ArgumentError, /every row/) { Bio::Phylo::Parsimony.stepwise(a, %w(A B C)) }
    end

    it "makes a two-child root for two rows and rejects one" do
      Bio::Phylo::Parsimony.stepwise(aln({"x" => "A", "y" => "C"})).to_newick.should eq("[&U] (x,y);\n")
      expect_raises(ArgumentError, /at least two/) { Bio::Phylo::Parsimony.stepwise(aln({"x" => "A"})) }
    end
  end
end

# The two-leaf group of a four-taxon split, written as the side that holds A.
private def with_a(side : Set(String)) : Set(String)
  side.includes?("A") ? side : Set{"A", "B", "C", "D"} - side
end

describe Bio::Phylo::NNI do
  it "lists both rearrangements of each internal edge: 2(n - 3) trees" do
    t = Bio::Newick.parse("((A,B),(C,D));")
    n = Bio::Phylo::NNI.neighbors(t)
    n.size.should eq(2)
    # The three four-taxon topologies are AB|CD, AC|BD, AD|BC: the neighbors are the other two.
    # The three topologies on four taxa are AB|CD, AC|BD, AD|BC; the neighbors are the other two.
    n.map { |x| with_a(splits(x).first) }.to_set.should eq(Set{Set{"A", "C"}, Set{"A", "D"}})
    big = Bio::Newick.parse("(((A,B),C),(D,(E,F)));")
    Bio::Phylo::NNI.neighbors(big).size.should eq(6)
  end

  it "changes only the topology of the tree, never the leaves" do
    t = Bio::Newick.parse("(((A:1,B:2):3,C:4):5,(D:6,E:7):8);")
    Bio::Phylo::NNI.neighbors(t).each do |n|
      n.leaves.map(&.name).to_set.should eq(Set{"A", "B", "C", "D", "E"})
      n.total_distance.should eq(t.unroot.total_distance)
    end
  end

  it "has no neighbor for a star or a three-taxon tree" do
    Bio::Phylo::NNI.neighbors(Bio::Newick.parse("(A,B,C);")).should be_empty
    Bio::Phylo::NNI.neighbors(Bio::Newick.parse("(A,B,C,D);")).should be_empty
  end

  it "climbs to a local optimum" do
    a = aln(FOUR)
    start = Bio::Newick.parse("((A,C),(B,D));")
    best, score = Bio::Phylo::NNI.search(start, a)
    score.should eq(6)
    Bio::Phylo::Parsimony.score(best, a).should eq(6)
    # Already optimal: unchanged score.
    Bio::Phylo::NNI.search(Bio::Newick.parse("((A,B),(C,D));"), a)[1].should eq(6)
  end

  it "finds the best tree by search" do
    tree, score = Bio::Phylo::Parsimony.search(aln(FOUR))
    score.should eq(6)
    tree.should be_a(Bio::Tree)
  end
end
