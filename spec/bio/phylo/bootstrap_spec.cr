require "../../spec_helper"

# Original specs. Counts that depend on the random stream are avoided: the
# data are built so every replicate gives the same topology.

private def t(text : String) : Bio::Tree
  Bio::Newick.parse(text)
end

private def support_of(tree : Bio::Tree, *names : String) : Float64?
  wanted = names.to_a.to_set
  tree.nodes.find { |n| !tree.leaf?(n) && tree.leaves(n).map(&.name.not_nil!).to_set == wanted }.try(&.support)
end

describe Bio::Phylo::Bootstrap do
  describe ".resample" do
    it "draws as many columns as the alignment has, from its own columns" do
      a = Bio::Alignment.new({"x" => "ABCDEFGH", "y" => "abcdefgh"})
      r = Bio::Phylo::Bootstrap.resample(a, Random.new(7))
      r.length.should eq(8)
      r.names.should eq(%w(x y))
      r["x"].seq.each_char_with_index { |c, i| r["y"].seq[i].should eq(c.downcase) }
      r["x"].seq.each_char { |c| a["x"].seq.should contain(c) }
    end

    it "gives the same replicate for the same seed and different ones for different seeds" do
      a = Bio::Alignment.new({"x" => "ABCDEFGHIJKLMNOP"})
      Bio::Phylo::Bootstrap.resample(a, Random.new(3))["x"].seq.should eq(Bio::Phylo::Bootstrap.resample(a, Random.new(3))["x"].seq)
      Bio::Phylo::Bootstrap.resample(a, Random.new(3))["x"].seq.should_not eq(Bio::Phylo::Bootstrap.resample(a, Random.new(4))["x"].seq)
    end

    it "pads shorter rows with gaps and rejects an empty alignment" do
      r = Bio::Phylo::Bootstrap.resample(Bio::Alignment.new({"x" => "AAAA", "y" => "A"}), Random.new(1))
      r["y"].size.should eq(4)
      r["y"].seq.delete('A').chars.uniq.should eq(['-']) if r["y"].seq.includes?('-')
      expect_raises(ArgumentError, /no columns/) { Bio::Phylo::Bootstrap.resample(Bio::Alignment.new({"x" => ""}), Random.new(1)) }
    end
  end

  describe ".support" do
    it "gives the percentage of replicate trees holding each clade" do
      ref = t("((A,B),(C,D));")
      reps = [t("((A,B),(C,D));"), t("((A,B),(C,D));"), t("((A,B),(C,D));"), t("((A,C),(B,D));")]
      s = Bio::Phylo::Bootstrap.support(ref, reps, rooted: true)
      support_of(s, "A", "B").should eq(75.0)
      support_of(s, "C", "D").should eq(75.0)
      s.root.support.should be_nil
      s.leaves.all? { |l| l.support.nil? }.should be_true
    end

    it "gives 0 to a clade in no replicate and keeps the reference unchanged" do
      ref = t("((A,B),(C,D));")
      s = Bio::Phylo::Bootstrap.support(ref, [t("((A,C),(B,D));")], rooted: true)
      support_of(s, "A", "B").should eq(0.0)
      ref.nodes.all?(&.support.nil?).should be_true
      s.to_newick(support: :none).should eq(ref.to_newick(support: :none))
    end

    it "compares clades or splits as asked: rooting changes the answer" do
      ref = t("((A,B),(C,(D,E)));")
      # The same unrooted tree rooted next to A: (A,B) is not a clade, but {A,B}|{C,D,E} is a split.
      rerooted = t("(A,(B,(C,(D,E))));")
      support_of(Bio::Phylo::Bootstrap.support(ref, [rerooted], rooted: true), "A", "B").should eq(0.0)
      support_of(Bio::Phylo::Bootstrap.support(ref, [rerooted], rooted: false), "A", "B").should eq(100.0)
    end

    it "compares splits by default for an unrooted reference and clades for a rooted one" do
      rerooted = t("(A,(B,(C,(D,E))));")
      unrooted_ref = Bio::Newick.parse("[&U] ((A,B),C,(D,E));")
      rooted_ref = Bio::Newick.parse("[&R] ((A,B),(C,(D,E)));")
      support_of(Bio::Phylo::Bootstrap.support(unrooted_ref, [rerooted]), "A", "B").should eq(100.0)
      support_of(Bio::Phylo::Bootstrap.support(rooted_ref, [rerooted]), "A", "B").should eq(0.0)
    end

    it "counts the two halves of a split at a two-child root alike" do
      ref = Bio::Newick.parse("[&U] ((A,B),(C,D));")
      s = Bio::Phylo::Bootstrap.support(ref, [t("((A,B),(C,D));")])
      s.children(s.root).map(&.support).should eq([100.0, 100.0])
    end

    it "keeps lengths, order, and the rooted flag" do
      ref = Bio::Newick.parse("[&R] ((A:1,B:2):3,C:4):0.5;")
      s = Bio::Phylo::Bootstrap.support(ref, [ref])
      s.to_newick(support: :none).should eq(ref.to_newick(support: :none))
      s.root_distance.should eq(0.5)
      s.rooted.should eq(true)
    end

    it "rejects no replicates and replicates with other leaves" do
      ref = t("((A,B),(C,D));")
      expect_raises(ArgumentError, /No replicate/) { Bio::Phylo::Bootstrap.support(ref, [] of Bio::Tree) }
      expect_raises(ArgumentError, /same leaves/) { Bio::Phylo::Bootstrap.support(ref, [t("((A,B),(C,E));")]) }
    end
  end

  describe ".replicates and .tree" do
    # Columns 1-20 split AB|CD, so every resample has one topology.
    aln = Bio::Alignment.new({"A" => "AAAAAAAAAAAAAAAAAAAA", "B" => "AAAAAAAAAAAAAAAAAAAA",
                              "C" => "CCCCCCCCCCCCCCCCCCCC", "D" => "CCCCCCCCCCCCCCCCCCCC"})
    build = ->(x : Bio::Alignment) { Bio::Phylo::Construct.upgma(Bio::Phylo::IdentityDistance.new.matrix(x)) }

    it "builds one tree per replicate" do
      Bio::Phylo::Bootstrap.replicates(aln, 5, Random.new(1)) { |x| build.call(x) }.size.should eq(5)
      expect_raises(ArgumentError, /at least 1/) { Bio::Phylo::Bootstrap.replicates(aln, 0) { |x| build.call(x) } }
    end

    it "gives 100 to a clade every replicate supports" do
      tree = Bio::Phylo::Bootstrap.tree(aln, 20, Random.new(1), rooted: true) { |x| build.call(x) }
      support_of(tree, "A", "B").should eq(100.0)
      support_of(tree, "C", "D").should eq(100.0)
    end

    it "gives the same support for the same seed" do
      noisy = Bio::Alignment.new({"A" => "ACGTACGTAC", "B" => "ACGTACGTAA", "C" => "ACGAACGTCC", "D" => "TCGAACGTCC"})
      a = Bio::Phylo::Bootstrap.tree(noisy, 30, Random.new(5)) { |x| Bio::Phylo::Construct.neighbor_joining(Bio::Phylo::IdentityDistance.new.matrix(x)) }
      b = Bio::Phylo::Bootstrap.tree(noisy, 30, Random.new(5)) { |x| Bio::Phylo::Construct.neighbor_joining(Bio::Phylo::IdentityDistance.new.matrix(x)) }
      a.to_newick.should eq(b.to_newick)
    end
  end
end
