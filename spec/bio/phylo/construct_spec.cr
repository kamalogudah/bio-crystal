require "../../spec_helper"

# Original specs; the two worked examples are the small textbook ones for UPGMA
# (Sokal & Michener) and neighbor joining (Saitou & Nei) with five taxa a-e.

private def matrix(names, rows)
  Bio::Phylo::DistanceMatrix.new(names, rows.map(&.map(&.to_f)))
end

private def clades(tree : Bio::Tree) : Set(Set(String))
  tree.nodes.reject { |n| tree.leaf?(n) || n.same?(tree.root) }.map { |n| tree.leaves(n).map(&.name.not_nil!).to_set }.to_set
end

describe Bio::Phylo::Construct do
  describe ".upgma" do
    m = matrix(%w(a b c d e), [[0, 17, 21, 31, 23], [17, 0, 30, 34, 21], [21, 30, 0, 28, 39], [31, 34, 28, 0, 43], [23, 21, 39, 43, 0]])

    it "reproduces the published five-taxon tree with its branch lengths" do
      tree = Bio::Phylo::Construct.upgma(m)
      tree.to_newick.should eq("[&R] (((a:8.5,b:8.5):2.5,e:11):5.5,(c:14,d:14):2.5);\n")
      tree.rooted.should eq(true)
    end

    it "is ultrametric" do
      tree = Bio::Phylo::Construct.upgma(m)
      depths = tree.leaves.map { |leaf| tree.distance(tree.root, leaf).not_nil! }
      depths.each { |d| d.should be_close(16.5, 1e-12) }
    end

    it "breaks ties toward the lowest indices" do
      equal = matrix(%w(x y z), [[0, 2, 2], [2, 0, 2], [2, 2, 0]])
      Bio::Phylo::Construct.upgma(equal).to_newick.should eq("[&R] ((x:1,y:1):0,z:1);\n")
    end

    it "joins two taxa under a root at half the distance each" do
      Bio::Phylo::Construct.upgma(matrix(%w(a b), [[0, 3], [3, 0]])).to_newick.should eq("[&R] (a:1.5,b:1.5);\n")
    end

    it "rejects one taxon" do
      expect_raises(ArgumentError, /two taxa/) { Bio::Phylo::Construct.upgma(matrix(%w(a), [[0]])) }
    end
  end

  describe ".neighbor_joining" do
    names = %w(a b c d e)
    rows = [[0, 5, 9, 9, 8], [5, 0, 10, 10, 9], [9, 10, 0, 8, 7], [9, 10, 8, 0, 3], [8, 9, 7, 3, 0]]
    m = matrix(names, rows)

    it "reproduces the published five-taxon tree with its branch lengths" do
      tree = Bio::Phylo::Construct.neighbor_joining(m)
      tree.to_newick.should eq("[&U] (((a:2,b:3):3,c:4):2,d:2,e:1);\n")
      tree.rooted.should eq(false)
      tree.children(tree.root).size.should eq(3)
    end

    it "recovers every pairwise distance of an additive matrix" do
      tree = Bio::Phylo::Construct.neighbor_joining(m)
      names.each_with_index do |x, i|
        names.each_with_index do |y, j|
          tree.distance(tree.node_named(x).not_nil!, tree.node_named(y).not_nil!).not_nil!.should be_close(rows[i][j].to_f, 1e-12)
        end
      end
    end

    it "keeps negative branch lengths" do
      # d(b,c) is far larger than d(a,b) + d(a,c): a's branch is (1 + 1 - 5) / 2.
      tree = Bio::Phylo::Construct.neighbor_joining(matrix(%w(a b c), [[0, 1, 1], [1, 0, 5], [1, 5, 0]]))
      tree.parent_edge(tree.node_named("a").not_nil!).not_nil!.distance.should eq(-1.5)
      tree.total_distance.not_nil!.should be_close(-1.5 + 2.5 + 2.5, 1e-12)
    end

    it "joins two taxa with the distance split evenly" do
      Bio::Phylo::Construct.neighbor_joining(matrix(%w(a b), [[0, 3], [3, 0]])).to_newick.should eq("[&U] (a:1.5,b:1.5);\n")
    end

    it "rejects one taxon" do
      expect_raises(ArgumentError, /two taxa/) { Bio::Phylo::Construct.neighbor_joining(matrix(%w(a), [[0]])) }
    end

    it "builds a tree from an alignment" do
      aln = Bio::Alignment.new({"a" => "AAAAAAAAAA", "b" => "AAAAAAAAAC", "c" => "CCCCCAAAAA", "d" => "CCCCCAAAAC"})
      tree = Bio::Phylo::Construct.neighbor_joining(Bio::Phylo::IdentityDistance.new.matrix(aln))
      [Set{Set{"a", "b"}}, Set{Set{"c", "d"}}].should contain(clades(tree))
      tree.leaves.map(&.name).to_set.should eq(Set{"a", "b", "c", "d"})
    end
  end
end
