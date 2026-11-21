require "../../spec_helper"

# Original specs. Reference values are closed forms worked by hand, not
# outputs of another program.

private def nuc(*seqs : String)
  Bio::Alignment.new(seqs.to_a.map_with_index { |s, i| {"s#{i}", s} }, alphabet: Bio::Alignment::Alphabet::Nucleotide)
end

describe Bio::Phylo::DistanceMatrix do
  it "holds a symmetric matrix by name and index" do
    m = Bio::Phylo::DistanceMatrix.new(%w(a b c), [[0.0, 1.0, 2.0], [1.0, 0.0, 3.0], [2.0, 3.0, 0.0]])
    m["a", "c"].should eq(2.0)
    m[1, 2].should eq(3.0)
    m.size.should eq(3)
    expect_raises(KeyError) { m["a", "z"] }
  end

  it "rejects a matrix that is not square, symmetric, finite, or zero on the diagonal" do
    names = %w(a b)
    expect_raises(ArgumentError, /2x2/) { Bio::Phylo::DistanceMatrix.new(names, [[0.0, 1.0]]) }
    expect_raises(ArgumentError, /symmetric/) { Bio::Phylo::DistanceMatrix.new(names, [[0.0, 1.0], [2.0, 0.0]]) }
    expect_raises(ArgumentError, /diagonal/) { Bio::Phylo::DistanceMatrix.new(names, [[1.0, 1.0], [1.0, 0.0]]) }
    expect_raises(ArgumentError, /finite/) { Bio::Phylo::DistanceMatrix.new(names, [[0.0, Float64::NAN], [Float64::NAN, 0.0]]) }
    expect_raises(ArgumentError, /unique/) { Bio::Phylo::DistanceMatrix.new(%w(a a), [[0.0, 1.0], [1.0, 0.0]]) }
  end

  it "takes the patristic distances of a tree" do
    tree = Bio::Newick.parse("((a:1,b:2):3,c:4);")
    m = Bio::Phylo::DistanceMatrix.from_tree(tree)
    m.names.should eq(%w(a b c))
    m["a", "b"].should eq(3.0)
    m["a", "c"].should eq(8.0)
    expect_raises(ArgumentError, /unknown/) { Bio::Phylo::DistanceMatrix.from_tree(Bio::Newick.parse("(a,b);")) }
    expect_raises(ArgumentError, /name/) { Bio::Phylo::DistanceMatrix.from_tree(Bio::Newick.parse("(,b:1);")) }
  end

  it "writes PHYLIP square format" do
    m = Bio::Phylo::DistanceMatrix.new(%w(a b), [[0.0, 0.5], [0.5, 0.0]])
    m.to_phylip.should eq("    2\na          0.000000 0.500000\nb          0.500000 0.000000\n")
  end
end

describe "distance calculators" do
  it "gives the proportion of differing columns as identity distance" do
    m = Bio::Phylo::IdentityDistance.new.matrix(nuc("ACGTACGTAC", "ACGTACGTAA", "TCGTACGTAA"))
    m["s0", "s1"].should be_close(0.1, 1e-12)
    m["s1", "s2"].should be_close(0.1, 1e-12)
    m["s0", "s2"].should be_close(0.2, 1e-12)
  end

  it "uses pairwise deletion for gaps, ambiguity codes, and rows shorter than the alignment" do
    # s0/s1: columns 3 (gap) and 5 (N) are dropped; 6 columns compared, 1 differs.
    a = Bio::Alignment.new({"s0" => "ACG-TNAC", "s1" => "ACTATCAA"}, alphabet: Bio::Alignment::Alphabet::Nucleotide)
    Bio::Phylo::IdentityDistance.new.between(a, "s0", "s1").should be_close(2.0 / 6, 1e-12)
    # a short row pads with gaps: only the 3 shared columns count.
    b = Bio::Alignment.new({"s0" => "ACGTAC", "s1" => "ACG"})
    Bio::Phylo::IdentityDistance.new.between(b, "s0", "s1").should eq(0.0)
  end

  it "ignores case and treats U as T" do
    Bio::Phylo::IdentityDistance.new.matrix(nuc("acgu", "ACGT"))["s0", "s1"].should eq(0.0)
  end

  it "computes Jukes-Cantor from p: p = 0.1 gives 0.1073 and 0 gives 0" do
    one_in_ten = nuc("ACGTACGTAC", "ACGTACGTAA")
    Bio::Phylo::JukesCantor.new.between(one_in_ten, "s0", "s1").should be_close(0.1073256, 1e-6)
    Bio::Phylo::JukesCantor.new.between(nuc("ACGT", "ACGT"), "s0", "s1").should eq(0.0)
  end

  it "computes Kimura 2-parameter: P = 0.10, Q = 0.05 gives 0.170181" do
    # 20 columns: two transitions (A<->G), one transversion (A<->C).
    a = nuc("AAAAAAAAAAAAAAAAAAAA", "GGAAAAAAAAAAAAAAAAAC")
    Bio::Phylo::Kimura2P.new.between(a, "s0", "s1").should be_close(0.170181, 1e-6)
  end

  it "computes the Poisson and Kimura protein corrections at p = 0.5" do
    prot = Bio::Alignment.new({"a" => "ACDEFGHIKL", "b" => "ACDEFWWWWW"}, alphabet: Bio::Alignment::Alphabet::Protein)
    Bio::Phylo::PoissonDistance.new.between(prot, "a", "b").should be_close(Math.log(2.0), 1e-12)
    Bio::Phylo::KimuraProtein.new.between(prot, "a", "b").should be_close(0.7985077, 1e-6)
  end

  it "raises for a pair with no comparable column" do
    a = Bio::Alignment.new({"x" => "AC--", "y" => "--GT"})
    expect_raises(Bio::Phylo::DistanceError, /no comparable/) { Bio::Phylo::IdentityDistance.new.matrix(a) }
  end

  it "raises for a saturated pair instead of returning infinity" do
    # p = 1 (past 0.75): Jukes-Cantor has no finite value.
    expect_raises(Bio::Phylo::DistanceError, /saturated/) { Bio::Phylo::JukesCantor.new.matrix(nuc("ACGT", "CATC")) }
    expect_raises(Bio::Phylo::DistanceError, /saturated/) { Bio::Phylo::Kimura2P.new.matrix(nuc("AAAA", "CCCC")) }
    expect_raises(Bio::Phylo::DistanceError, /saturated/) do
      Bio::Phylo::PoissonDistance.new.matrix(Bio::Alignment.new({"a" => "AC", "b" => "CA"}))
    end
  end

  it "needs two rows" do
    expect_raises(ArgumentError, /two rows/) { Bio::Phylo::IdentityDistance.new.matrix(nuc("ACGT")) }
  end
end
