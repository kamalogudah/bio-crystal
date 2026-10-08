require "../../../spec_helper"

# BioRuby's `test/unit/bio/db/test_newick.rb` cases, restated with original
# trees of the same shape (see LICENSES/coverage.md). No upstream test source
# or data is copied.

# Six leaves in three clades, with lengths and a Molphy-style root support.
private TREE = <<-NEWICK
  (
    (
      AlpA01:0.00125,
      AlpB02:0.00375
    ):0.00625,
    (
      BetC03:0.0025,
      (
        BetD04:0.0015,
        BetE05:0.0035
      ):0.0005
    ):0.025,
    GamF06:0.002
  )[0.25];
  NEWICK

# Quoted labels with spaces, punctuation, and quotes; labelled internal nodes
# with spaced lengths; a Molphy-style support comment.
private QUOTED = <<-NEWICK
  (
    (
      'first leaf':0.125,
      'second (x, y)':0.25
    ) 'clade''s label' : 0.5,
    (
      '''':0.0625,
      (
        'GENE_X [family Y]':0.03125,
        unnamed_protein:1
      ) XYZ : 0.5 [87]
    ) other :1
  )top;
  NEWICK

private def named(tree : Bio::Tree, name : String) : Bio::Tree::Node
  tree.node_named(name) || raise "no node #{name}"
end

private def length_above(tree : Bio::Tree, node : Bio::Tree::Node) : Float64?
  tree.parent_edge(node).try(&.distance)
end

describe "BioRuby test_newick.rb" do
  describe "TestNewick#test_string_tree" do
    it "reads children, descendants, leaves, ancestors, and a branch length" do
      tree = Bio::Newick.parse(TREE)
      tree.children(tree.root).size.should eq(3)
      tree.descendants(tree.root).size.should eq(9)
      tree.leaves.size.should eq(6)
      leaf = named(tree, "BetD04")
      tree.ancestors(leaf).size.should eq(3)
      tree.path(tree.root, leaf)[1].should be(tree.ancestors(leaf)[1])
      parent = tree.parent(leaf) || raise "no parent"
      tree.edge(leaf, parent).try(&.distance).should eq(0.0015)
      leaf.name.should eq("BetD04")
      tree.root.support.should eq(0.25)
    end
  end

  describe "TestNewick2#test_string_tree" do
    it "reads quoted labels, internal labels, support, and distances" do
      tree = Bio::Newick.parse(QUOTED)
      tree.root.name.should eq("top")
      tree.nodes.compact_map(&.name).sort!.should eq([
        "first leaf", "second (x, y)", "clade's label", "'", "GENE_X [family Y]",
        "unnamed protein", "XYZ", "other", "top",
      ].sort)
      tree.children(tree.root).compact_map(&.name).sort!.should eq(["clade's label", "other"])
      named(tree, "XYZ").support.should eq(87.0)
      tree.distance(named(tree, "unnamed protein"), named(tree, "first leaf")).should eq(1 + 0.5 + 1 + 0.5 + 0.125)
    end
  end

  describe "TestNewickPrivate" do
    it "reads a quoted leaf label with NHX tags (test_parse_newick_leaf)" do
      tree = Bio::Newick.parse("('P:Q _R(S,T)U''s V[W]':0.75[&&NHX:S=mouse:E=2.7.1.1],b);")
      leaf = tree.leaves.first
      leaf.name.should eq("P:Q _R(S,T)U's V[W]")
      leaf.nhx("S").should eq("mouse")
      leaf.nhx("E").should eq("2.7.1.1")
      length_above(tree, leaf).should eq(0.75)
    end

    it "splits leaves at commas after NHX comments (test_parse_newick_get_tokens_for_leaf, test_parse_newick_tokenize)" do
      tree = Bio::Newick.parse("('P:Q _R(S,T)U''s V[W]':0.75[&&NHX:S=mouse:E=2.7.1.1], \n(ccc:0.4, f_g_h[&&NHX:B=50]));")
      tree.leaves.map(&.name).should eq(["P:Q _R(S,T)U's V[W]", "ccc", "f g h"])
      named(tree, "f g h").support.should eq(50.0)
      length_above(tree, named(tree, "ccc")).should eq(0.4)
    end
  end

  describe "TestNewick#test_reparse" do
    it "writes a tree that reads back to the same output" do
      text = Bio::Newick.parse(TREE).to_newick
      Bio::Newick.parse(text).to_newick.should eq(text)
      tree = Bio::Newick.parse(QUOTED)
      Bio::Newick.parse(tree.to_newick).to_newick.should eq(tree.to_newick)
    end
  end

  describe "TestBioTreeOutputPrivate" do
    it "formats labels (test_to_newick_format_label)" do
      label = ->(name : String) do
        root = Bio::Tree::Node.new
        Bio::Tree.new(root, [Bio::Tree::Edge.new(root, Bio::Tree::Node.new(name)),
                             Bio::Tree::Edge.new(root, Bio::Tree::Node.new("z"))]).to_newick[1...-5]
      end
      label.call("XYZ").should eq("XYZ")
      label.call("X Y Z").should eq("X_Y_Z")
      label.call("X Y_Z").should eq("'X Y_Z'")
      label.call("X(Y),Z").should eq("'X(Y),Z'")
      label.call("X_Y_Z").should eq("'X_Y_Z'")
    end

    it "formats a leaf (test_to_newick_format_leaf)" do
      root = Bio::Tree::Node.new
      plain = Bio::Tree::Node.new("XYZ")
      tree = Bio::Tree.new(root, [Bio::Tree::Edge.new(root, plain, 0.25), Bio::Tree::Edge.new(root, Bio::Tree::Node.new("z"))])
      tree.to_newick.should eq("(XYZ:0.25,z);\n")
      tree.to_newick(branch_lengths: false).should eq("(XYZ,z);\n")

      supported = Bio::Tree::Node.new("XYZ", support: 87.0)
      tree = Bio::Tree.new(root, [Bio::Tree::Edge.new(root, supported, 0.25), Bio::Tree::Edge.new(root, Bio::Tree::Node.new("z"))])
      tree.to_newick.should eq("(XYZ:0.25[87],z);\n")
      tree.to_newick(support: :molphy).should eq("(XYZ:0.25[87],z);\n")
      tree.to_newick(support: :none).should eq("(XYZ:0.25,z);\n")
    end

    it "writes traditional support as an internal label (test_to_newick_format_leaf, traditional)" do
      # BioRuby joins a name and support (`XYZ87:0.25`), which reads back as
      # one name; here only a node without a name takes its support as a label.
      tree = Bio::Newick.parse("((a,b)[87]:0.25,c);")
      tree.to_newick(support: :label).should eq("((a,b)87:0.25,c);\n")
      expect_raises(ArgumentError) { Bio::Newick.parse("((a,b)XYZ[87],c);").to_newick(support: :label) }
    end

    it "formats a leaf with NHX tags (test_to_newick_format_leaf_NHX)" do
      root = Bio::Tree::Node.new
      leaf = Bio::Tree::Node.new("GHI", support: 87.0,
        nhx: [{"D", "Y"}, {"E", "2.7.1.1"}, {"L", "2.5"}, {"S", "mouse"}, {"T", "10090"}, {"W", "2"}])
      tree = Bio::Tree.new(root, [Bio::Tree::Edge.new(root, leaf, 0.25), Bio::Tree::Edge.new(root, Bio::Tree::Node.new("z"))])
      tree.to_nhx.should eq("(GHI:0.25[&&NHX:B=87:D=Y:E=2.7.1.1:L=2.5:S=mouse:T=10090:W=2],z);\n")
    end
  end
end
