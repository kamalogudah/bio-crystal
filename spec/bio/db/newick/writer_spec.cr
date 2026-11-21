require "../../../spec_helper"

# Original test trees; not upstream data.

private alias Node = Bio::Tree::Node
private alias Edge = Bio::Tree::Edge

private def write(tree : Bio::Tree, *, indent : String? = nil, support : Bio::Newick::SupportStyle = :molphy,
                  branch_lengths : Bool = true, nhx : Bool = true, comments : Bool = true) : String
  io = IO::Memory.new
  Bio::Newick::Writer.new(io, indent: indent, support: support, branch_lengths: branch_lengths, nhx: nhx,
    comments: comments).write(tree)
  io.to_s
end

private def leaf_tree(node : Node, distance : Float64? = nil) : Bio::Tree
  root = Node.new
  Bio::Tree.new(root, [Edge.new(root, node, distance), Edge.new(root, Node.new("z"))])
end

# Same shape, labels, lengths, annotations, and rooting, compared node by
# node in preorder.
private def same_tree(a : Bio::Tree, b : Bio::Tree) : Nil
  a.size.should eq(b.size)
  a.root_distance.should eq(b.root_distance)
  a.rooted.should eq(b.rooted)
  a.nodes.zip(b.nodes) do |x, y|
    x.name.should eq(y.name)
    x.support.should eq(y.support)
    x.nhx.to_a.should eq(y.nhx.to_a)
    x.comments.to_a.should eq(y.comments.to_a)
    a.children(x).size.should eq(b.children(y).size)
    a.parent_edge(x).try(&.distance).should eq(b.parent_edge(y).try(&.distance))
  end
end

private def round_trip(text : String) : String
  tree = Bio::Newick.parse(text)
  written = tree.to_newick
  same_tree(Bio::Newick.parse(written), tree)
  written
end

private def writer_error(tree : Bio::Tree, *, support : Bio::Newick::SupportStyle = :molphy) : ArgumentError
  io = IO::Memory.new
  error = expect_raises(ArgumentError) { Bio::Newick::Writer.new(io, support: support).write(tree) }
  io.to_s.should be_empty
  error
end

describe Bio::Newick::Writer do
  describe "round trips" do
    it "writes trees back as read" do
      [
        "((human:0.5,chimp:0.5)apes:0.25[98],house_mouse:1.5)root;",
        "(a,b,c,d,e);",
        "((a,b,c)x,(d)y,((e))z);",
        "(a:1,b,(c:0,d:-0.5):2);",
        "(a:1e-08,b:12345678901234,c:0.1);",
        "a;",
        "a:0.5;",
        "(,);",
        "((a,b):0.25,c):0.125;",
        "('it''s',' x ','a_b','(1,2)','',[c]'[q]');",
        "(a[&&NHX:S=human:E=1.1.1.1:B=98:W=3],b[&rate=0.5][note]);",
        "[&R] ((a,b),c);",
        "[&U] (a,b,c);",
      ].each do |text|
        round_trip(text)
      end
    end

    it "writes the canonical form of what it reads" do
      round_trip("( a : 1.50 , 'b c' : 2E2 ) ;").should eq("(a:1.5,b_c:200);\n")
      round_trip("[&r](a_b,'c_d')'e';").should eq("[&R] (a_b,'c_d')e;\n")
      round_trip("(a:0.5,b[90]:0.5)[&&NHX:B=95]x;").should eq("(a:0.5,b:0.5[90])x[95][&&NHX:B=95];\n")
    end

    it "keeps every label character" do
      names = ["a b", "a_b", "it's", "x(y)", "p,q", "c:d", "s;t", "[c]", "tab\there", "line\nbreak",
               "", "ünïcödé", "  ", "\u{7f}", "#H1"]
      root = Node.new
      tree = Bio::Tree.new(root, names.map { |name| Edge.new(root, Node.new(name)) })
      Bio::Newick.parse(tree.to_newick).leaves.map(&.name).should eq(names)
    end

    it "writes branch lengths that read back exactly" do
      values = [0.1, 1.0 / 3, -2.5, 0.0, -0.0, 1e-300, 1.7976931348623157e+308, 123456789.125, 5e-324]
      root = Node.new
      tree = Bio::Tree.new(root, values.map { |value| Edge.new(root, Node.new, value) })
      read = Bio::Newick.parse(tree.to_newick)
      read.edges.map(&.distance).to_a.should eq(values)
      read.edges.last.distance.should eq(5e-324)
    end

    it "keeps a missing length apart from zero" do
      round_trip("(a,b:0,c:1);").should eq("(a,b:0,c:1);\n")
    end

    it "round-trips a tree nested 20 000 levels deep" do
      text = "(" * 20_000 + "a" + ")" * 20_000 + ";"
      tree = Bio::Newick.parse(text)
      tree.to_newick.should eq(text + "\n")
      # Indented output grows with the square of the depth, so a shallower tree.
      shallow = Bio::Newick.parse("(" * 1_000 + "a" + ")" * 1_000 + ";")
      Bio::Newick.parse(shallow.to_newick(indent: " ")).size.should eq(1_001)
    end
  end

  describe "labels" do
    it "writes unquoted labels when it can, with spaces as underscores" do
      write(leaf_tree(Node.new("ABC"))).should eq("(ABC,z);\n")
      write(leaf_tree(Node.new("A B C"))).should eq("(A_B_C,z);\n")
      write(leaf_tree(Node.new("ünï-côdé.1"))).should eq("(ünï-côdé.1,z);\n")
    end

    it "quotes labels with underscores, delimiters, other whitespace, or nothing" do
      write(leaf_tree(Node.new("A B_C"))).should eq("('A B_C',z);\n")
      write(leaf_tree(Node.new("A(B),C"))).should eq("('A(B),C',z);\n")
      write(leaf_tree(Node.new("it's"))).should eq("('it''s',z);\n")
      write(leaf_tree(Node.new("a;b"))).should eq("('a;b',z);\n")
      write(leaf_tree(Node.new("a\tb"))).should eq("('a\tb',z);\n")
      write(leaf_tree(Node.new(""))).should eq("('',z);\n")
      write(leaf_tree(Node.new)).should eq("(,z);\n")
    end
  end

  describe "numbers" do
    it "drops a trailing .0 and keeps exponents" do
      write(leaf_tree(Node.new("a"), 2.0)).should eq("(a:2,z);\n")
      write(leaf_tree(Node.new("a"), 1e-5)).should eq("(a:1.0e-5,z);\n")
      write(leaf_tree(Node.new("a"), 1e20)).should eq("(a:1.0e+20,z);\n")
      write(leaf_tree(Node.new("a", support: 0.95))).should eq("(a[0.95],z);\n")
    end
  end

  describe "support styles" do
    it "writes support Molphy style by default" do
      tree = Bio::Newick.parse("((a:1,b:1)x:0.5[98],c);")
      write(tree).should eq("((a:1,b:1)x:0.5[98],c);\n")
      write(tree, support: :molphy).should eq("((a:1,b:1)x:0.5[98],c);\n")
    end

    it "writes support as NHX B tags" do
      tree = Bio::Newick.parse("((a:1,b:1)x:0.5[98],c[&&NHX:S=cat]);")
      write(tree, support: :nhx).should eq("((a:1,b:1)x:0.5[&&NHX:B=98],c[&&NHX:S=cat]);\n")
      tree.to_nhx.should eq("((a:1,b:1)x:0.5[&&NHX:B=98],c[&&NHX:S=cat]);\n")
      tree.output(:nhx).should eq(tree.to_nhx)
      Bio::Newick.parse(tree.to_nhx).nodes[1].support.should eq(98.0)
    end

    it "does not repeat a B tag the node already has" do
      tree = Bio::Newick.parse("(a[&&NHX:S=x:B=70],b);")
      tree.to_nhx.should eq("(a[&&NHX:S=x:B=70],b);\n")
      write(tree, support: :nhx, nhx: false).should eq("(a[&&NHX:B=70],b);\n")
    end

    it "writes support as internal labels, read back with internal_labels: :support" do
      tree = Bio::Newick.parse("(((a,b)95:0.5,c)80,d[60]);", internal_labels: :support)
      text = write(tree, support: :label)
      text.should eq("(((a,b)95:0.5,c)80,d[60]);\n")
      same_tree(Bio::Newick.parse(text, internal_labels: :support), tree)
    end

    it "leaves support out" do
      tree = Bio::Newick.parse("((a,b)x[95],c[60]);")
      write(tree, support: :none).should eq("((a,b)x,c);\n")
    end
  end

  describe "options" do
    it "leaves out branch lengths, NHX tags, or comments" do
      tree = Bio::Newick.parse("(a:1[&&NHX:S=x][note],b:2):3;")
      write(tree, branch_lengths: false).should eq("(a[&&NHX:S=x][note],b);\n")
      write(tree, nhx: false).should eq("(a:1[note],b:2):3;\n")
      write(tree, comments: false).should eq("(a:1[&&NHX:S=x],b:2):3;\n")
    end

    it "indents one level per depth" do
      tree = Bio::Newick.parse("((a,b)x,c)r;")
      write(tree, indent: "  ").should eq("(\n  (\n    a,\n    b\n  )x,\n  c\n)r;\n")
      write(tree, indent: "\t").should eq("(\n\t(\n\t\ta,\n\t\tb\n\t)x,\n\tc\n)r;\n")
      write(tree, indent: "").should eq("(\n(\na,\nb\n)x,\nc\n)r;\n")
      write(Bio::Newick.parse("a;"), indent: "  ").should eq("a;\n")
      expect_raises(ArgumentError, /indent/) { Bio::Newick::Writer.new(IO::Memory.new, indent: "-") }
    end

    it "writes a tree's rooting before it" do
      root = Node.new
      edges = [Edge.new(root, Node.new("a")), Edge.new(root, Node.new("b"))]
      Bio::Tree.new(root, edges, rooted: true).to_newick.should eq("[&R] (a,b);\n")
      Bio::Tree.new(root, edges, rooted: false).to_newick.should eq("[&U] (a,b);\n")
      Bio::Tree.new(root, edges).to_newick.should eq("(a,b);\n")
    end
  end

  describe "errors" do
    it "rejects a tree of one node with nothing to write" do
      writer_error(Bio::Tree.new(Node.new)).message.to_s.should contain("one node")
      writer_error(Bio::Tree.new(Node.new(support: 9.0)), support: :none)
      Bio::Tree.new(Node.new, root_distance: 0.5).to_newick.should eq(":0.5;\n")
      Bio::Tree.new(Node.new("")).to_newick.should eq("'';\n")
    end

    it "rejects comments the reader would read as something else" do
      writer_error(leaf_tree(Node.new("a", comments: ["98"]))).message.to_s.should contain("support")
      writer_error(leaf_tree(Node.new("a", comments: [" 1e3 "])))
      writer_error(leaf_tree(Node.new("a", comments: ["&&NHX:S=x"]))).message.to_s.should contain("NHX")
      writer_error(leaf_tree(Node.new("a", comments: ["a]b"]))).message.to_s.should contain("unbalanced")
      writer_error(leaf_tree(Node.new("a", comments: ["[x"])))
      writer_error(Bio::Tree.new(Node.new(comments: ["&R"]))).message.to_s.should contain("rooting")
      leaf_tree(Node.new("a", comments: ["[x] y", "&R"])).to_newick.should eq("(a[[x] y][&R],z);\n")
      Bio::Tree.new(Node.new("a", comments: ["&U"])).to_newick.should eq("a[&U];\n")
      write(leaf_tree(Node.new("a", comments: ["98"])), comments: false).should eq("(a,z);\n")
    end

    it "rejects NHX tags the reader cannot read back" do
      [{"S", "a:b"}, {"S", "x]"}, {"S", "[x"}, {"", "x"}, {"a=b", "x"}, {"a b", "x"}, {"S", " x"},
       {"S", "x "}, {"S", "\u0001"}].each do |tag|
        writer_error(leaf_tree(Node.new("a", nhx: [tag]))).message.to_s.should contain("NHX tag")
      end
      write(leaf_tree(Node.new("a", nhx: [{"S", "Homo sapiens"}, {"X", ""}, {"Y", "p=q"}])))
        .should eq("(a[&&NHX:S=Homo sapiens:X=:Y=p=q],z);\n")
      write(leaf_tree(Node.new("a", nhx: [{"S", "a:b"}])), nhx: false).should eq("(a,z);\n")
    end

    it "rejects a B tag that is not a number or not the support" do
      writer_error(leaf_tree(Node.new("a", nhx: [{"B", "high"}]))).message.to_s.should contain("B=high")
      writer_error(leaf_tree(Node.new("a", nhx: [{"B", "90"}])))
      writer_error(leaf_tree(Node.new("a", nhx: [{"B", "1e999"}])))
      writer_error(leaf_tree(Node.new("a", support: 90.0, nhx: [{"B", "80"}])))
      writer_error(leaf_tree(Node.new("a", support: 90.0, nhx: [{"B", "80"}])), support: :nhx)
      root = Node.new(support: 90.0, nhx: [{"B", "80"}])
      tree = Bio::Tree.new(root, [Edge.new(root, Node.new("a")), Edge.new(root, Node.new("b"))])
      writer_error(tree, support: :label)
      write(leaf_tree(Node.new("a", support: 90.0, nhx: [{"B", "90.0"}]))).should eq("(a[90][&&NHX:B=90.0],z);\n")
    end

    it "rejects a named internal node with support in label style" do
      tree = Bio::Newick.parse("((a,b)x[95],c);")
      writer_error(tree, support: :label).message.to_s.should contain("both a name and support")
    end
  end

  it "writes several trees, and files by path" do
    io = IO::Memory.new
    writer = Bio::Newick::Writer.new(io)
    writer << Bio::Newick.parse("(a,b);") << Bio::Newick.parse("(c,(d,e));")
    io.to_s.should eq("(a,b);\n(c,(d,e));\n")
    Bio::Newick::Reader.new(IO::Memory.new(io.to_s)).map(&.size).to_a.should eq([3, 5])

    path = File.tempname("bio-newick", ".nwk")
    begin
      Bio::Newick::Writer.open(path, indent: "  ") { |file_writer| file_writer << Bio::Newick.parse("(a,b);") }
      File.read(path).should eq("(\n  a,\n  b\n);\n")
    ensure
      File.delete?(path)
    end
  end

  it "writes through Tree#output, by format name" do
    tree = Bio::Newick.parse("(a:1,b:2)[90];")
    tree.output(:newick).should eq("(a:1,b:2)[90];\n")
    tree.output("NHX").should eq("(a:1,b:2)[&&NHX:B=90];\n")
    error = expect_raises(Bio::UnknownFormatError) { tree.output(:phylip_distance_matrix) }
    error.known.should eq(["newick", "nhx"])
  end
end
