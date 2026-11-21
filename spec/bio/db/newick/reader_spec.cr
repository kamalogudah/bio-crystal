require "compress/gzip"
require "../../../spec_helper"

# Original test trees; not upstream data.

private alias Labels = Bio::Newick::InternalLabels

private def parse(text : String, internal_labels : Labels = :names) : Bio::Tree
  Bio::Newick.parse(text, internal_labels: internal_labels)
end

private def trees(text : String, internal_labels : Labels = :names) : Array(Bio::Tree)
  Bio::Newick::Reader.new(IO::Memory.new(text), internal_labels: internal_labels).to_a
end

# Returns the error raised reading every tree of *text*.
private def newick_error(text : String, internal_labels : Labels = :names) : Bio::ParseError
  expect_raises(Bio::ParseError) { trees(text, internal_labels) }
end

private def names(tree : Bio::Tree) : Array(String?)
  tree.nodes.map(&.name).to_a
end

private def node(tree : Bio::Tree, name : String) : Bio::Tree::Node
  tree.node_named(name) || raise "no node #{name}"
end

# Every node's fields and branch length, in preorder.
private def summary(tree : Bio::Tree)
  tree.nodes.map do |entry|
    {entry.name, entry.support, entry.nhx.to_a, entry.comments.to_a, tree.parent_edge(entry).try(&.distance)}
  end.to_a
end

private def length(tree : Bio::Tree, name : String) : Float64?
  tree.parent_edge(node(tree, name)).try(&.distance)
end

describe Bio::Newick do
  describe "nodes" do
    it "reads leaves and internal nodes with labels" do
      tree = parse("((a,b)ab,c)root;")
      names(tree).should eq(["root", "ab", "a", "b", "c"])
      tree.leaves.map(&.name).should eq(["a", "b", "c"])
      tree.children(node(tree, "ab")).map(&.name).should eq(["a", "b"])
      tree.leaf?(node(tree, "ab")).should be_false
    end

    it "reads unlabelled nodes as nil names" do
      tree = parse("((,),);")
      tree.size.should eq(5)
      names(tree).should eq([nil, nil, nil, nil, nil])
      tree.leaves.size.should eq(3)
    end

    it "reads a single-leaf tree" do
      tree = parse("a;")
      tree.size.should eq(1)
      tree.root.name.should eq("a")
      tree.leaves.should eq([tree.root])
    end

    it "reads polytomies and single-child nodes" do
      tree = parse("(a,b,c,d,(e),((f)));")
      tree.children(tree.root).size.should eq(6)
      e_parent = tree.parent(node(tree, "e")) || raise "no parent"
      tree.children(e_parent).map(&.name).should eq(["e"])
      tree.depth(node(tree, "f")).should eq(3)
    end

    it "reads empty parentheses as one unlabelled child, as the grammar has it" do
      tree = parse("();")
      tree.size.should eq(2)
      tree.leaves.first.name.should be_nil
    end

    it "keeps duplicate labels as separate nodes" do
      tree = parse("(a,a);")
      a1, a2 = tree.leaves
      a1.should_not be(a2)
      a1.name.should eq(a2.name)
    end
  end

  describe "branch lengths" do
    it "reads lengths on leaves, internal nodes, and the root" do
      tree = parse("((a:0.1,b:0.2)ab:0.3,c:4):0.05;")
      length(tree, "a").should eq(0.1)
      length(tree, "b").should eq(0.2)
      length(tree, "ab").should eq(0.3)
      length(tree, "c").should eq(4.0)
      tree.root_distance.should eq(0.05)
    end

    it "reads unlabelled nodes with lengths" do
      tree = parse("((:1,:2):3,:4);")
      tree.edges.map(&.distance).to_a.should eq([3.0, 1.0, 2.0, 4.0])
      names(tree).uniq!.should eq([nil])
    end

    it "leaves missing lengths nil, not zero" do
      tree = parse("(a,b:0);")
      length(tree, "a").should be_nil
      length(tree, "b").should eq(0.0)
      tree.root_distance.should be_nil
    end

    it "reads signs, exponents, and leading or trailing points" do
      tree = parse("(a:-0.5,b:+2,c:1e-3,d:2.5E+2,e:.5,f:5.,g:0007);")
      %w[a b c d e f g].map { |name| length(tree, name) }.should eq([-0.5, 2.0, 0.001, 250.0, 0.5, 5.0, 7.0])
    end

    it "sums lengths along paths" do
      tree = parse("((a:1,b:2):3,(c:4,d:5):6);")
      tree.distance(node(tree, "a"), node(tree, "d")).should eq(1 + 3 + 6 + 5)
      tree.distance(node(tree, "a"), node(tree, "b")).should eq(3.0)
    end

    it "rejects a ':' without a number" do
      error = newick_error("(a:,b);")
      error.message.should eq("Missing branch length after ':', found ',' (format Newick, line 1, byte 3)")
      newick_error("(a:").message.to_s.should contain("found the end of the input")
    end

    it "rejects numbers that are not plain decimals" do
      ["1x", "inf", "nan", "Infinity", "0x1p3", "1e", "-", ".", "1.2.3", "1_000"].each do |text|
        error = newick_error("(a:#{text},b);")
        error.message.to_s.should contain(%(Invalid branch length #{text.inspect}))
        error.byte_offset.should eq(3)
      end
      newick_error("(a:1e999,b);").message.to_s.should contain("not finite")
    end
  end

  describe "labels" do
    it "reads underscores in unquoted labels as spaces" do
      parse("(Homo_sapiens,Pan__troglodytes_);").leaves.map(&.name).should eq(["Homo sapiens", "Pan  troglodytes "])
    end

    it "keeps quoted labels as written, with '' for a quote" do
      tree = parse("('Homo_sapiens','a b, (c): [d];','it''s','''','','x\ny');")
      tree.leaves.map(&.name).should eq(["Homo_sapiens", "a b, (c): [d];", "it's", "'", "", "x\ny"])
    end

    it "reads quoted internal labels and lengths after them" do
      tree = parse("((a,b)'clade A':0.5)'the root';")
      tree.root.name.should eq("the root")
      length(tree, "clade A").should eq(0.5)
    end

    it "reads UTF-8 and other punctuation in unquoted labels" do
      parse("(Æthiops,gene-1.2|x/y,#H1,a=b);").leaves.map(&.name).should eq(["Æthiops", "gene-1.2|x/y", "#H1", "a=b"])
    end

    it "reads numeric labels as names unless asked for support" do
      tree = parse("((a,b)95,(c,d)70.5)100;")
      tree.root.name.should eq("100")
      tree.root.support.should be_nil

      tree = parse("((a,b)95,(c,d)70.5)100;", :support)
      tree.root.name.should be_nil
      tree.root.support.should eq(100.0)
      tree.children(tree.root).map(&.support).should eq([95.0, 70.5])
      tree.leaves.map(&.name).should eq(["a", "b", "c", "d"])
      tree.leaves.map(&.support).uniq!.should eq([nil])
    end

    it "with support labels, reads unlabelled internal nodes and rejects other labels" do
      parse("((a,b),c);", :support).root.support.should be_nil
      error = newick_error("((a,b)clade,c);", :support)
      error.message.should eq(%(Internal label "clade" is not a support value (format Newick, line 1, byte 6)))
      newick_error("(a,b)1e999;", :support).message.to_s.should contain("not finite")
    end

    it "rejects two labels for one node and stray quotes" do
      newick_error("(a b);").message.should eq("Expected ',' or ')' after a node, found 'b' (format Newick, line 1, byte 3)")
      newick_error("('a'b);").message.to_s.should contain("found 'b'")
      newick_error("(a'b');").message.to_s.should contain(%(found '''))
      newick_error("((a)b c);").message.to_s.should contain("found 'c'")
    end

    it "rejects unterminated quotes at the opening quote" do
      error = newick_error("(a,\n'b);\n")
      error.message.should eq("Unterminated quoted label (format Newick, line 2, byte 4)")
    end

    it "rejects labels that are not UTF-8" do
      error = expect_raises(Bio::ParseError) do
        Bio::Newick::Reader.new(IO::Memory.new(Bytes['('.ord, 'a'.ord, 0xff, ')'.ord, ';'.ord])).to_a
      end
      error.message.should eq("Label is not valid UTF-8 (format Newick, line 1, byte 1)")
    end

    it "rejects control characters outside quotes" do
      newick_error("(a,\u0001b);").message.should eq("Invalid control character byte 0x01 (format Newick, line 1, byte 3)")
      parse("('a\u0001b');").leaves.first.name.should eq("a\u0001b")
    end
  end

  describe "comments" do
    it "reads a numeric comment as support" do
      tree = parse("((a,b):0.5[95],c[80])[100];")
      tree.parent(node(tree, "a")).try(&.support).should eq(95.0)
      node(tree, "c").support.should eq(80.0)
      tree.root.support.should eq(100.0)
    end

    it "reads NHX tags, with B= as support" do
      tree = parse("(ADH1:0.1[&&NHX:S=human:E=1.1.1.1:B=98:W=3],b);")
      adh = node(tree, "ADH1")
      adh.nhx.to_a.should eq([{"S", "human"}, {"E", "1.1.1.1"}, {"B", "98"}, {"W", "3"}])
      adh.nhx("S").should eq("human")
      adh.support.should eq(98.0)
      length(tree, "ADH1").should eq(0.1)
      node(tree, "b").nhx.should be_empty
    end

    it "keeps other comments on the node, in order" do
      tree = parse("(a[&rate=0.5] : 1.0 [note] , b)root[&R];")
      node(tree, "a").comments.to_a.should eq(["&rate=0.5", "note"])
      length(tree, "a").should eq(1.0)
      tree.root.comments.to_a.should eq(["&R"])
    end

    it "gives comments before a leaf's label to the leaf and skips those before '('" do
      tree = parse("[&U] ( [lead] a, [x](b)c);")
      tree.root.comments.should be_empty
      node(tree, "a").comments.to_a.should eq(["lead"])
      node(tree, "b").comments.should be_empty
      node(tree, "c").comments.should be_empty
    end

    it "reads [&R] and [&U] before a tree as its rooting" do
      parse("((a,b),c);").rooted.should be_nil
      parse("[&R] ((a,b),c);").rooted.should be_true
      parse("[&u](a,b,c);").rooted.should be_false
      parse("[note] [ &R ] [other] (a,b);").rooted.should be_true
      parse("[&R][&R](a,b);").rooted.should be_true
      parse("[&U]a;").rooted.should be_false
      parse("[&U]a;").root.comments.should be_empty
      trees("[&R](a,b);\n(c,d);\n[&U](e,f);").map(&.rooted).should eq([true, nil, false])
    end

    it "keeps [&R] elsewhere as a comment" do
      tree = parse("([&R]a,b)[&U];")
      tree.rooted.should be_nil
      node(tree, "a").comments.to_a.should eq(["&R"])
      tree.root.comments.to_a.should eq(["&U"])
      parse("( [&R] (a,b),c);").rooted.should be_nil
    end

    it "rejects a tree marked both rooted and unrooted" do
      newick_error("[&R]\n[&U](a,b);").message.should eq(
        "Tree marked both rooted and unrooted (format Newick, line 2, byte 5)")
    end

    it "reads nested comments and brackets inside quotes" do
      tree = parse("(a[outer [inner] end],'b[not a comment]');")
      node(tree, "a").comments.to_a.should eq(["outer [inner] end"])
      tree.leaves.last.name.should eq("b[not a comment]")
    end

    it "rejects two different support values and malformed NHX" do
      newick_error("(a[90][95],b);").message.should eq("Two support values for one node (format Newick, line 1, byte 6)")
      newick_error("((a,b)90[95]);", :support).message.to_s.should contain("Two support values")
      newick_error("(a[&&NHX:S],b);").message.to_s.should contain(%(Malformed NHX tag "S"))
      newick_error("(a[&&NHX:B=high],b);").message.to_s.should contain("NHX support B=high is not a number")
      newick_error("(a[&&NHX:B=1e999],b);").message.to_s.should contain("not finite")
      newick_error("(a[&&NHXS=x],b);").message.to_s.should contain("Malformed NHX comment")
      parse("(a[&&NHX:B=95][95],b);").leaves.first.support.should eq(95.0)
      agreeing = parse("((a,b)95[95]);", :support)
      agreeing.children(agreeing.root).first.support.should eq(95.0)
    end

    it "rejects unterminated comments at their opening bracket" do
      newick_error("(a,b)[x;").message.should eq("Unterminated comment (format Newick, line 1, byte 5)")
      newick_error("(a[[x],b);").message.to_s.should contain("Unterminated comment")
      newick_error("(a],b);").message.to_s.should contain("found ']'")
    end
  end

  describe "whitespace and multiple trees" do
    it "allows whitespace and line breaks between tokens" do
      tree = parse(" (\n\ta : 0.5 ,\r\n  b\n) root ;\n")
      names(tree).should eq(["root", "a", "b"])
      length(tree, "a").should eq(0.5)
    end

    it "reads one tree per ';'" do
      list = trees("(a,b);\n(c,(d,e));(f);\n\n")
      list.map(&.leaves.map(&.name)).should eq([["a", "b"], ["c", "d", "e"], ["f"]])
    end

    it "reads no trees from empty input or only whitespace and comments" do
      trees("").should be_empty
      trees(" \n[comment]\n").should be_empty
    end

    it "parses exactly one tree" do
      expect_raises(Bio::ParseError, "No tree in input (format Newick)") { parse(" ") }
      error = expect_raises(Bio::ParseError) { parse("(a,b);\n(c,d);") }
      error.message.should eq("Expected the end of the input after the tree, found '(' (format Newick, line 2, byte 7)")
      parse("(a,b); [trailing]\n").size.should eq(3)
    end
  end

  describe "malformed trees" do
    it "rejects unbalanced parentheses" do
      newick_error("((a,b);").message.should eq("Unexpected ';': 1 unclosed '(' (format Newick, line 1, byte 6)")
      newick_error("((a,b)").message.should eq("Unexpected end of input: 1 unclosed '(' (format Newick, line 1, byte 6)")
      newick_error("(a,b));").message.should eq("Unmatched ')' (format Newick, line 1, byte 5)")
      newick_error(")a;").message.to_s.should contain("Unmatched ')'")
    end

    it "rejects a missing ';'" do
      newick_error("(a,b)").message.should eq("Missing ';' at the end of the tree (format Newick, line 1, byte 5)")
      newick_error("(a,b);(c,d)").message.to_s.should contain("line 1, byte 11")
    end

    it "rejects siblings outside parentheses and text after the tree" do
      newick_error("a,b;").message.should eq("Expected ';' after the tree, found ',' (format Newick, line 1, byte 1)")
      newick_error("(a,b)c(d);").message.to_s.should contain("found '('")
    end

    it "rejects an empty tree" do
      newick_error(";").message.should eq("Empty tree (format Newick, line 1, byte 0)")
      newick_error("(a);;").message.to_s.should contain("byte 4")
    end

    it "reports line numbers past line breaks" do
      error = newick_error("(a,\nb,\nc d);")
      error.line_number.should eq(3)
      error.byte_offset.should eq(9)
      error.format.should eq("Newick")
      error.entry_id.should be_nil
    end

    it "keeps trees read before an error" do
      reader = Bio::Newick::Reader.new(IO::Memory.new("(a,b);\n(c,d"))
      reader.next.as(Bio::Tree).size.should eq(3)
      expect_raises(Bio::ParseError, /unclosed/) { reader.next }
    end
  end

  describe Bio::Newick::Reader do
    it "reads trees nested 20 000 levels deep" do
      depth = 20_000
      text = "(" * depth + "a" + ")" * depth + ";"
      tree = parse(text)
      tree.size.should eq(depth + 1)
      tree.depth(node(tree, "a")).should eq(depth)
    end

    it "reads every input chunk size the same" do
      text = "((Homo_sapiens:0.5[&&NHX:S=human],'it''s':0.25)95:1e-2[note],(c,d)'x y');\n[x](e:1);\n"
      expected = trees(text).map { |tree| summary(tree) }
      expected.size.should eq(2)
      (1..9).each do |chunk|
        reader = Bio::Newick::Reader.new(ChunkedIO.new(IO::Memory.new(text), chunk))
        reader.map { |tree| summary(tree) }.to_a.should eq(expected)
      end
    end

    it "reads gzip input, and opens paths" do
      text = "(a:1,b:2);\n(c,d);\n"
      compressed = IO::Memory.new
      Compress::Gzip::Writer.open(compressed) { |gzip| gzip << text }
      Bio::Newick::Reader.new(IO::Memory.new(compressed.to_slice)).map(&.size).to_a.should eq([3, 3])

      File.tempfile("demo", ".nwk.gz") do |file|
        file.write(compressed.to_slice)
        file.close
        Bio::Newick::Reader.open(file.path, &.map(&.leaves.size).to_a).should eq([2, 2])
      ensure
        file.delete
      end
    end

    it "closes only what it owns" do
      io = IO::Memory.new("(a,b);")
      reader = Bio::Newick::Reader.new(io)
      reader.close
      reader.closed?.should be_true
      io.closed?.should be_false

      io = IO::Memory.new("(a,b);")
      Bio::Newick::Reader.new(io, sync_close: true).close
      io.closed?.should be_true
    end

    it "limits the size of one tree" do
      reader = Bio::Newick::Reader.new(IO::Memory.new("(a,b);\n(aaaaaaaaaa,b);"), max_tree_size: 8)
      reader.next.as(Bio::Tree).size.should eq(3)
      error = expect_raises(Bio::ParseError) { reader.next }
      error.message.to_s.should contain("Tree exceeds 8 bytes")
      expect_raises(ArgumentError, /positive/) { Bio::Newick::Reader.new(IO::Memory.new, max_tree_size: 0) }
    end

    it "tracks the line number" do
      reader = Bio::Newick::Reader.new(IO::Memory.new("(a,b);\n(c,d);\n"))
      reader.next
      reader.line_number.should eq(1)
      reader.next
      reader.line_number.should eq(2)
    end

    it "builds trees that stay valid after the reader moves on" do
      reader = Bio::Newick::Reader.new(IO::Memory.new("('first label',b);('second label',d);"))
      first = reader.next.as(Bio::Tree)
      reader.next
      first.leaves.first.name.should eq("first label")
    end
  end
end
