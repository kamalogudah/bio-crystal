require "../../spec_helper"

# Original specs. The expected drawings are fixtures in spec/fixtures/phylo,
# written by the drawing code and checked by eye against the tree (see
# LICENSES/provenance.md); a change to them is a change to the output format.

private def mammals : Bio::Tree
  Bio::Newick.parse(File.read(fixture_path("phylo", "mammals.nwk")), internal_labels: :support)
end

private def expected(name : String) : String
  File.read(fixture_path("phylo", name))
end

describe Bio::Phylo::ASCII do
  it "draws a phylogram matching the fixture" do
    mammals.to_ascii(width: 40, support: true).should eq(expected("mammals.phylogram.txt"))
  end

  it "draws a cladogram with the leaves aligned" do
    out = mammals.to_ascii(width: 30, lengths: false)
    out.should eq(expected("mammals.cladogram.txt"))
    # Every leaf name starts in the same column.
    out.lines.select(&.matches?(/[a-z]/)).map { |l| l.index(/human|chimp|mouse|rat|vole/).not_nil! }.uniq.size.should eq(1)
  end

  it "is byte-for-byte reproducible" do
    mammals.to_ascii(width: 40).should eq(mammals.to_ascii(width: 40))
  end

  it "draws two leaves, one leaf, and unnamed leaves" do
    Bio::Newick.parse("(a,b);").to_ascii(width: 20).should eq("+---------------- a\n|\n+---------------- b\n")
    Bio::Newick.parse("a;").to_ascii(width: 20).should eq("  a\n")
    Bio::Newick.parse("(,);").to_ascii(width: 20).should eq("+-----------------\n|\n+-----------------\n")
  end

  it "treats unknown lengths as 1 and negative ones as 0" do
    unknown = Bio::Newick.parse("((a,b),c);").to_ascii(width: 20)
    unknown.should eq("        +-------- a\n+-------+\n|       +-------- b\n|\n+-------- c\n")
    unknown.should eq(Bio::Newick.parse("((a:1,b:1):1,c:1);").to_ascii(width: 20))
    negative = Bio::Newick.parse("((a:-1,b:1):1,c:1);").to_ascii(width: 20)
    negative.should eq(Bio::Newick.parse("((a:0,b:1):1,c:1);").to_ascii(width: 20))
  end

  it "gives each branch at least one column even when lengths are all zero" do
    Bio::Newick.parse("((a:0,b:0):0,c:0);").to_ascii(width: 20).should eq(" +- a\n++\n|+- b\n|\n+- c\n")
  end

  it "writes internal support only where it fits" do
    wide = mammals.to_ascii(width: 80, support: true)
    wide.should contain("+--98--+")
    wide.should contain("+--76-")
    # At width 40 the 98 branch is too short for its text, so it is left out.
    mammals.to_ascii(width: 40, support: true).should_not contain("98")
    mammals.to_ascii(width: 80).should_not contain("76")
  end

  it "rejects a width below 10" do
    expect_raises(ArgumentError, /Width/) { mammals.to_ascii(width: 9) }
  end

  it "ends every row without trailing spaces" do
    mammals.to_ascii(width: 40).each_line { |l| l.should eq(l.rstrip) }
  end
end

describe Bio::Phylo::SVG do
  it "draws a phylogram matching the fixture" do
    mammals.to_svg(width: 400, support: true).should eq(expected("mammals.phylogram.svg"))
  end

  it "draws a cladogram matching the fixture" do
    mammals.to_svg(width: 300, lengths: false).should eq(expected("mammals.cladogram.svg"))
  end

  it "is byte-for-byte reproducible" do
    mammals.to_svg.should eq(mammals.to_svg)
  end

  it "escapes names" do
    svg = Bio::Newick.parse("('a<b&c\"d',x);").to_svg
    svg.should contain("a&lt;b&amp;c&quot;d")
    svg.should_not contain("a<b")
  end

  it "scales the height with the number of leaves" do
    Bio::Newick.parse("(a,b,c);").to_svg(row_height: 10, margin: 5).should contain(%(height="40"))
  end

  it "rejects a width or row height that cannot hold the drawing" do
    expect_raises(ArgumentError, /Width/) { mammals.to_svg(width: 30) }
    expect_raises(ArgumentError, /Row height/) { mammals.to_svg(row_height: 0) }
  end

  it "stays inside the stated width" do
    mammals.to_svg(width: 400).scan(/ x="([\d.]+)"/).each { |m| m[1].to_f.should be < 400.0 }
  end
end
