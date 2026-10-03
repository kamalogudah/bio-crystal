require "log/spec"
require "../../../spec_helper"

# Original test records; not upstream data.

private HEADER = "##gff-version 3\n"

# A gene with two transcripts sharing an exon, a CDS split over two lines on
# the reverse strand, and a polypeptide derived from it. Lines refer forward
# and backward.
private GENE_MODEL = HEADER + <<-GFF
  ctg1\t.\texon\t100\t200\t.\t-\t.\tID=exon1;Parent=mrna1,mrna2
  ctg1\tmaker\tgene\t100\t900\t.\t-\t.\tID=gene1;Name=demo
  ctg1\t.\tmRNA\t100\t900\t.\t-\t.\tID=mrna1;Parent=gene1
  ctg1\t.\tmRNA\t100\t700\t.\t-\t.\tID=mrna2;Parent=gene1
  ctg1\t.\texon\t600\t900\t.\t-\t.\tID=exon2;Parent=mrna1
  ctg1\t.\tCDS\t650\t900\t.\t-\t0\tID=cds1;Parent=mrna1;Note=first
  ctg1\t.\tCDS\t150\t200\t.\t-\t2\tID=cds1;Parent=mrna1;Note=first;Note=second
  ctg1\t.\tpolypeptide\t150\t900\t.\t-\t.\tID=pep1;Derives_from=mrna1
  ctg1\t.\tfive_prime_UTR\t901\t950\t.\t-\t.\tParent=mrna1
  ###
  ctg2\t.\tgene\t1\t50\t.\t+\t.\tID=gene2
  GFF

private def block_of(text : String, *, lenient : Bool = false) : Bio::GFF3::Block
  Bio::GFF3::Reader.new(IO::Memory.new(text), lenient: lenient).blocks.first
end

private def line(seqid, type, first, last, strand, attributes, phase = ".") : Bio::GFF3::Record
  Bio::GFF3::Record.new(seqid, type, Bio::Span.from_one_based(first, last, strand: strand), phase: phase.to_i?,
    attributes: attributes.map { |tag, value| Bio::GFF3::Attribute.new(tag, value) })
end

describe Bio::GFF3::Block do
  it "groups the lines sharing an ID into one feature, in order of the first line" do
    block = block_of(GENE_MODEL)

    block.size.should eq(8)
    block.map(&.id).should eq(["exon1", "gene1", "mrna1", "mrna2", "exon2", "cds1", "pep1", nil])
    cds = block["cds1"]
    cds.records.size.should eq(2)
    cds.records.map(&.phase).to_a.should eq([0, 2])
    cds.records.map(&.line_number).to_a.should eq([7, 8])
    cds.type.should eq("CDS")
    cds.seqid.should eq("ctg1")
    cds.strand.should eq(Bio::Strand::Reverse)
    cds.spans.should eq([Bio::Span.from_one_based(650, 900, strand: :reverse),
                         Bio::Span.from_one_based(150, 200, strand: :reverse)])
    cds.bounds.should eq(Bio::Span.from_one_based(150, 900, strand: :reverse))
    cds.parent_ids.should eq(["mrna1"])
    cds.attributes.should eq([
      Bio::GFF3::Attribute.new("ID", "cds1"), Bio::GFF3::Attribute.new("Parent", "mrna1"),
      Bio::GFF3::Attribute.new("Note", "first"), Bio::GFF3::Attribute.new("Note", "second"),
    ])
  end

  it "resolves Parent relations in both directions, with several parents and forward references" do
    block = block_of(GENE_MODEL)
    gene = block["gene1"]
    mrna1 = block["mrna1"]

    block.roots.map(&.id).should eq(["gene1", "pep1"])
    block.children(gene).map(&.id).should eq(["mrna1", "mrna2"])
    block.children(mrna1).map { |feature| feature.id || feature.type }.should eq(%w[exon1 exon2 cds1 five_prime_UTR])
    block.children(block["mrna2"]).map(&.id).should eq(["exon1"])
    block.parents(block["exon1"]).map(&.id).should eq(["mrna1", "mrna2"])
    block.parents(gene).should be_empty
    block.children(block.features.last).should be_empty
    block.derived(mrna1).map(&.id).should eq(["pep1"])
    block["pep1"].derives_from_ids.should eq(["mrna1"])
    block["missing"]?.should be_nil
    expect_raises(KeyError) { block["missing"] }
  end

  it "ends a block at ###, so references do not cross it" do
    reader = Bio::GFF3::Reader.new(IO::Memory.new(GENE_MODEL))
    blocks = reader.blocks.to_a

    blocks.map(&.size).should eq([8, 1])
    blocks[1]["gene2"].seqid.should eq("ctg2")
    blocks[1]["gene1"]?.should be_nil

    text = HEADER + "c\t.\tgene\t1\t9\t.\t+\t.\tID=g\n###\nc\t.\tmRNA\t1\t9\t.\t+\t.\tID=m;Parent=g\n"
    error = expect_raises(Bio::ParseError) { Bio::GFF3::Reader.new(IO::Memory.new(text)).blocks.to_a }
    error.message.should eq("Parent g of m is not an ID in this block (format GFF3, line 4, byte 44, entry m)")
  end

  it "reads one block from a file without ###, and continues where #next stopped" do
    text = HEADER + "c\t.\tgene\t1\t9\t.\t+\t.\tID=a\nc\t.\tgene\t1\t9\t.\t+\t.\tID=b\nc\t.\tgene\t1\t9\t.\t+\t.\tID=c\n"
    reader = Bio::GFF3::Reader.new(IO::Memory.new(text))
    reader.next.as(Bio::GFF3::Record).id.should eq("a")
    blocks = [] of Bio::GFF3::Block
    reader.each_block { |block| blocks << block }
    blocks.map(&.map(&.id)).should eq([["b", "c"]])
    reader.next_block.should be_nil
  end

  it "rejects lines that share an ID but not the seqid or type" do
    text = HEADER + "c\t.\tCDS\t1\t9\t.\t+\t0\tID=x\nd\t.\tCDS\t20\t29\t.\t+\t0\tID=x\n"
    error = expect_raises(Bio::ParseError) { block_of(text) }
    error.message.should eq("Line of feature x has seqid d and type CDS, but its first line (line 2) " \
                            "has seqid c and type CDS (format GFF3, line 3, byte 39, entry x)")

    text = HEADER + "c\t.\tCDS\t1\t9\t.\t+\t0\tID=x\nc\t.\texon\t20\t29\t.\t+\t.\tID=x\n"
    expect_raises(Bio::ParseError, /has seqid c and type exon/) { block_of(text) }
  end

  it "rejects a Parent or Derives_from naming no ID" do
    text = HEADER + "c\t.\texon\t1\t9\t.\t+\t.\tID=e;Parent=nowhere\n"
    expect_raises(Bio::ParseError, "Parent nowhere of e is not an ID in this block (format GFF3, line 2, byte 16, entry e)") do
      block_of(text)
    end
    text = HEADER + "c\t.\tpolypeptide\t1\t9\t.\t+\t.\tDerives_from=x\n"
    expect_raises(Bio::ParseError, "Derives_from x of polypeptide is not an ID in this block (format GFF3, line 2, byte 16)") do
      block_of(text)
    end
  end

  it "recovers in lenient mode" do
    text = HEADER + "c\t.\tCDS\t1\t9\t.\t+\t0\tID=x\nd\t.\tCDS\t20\t29\t.\t+\t0\tID=x\n" \
                    "c\t.\texon\t1\t9\t.\t+\t.\tID=e;Parent=x,nowhere\n"
    Log.capture("bio.gff3") do |logs|
      block = block_of(text, lenient: true)

      block.map(&.id).should eq(["x", "e"])
      block["x"].records.size.should eq(1)
      block.parents(block["e"]).map(&.id).should eq(["x"])
      block["e"].parent_ids.should eq(["x", "nowhere"])

      logs.next(:warn, /\ALine of feature x has seqid d .*line 3,.*; skipped the line\z/)
      logs.next(:warn, /\AParent nowhere of e is not an ID .*line 4,.*; left the link unresolved\z/)
      logs.entry.exception.should be_a(Bio::ParseError)
      logs.empty
    end
  end

  it "builds from records made in code" do
    block = Bio::GFF3::Block.new([
      line("c", "gene", 1, 90, Bio::Strand::Forward, {"ID" => "g1"}),
      line("c", "mRNA", 1, 90, Bio::Strand::Forward, {"ID" => "m1", "Parent" => "g1"}),
    ])
    block.children(block["g1"]).map(&.id).should eq(["m1"])
    error = expect_raises(Bio::ParseError) { Bio::GFF3::Block.new([line("c", "exon", 1, 9, Bio::Strand::Forward, {"Parent" => "m"})]) }
    error.message.should eq("Parent m of exon is not an ID in this block (format GFF3)")
  end

  it "matches the documented example" do
    gff = "##gff-version 3\n" \
          "c\t.\tgene\t1\t90\t.\t+\t.\tID=g1\n" \
          "c\t.\tmRNA\t1\t90\t.\t+\t.\tID=m1;Parent=g1\n" \
          "c\t.\texon\t1\t30\t.\t+\t.\tParent=m1\n" \
          "c\t.\texon\t61\t90\t.\t+\t.\tParent=m1\n"
    block = Bio::GFF3::Reader.new(IO::Memory.new(gff)).blocks.first
    block.roots.map(&.id).should eq(["g1"])
    block.children(block["m1"]).map(&.type).should eq(["exon", "exon"])
    block.parents(block.features.last).map(&.id).should eq(["m1"])
  end
end

describe Bio::GFF3::Feature do
  it "joins the lines of a multi-line feature in biological order" do
    block = block_of(GENE_MODEL)
    feature = block["cds1"].to_feature

    feature.feature.should eq("CDS")
    feature.position.should eq("complement(join(150..200,650..900))")
    feature.locations.spans.map(&.to_range).should eq([649...900, 149...200])
    feature.qualifiers.map { |qualifier| {qualifier.qualifier, qualifier.value} }.to_a.should eq([
      {"ID", "cds1"}, {"Parent", "mrna1"}, {"Note", "first"}, {"Note", "second"},
    ])
    feature.qualifiers.all?(&.quoted?).should be_true

    forward = Bio::GFF3::Feature.new([
      line("c", "CDS", 50, 60, Bio::Strand::Forward, {"ID" => "f"}, "0"),
      line("c", "CDS", 10, 20, Bio::Strand::Forward, {"ID" => "f"}, "1"),
    ])
    forward.to_feature.position.should eq("join(10..20,50..60)")
  end

  it "writes a single line as one location, with one qualifier per value" do
    gene = block_of(GENE_MODEL)["exon1"].to_feature
    gene.position.should eq("complement(100..200)")
    gene.values("Parent").should eq(["mrna1", "mrna2"])

    unstranded = Bio::GFF3::Feature.new([line("c", "region", 5, 9, Bio::Strand::Unstranded, {} of String => String)])
    unstranded.to_feature.position.should eq("5..9")
    unstranded.id.should be_nil
    unstranded.strand.should eq(Bio::Strand::Unstranded)
  end

  it "keeps the order read when strands are mixed" do
    mixed = Bio::GFF3::Feature.new([
      line("c", "exon", 50, 60, Bio::Strand::Forward, {"ID" => "t"}),
      line("c", "exon", 10, 20, Bio::Strand::Reverse, {"ID" => "t"}),
    ])
    mixed.strand.should be_nil
    mixed.bounds.strand.should eq(Bio::Strand::Unknown)
    mixed.to_feature.position.should eq("join(50..60,complement(10..20))")
  end

  it "rejects lines that cannot form one feature" do
    expect_raises(ArgumentError) { Bio::GFF3::Feature.new([] of Bio::GFF3::Record) }
    expect_raises(ArgumentError) do
      Bio::GFF3::Feature.new([line("c", "exon", 1, 2, Bio::Strand::Forward, {"ID" => "a"}),
                              line("c", "exon", 3, 4, Bio::Strand::Forward, {"ID" => "b"})])
    end
    expect_raises(ArgumentError) do
      Bio::GFF3::Feature.new([line("c", "exon", 1, 2, Bio::Strand::Forward, {"Note" => "a"}),
                              line("c", "exon", 3, 4, Bio::Strand::Forward, {"Note" => "a"})])
    end
  end

  it "converts every feature of a block" do
    features = block_of(GENE_MODEL).to_features
    features.map(&.feature).should eq(%w[exon gene mRNA mRNA exon CDS polypeptide five_prime_UTR])
    features[1]["Name"].should eq("demo")
  end

  it "matches the documented example" do
    cds = Bio::GFF3::Feature.new([
      Bio::GFF3::Record.new("ctg1", "CDS", Bio::Span.from_one_based(30, 45, strand: :reverse), phase: 0,
        attributes: [Bio::GFF3::Attribute.new("ID", "cds1")]),
      Bio::GFF3::Record.new("ctg1", "CDS", Bio::Span.from_one_based(5, 10, strand: :reverse), phase: 2,
        attributes: [Bio::GFF3::Attribute.new("ID", "cds1")]),
    ])
    cds.spans.map(&.to_range).should eq([29...45, 4...10])
    cds.bounds.to_range.should eq(4...45)
    cds.to_feature.position.should eq("complement(join(5..10,30..45))")
  end
end

describe Bio::GFF3::Record do
  it "converts a line to a Bio::Feature" do
    line = "ctg123\tsrc\tCDS\t456\t788\t1e-10\t-\t2\tID=cds1;Parent=mrna1,mrna2;Note=a%3Bb"
    record = Bio::GFF3::Reader.new(IO::Memory.new("##gff-version 3\n#{line}\n")).first

    record.seqid.should eq("ctg123")
    record.span.to_range.should eq(455...788)
    record.strand.should eq(Bio::Strand::Reverse)
    record.score.should eq(1.0e-10)
    record.phase.should eq(2)
    record.id.should eq("cds1")
    record.parent_ids.should eq(["mrna1", "mrna2"])
    record["Note"]?.should eq("a;b")
    feature = record.to_feature
    feature.position.should eq("complement(456..788)")
    feature.locations.spans.should eq([Bio::Span.from_one_based(456, 788, strand: :reverse)])
    feature.qualifiers.map(&.to_s).to_a.should eq([%(/ID="cds1"), %(/Parent="mrna1"), %(/Parent="mrna2"), %(/Note="a;b")])
    record.inspect.should eq("#<Bio::GFF3::Record ctg123 CDS 456..788 - ID=cds1>")
  end

  it "validates records made in code" do
    span = Bio::Span.new(0, 9)
    expect_raises(ArgumentError) { Bio::GFF3::Record.new("", "gene", span) }
    expect_raises(ArgumentError) { Bio::GFF3::Record.new("c", "", span) }
    expect_raises(ArgumentError) { Bio::GFF3::Record.new("c", "gene", Bio::Span.new(3, 3)) }
    expect_raises(ArgumentError) { Bio::GFF3::Record.new("c", "gene", span.copy_with(accession: "X1.1")) }
    expect_raises(ArgumentError) { Bio::GFF3::Record.new("c", "CDS", span, phase: 3) }
    expect_raises(ArgumentError) do
      Bio::GFF3::Record.new("c", "match", span, attributes: [Bio::GFF3::Attribute.new("Target", "t 5")])
    end
    expect_raises(ArgumentError) { Bio::GFF3::Attribute.new("", "x") }
    expect_raises(ArgumentError) { Bio::GFF3::Attribute.new("Note", [] of String) }

    made = Bio::GFF3::Record.new("c", "match", span, attributes: [Bio::GFF3::Attribute.new("Target", "t 5 9")])
    made.targets.map(&.span.to_range).to_a.should eq([4...9])
    made.line_number.should be_nil
  end

  it "compares columns, not positions" do
    a = Bio::GFF3::Reader.new(IO::Memory.new("##gff-version 3\nc\t.\tgene\t1\t9\t.\t+\t.\tID=g\n")).first
    b = Bio::GFF3::Reader.new(IO::Memory.new("##gff-version 3\n\n\nc\t.\tgene\t1\t9\t.\t+\t.\tID=g\n")).first
    a.byte_offset.should_not eq(b.byte_offset)
    a.should eq(b)
    a.hash.should eq(b.hash)
  end
end
