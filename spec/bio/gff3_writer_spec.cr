require "../spec_helper"

describe Bio::GFF3::Writer do
  it "writes the version line, columns, and attributes" do
    io = IO::Memory.new
    writer = Bio::GFF3::Writer.new(io)
    writer.write(Bio::GFF3::Record.new("ctg1", "gene", Bio::Span.from_one_based(2, 18, strand: Bio::Strand::Forward),
      source: "demo", score: 1.5, attributes: [Bio::GFF3::Attribute.new("ID", "g1"), Bio::GFF3::Attribute.new("Note", "a;b")]))
    io.to_s.should eq("##gff-version 3\nctg1\tdemo\tgene\t2\t18\t1.5\t+\t.\tID=g1;Note=a%3Bb\n")
  end

  it "writes unset columns as dots, the phase, and every strand" do
    io = IO::Memory.new
    writer = Bio::GFF3::Writer.new(io)
    {Bio::Strand::Reverse => "-", Bio::Strand::Unstranded => ".", Bio::Strand::Unknown => "?"}.each do |strand, symbol|
      writer.write(Bio::GFF3::Record.new("c", "CDS", Bio::Span.from_one_based(1, 3, strand: strand), phase: 2))
      io.to_s.lines.last.should eq("c\t.\tCDS\t1\t3\t.\t#{symbol}\t2\t.")
    end
  end

  it "escapes reserved characters per column" do
    escape = ->(text : String) { Bio::GFF3::Writer.escape(text) }
    escape.call("a\tb\nc%d").should eq("a%09b%0Ac%25d")
    Bio::GFF3::Writer.escape("chr 1;x", seqid: true).should eq("chr%201%3Bx")
    Bio::GFF3::Writer.escape("a;b=c&d,e", attribute: true).should eq("a%3Bb%3Dc%26d,e")
    Bio::GFF3::Writer.escape("a,b", attribute: true, value: true).should eq("a%2Cb")
    Bio::GFF3::Writer.escape("é", seqid: true).should eq("%C3%A9")
    Bio::GFF3::Writer.escape("é").should eq("é")
  end

  it "joins multiple values with commas and reads back with the reader" do
    io = IO::Memory.new
    writer = Bio::GFF3::Writer.new(io)
    writer.directive("sequence-region ctg1 1 100")
    record = Bio::GFF3::Record.new("ctg 1", "match", Bio::Span.from_one_based(5, 9, strand: Bio::Strand::Reverse), source: "s;x",
      attributes: [Bio::GFF3::Attribute.new("ID", "m=1"), Bio::GFF3::Attribute.new("Dbxref", ["A:1", "B,2"]), Bio::GFF3::Attribute.new("Target", "P1 3 9")])
    writer.write(record)
    writer.end_block
    text = io.to_s
    text.should start_with("##gff-version 3\n##sequence-region ctg1 1 100\n")
    text.should end_with("###\n")
    back = Bio::GFF3::Reader.new(IO::Memory.new(text)).to_a.first
    back.should eq(record)
    back.values("Dbxref").should eq(["A:1", "B,2"])
    back.targets.first.span.to_one_based.should eq({3, 9})
  end

  it "writes the version once, even when called first" do
    io = IO::Memory.new
    writer = Bio::GFF3::Writer.new(io)
    writer.version.version
    writer.directive("x")
    io.to_s.should eq("##gff-version 3\n##x\n")
  end
end
