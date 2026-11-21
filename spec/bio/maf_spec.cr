require "../spec_helper"

describe Bio::MAF do
  it "streams MAF blocks and converts reverse strand coordinates" do
    input = "##maf version=1\na score=5\ns ref.chr1 10 4 - 100 ACGT\ns qry.chr2 0 4 + 20 ACGT\n\n"
    block = Bio::MAF::Reader.new(IO::Memory.new(input)).next.as(Bio::MAF::Block)
    {block.sequences[0].span.start, block.sequences[0].span.stop, block.sequences[0].span.strand}.should eq({86_i64, 90_i64, Bio::Strand::Reverse})
    output = IO::Memory.new
    writer = Bio::MAF::Writer.new(output)
    writer.write(block)
    reread = Bio::MAF::Reader.new(IO::Memory.new(output.to_s)).next.as(Bio::MAF::Block)
    reread.sequences.should eq(block.sequences)
  end

  it "rejects invalid source coordinates" do
    input = "##maf version=1\na score=1\ns ref 9 4 + 10 ACGT\n\n"
    expect_raises(Bio::ParseError, /coordinates outside source/) { Bio::MAF::Reader.new(IO::Memory.new(input)).next }
  end
end
