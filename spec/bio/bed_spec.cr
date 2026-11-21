require "../spec_helper"

describe Bio::BED do
  it "streams BED12 and preserves its zero-based blocks" do
    line = "chr1\t100\t250\tgeneA\t960\t-\t120\t220\t0\t2\t50,25,\t0,125,\n"
    record = Bio::BED::Reader.new(IO::Memory.new(line)).next.as(Bio::BED::Record)
    {record.span.start, record.span.stop, record.span.strand}.should eq({100_i64, 250_i64, Bio::Strand::Reverse})
    record.block_sizes.should eq([50_i64, 25_i64])
    io = IO::Memory.new
    Bio::BED::Writer.new(io).write(record)
    Bio::BED::Reader.new(IO::Memory.new(io.to_s)).next.should eq(record)
  end

  it "rejects reversed coordinates" do
    expect_raises(Bio::ParseError, /Invalid BED record/) { Bio::BED::Record.parse("chr1\t9\t2") }
  end
end
