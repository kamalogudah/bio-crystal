require "../spec_helper"

describe Bio::SAM do
  it "streams records and converts POS/CIGAR to half-open coordinates" do
    record = Bio::SAM::Reader.new(IO::Memory.new("@HD\tVN:1.6\nq1\t0\tchr1\t10\t60\t2M1I3M1D\t*\t0\t0\tAACGT\t!!!!!\tNM:i:1\n")).next
    record.should be_a(Bio::SAM::Record)
    span = record.as(Bio::SAM::Record).reference_span.not_nil!
    {span.start, span.stop}.should eq({9_i64, 15_i64})
    io = IO::Memory.new
    Bio::SAM::Writer.new(io).write(record.as(Bio::SAM::Record))
    Bio::SAM::Reader.new(IO::Memory.new(io.to_s)).next.should eq(record)
  end

  it "returns no span for unmapped rows and rejects malformed CIGAR" do
    unmapped = Bio::SAM::Reader.new(IO::Memory.new("q\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t!!\n")).next.as(Bio::SAM::Record)
    unmapped.reference_span.should be_nil
    expect_raises(Bio::ParseError, /Malformed CIGAR/) do
      Bio::SAM::Reader.new(IO::Memory.new("q\t0\tchr\t1\t60\t2Mbad\t*\t0\t0\tAC\t!!\n")).next
    end
  end
end
