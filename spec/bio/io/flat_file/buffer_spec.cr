require "../../../spec_helper"

private def buffer(text : String, chunk : Int32 = 1) : Bio::FlatFile::Buffer
  Bio::FlatFile::Buffer.new(ChunkedIO.new(IO::Memory.new(text), chunk))
end

describe Bio::FlatFile::Buffer do
  it "reads lines with their line breaks and tracks line numbers and offsets" do
    input = buffer("ab\r\ncd\n\nlast")
    line = IO::Memory.new

    input.read_line(line).should be_true
    line.to_s.should eq("ab\r\n")
    {input.line_number, input.byte_offset}.should eq({2, 4})

    input.skip_line.should be_true
    input.read_line(line).should be_true
    line.to_s.should eq("ab\r\n\n")
    {input.line_number, input.byte_offset}.should eq({4, 8})

    input.read_line(line).should be_true
    line.to_s.should eq("ab\r\n\nlast")
    input.eof?.should be_true
    input.read_line(line).should be_false
    input.skip_line.should be_false
    {input.line_number, input.byte_offset}.should eq({4, 12})
  end

  it "peeks across reads without consuming, even from a one-byte-per-read IO" do
    input = buffer(">header\nACGT\n")

    input.peek(3).should eq(">he".to_slice)
    input.line_starts_with?(">".to_slice).should be_true
    input.line_starts_with?(">x".to_slice).should be_false
    input.byte_offset.should eq(0)
    input.peek(100).should eq(">header\nACGT\n".to_slice)
  end

  it "peeks after partly consuming the buffer, keeping offsets right" do
    text = "x" * 5000 + "\n>next\n"
    input = Bio::FlatFile::Buffer.new(ChunkedIO.new(IO::Memory.new(text), 4096), 4096)

    input.skip_line.should be_true
    input.byte_offset.should eq(5001)
    input.line_starts_with?(">next".to_slice).should be_true
    input.byte_offset.should eq(5001)
    line = IO::Memory.new
    input.read_line(line)
    line.to_s.should eq(">next\n")
  end

  it "reads lines longer than its capacity" do
    long = "A" * 20_000
    input = Bio::FlatFile::Buffer.new(IO::Memory.new("#{long}\nB\n"), 4096)
    line = IO::Memory.new

    input.read_line(line).should be_true
    line.to_s.should eq("#{long}\n")
    input.line_number.should eq(2)
  end

  it "stops at max_size before buffering the rest of a line" do
    input = Bio::FlatFile::Buffer.new(IO::Memory.new("A" * 20_000), 4096)
    line = IO::Memory.new

    error = expect_raises(Bio::FlatFile::Buffer::LimitError) { input.read_line(line, 5000_i64) }
    error.limit.should eq(5000)
    line.size.should be <= 5000
  end

  it "rejects a capacity smaller than the detection head and peeks larger than itself" do
    expect_raises(ArgumentError) { Bio::FlatFile::Buffer.new(IO::Memory.new, 100) }
    expect_raises(ArgumentError) { Bio::FlatFile::Buffer.new(IO::Memory.new, 4096).peek(4097) }
  end

  it "reports end of input for an empty IO" do
    input = buffer("")

    input.eof?.should be_true
    input.peek(10).should be_empty
    input.read_line(IO::Memory.new).should be_false
  end

  it "reads the rest of the input as raw bytes after a line, counting line breaks" do
    [1, 3, 100].each do |chunk|
      input = buffer("head\nab\ncd\nef", chunk)
      input.skip_line
      rest = IO::Memory.new
      slice = Bytes.new(3)
      while (count = input.read(slice)) > 0
        rest.write(slice[0, count])
      end

      rest.to_s.should eq("ab\ncd\nef")
      {input.line_number, input.byte_offset}.should eq({4, 13})
      input.read(slice).should eq(0)
      input.read(Bytes.empty).should eq(0)
    end
  end
end
