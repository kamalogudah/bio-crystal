require "../../../spec_helper"
require "log/spec"

private def header_splitter(**options) : Bio::FlatFile::Delimited
  Bio::FlatFile::Delimited.new("demo", **options, header: ">")
end

private def terminator_splitter(**options) : Bio::FlatFile::Delimited
  Bio::FlatFile::Delimited.new("demo", **options, terminator: "//")
end

private def both_splitter(**options) : Bio::FlatFile::Delimited
  Bio::FlatFile::Delimited.new("demo", **options, header: "LOCUS", terminator: "//")
end

# Splits *text* read *chunk* bytes at a time and returns copies of the entries.
private def split(splitter : Bio::FlatFile::Splitter, text : String, *, chunk : Int32 = 64 * 1024,
                  lenient : Bool = false) : Array(String)
  input = Bio::FlatFile::Buffer.new(ChunkedIO.new(IO::Memory.new(text), chunk))
  entries = [] of String
  while entry = splitter.next_entry(input, lenient)
    entries << entry.to_s
  end
  entries
end

private def split_error(splitter : Bio::FlatFile::Splitter, text : String) : Bio::ParseError
  expect_raises(Bio::ParseError) { split(splitter, text) }
end

describe Bio::FlatFile::Delimited do
  describe "with a header" do
    it "starts an entry at each header line and keeps trailing blank lines with it" do
      split(header_splitter, "\n\n>a\nAC\n\n>b\n>c\nGT").should eq([">a\nAC\n\n", ">b\n", ">c\nGT"])
    end

    it "finds the same boundaries at every read size" do
      text = File.read(fixture_path("fasta", "example1.txt"))
      expected = split(header_splitter, text)

      expected.size.should eq(5)
      expected.join.should eq(text.lstrip)
      [1, 2, 3, 7, 4096].each { |chunk| split(header_splitter, text, chunk: chunk).should eq(expected) }
    end

    it "keeps CRLF line endings and a header without a newline" do
      split(header_splitter, ">a\r\nAC\r\n>b").should eq([">a\r\nAC\r\n", ">b"])
    end

    it "only splits at headers at the start of a line" do
      split(header_splitter, ">a x>y\nA>C\n").should eq([">a x>y\nA>C\n"])
    end

    it "returns nothing for empty and blank input" do
      split(header_splitter, "").should be_empty
      split(header_splitter, " \n\t\r\n").should be_empty
    end

    it "raises at content before the first header, or skips it when lenient" do
      error = split_error(header_splitter, "\njunk\n>a\nAC\n")

      error.message.to_s.should eq(%(Expected ">" at the start of an entry (format demo, line 2, byte 1)))
      {error.format, error.line_number, error.byte_offset}.should eq({"demo", 2, 1})

      Log.capture("bio.flat_file") do |logs|
        split(header_splitter, "\njunk\n>a\nAC\n", lenient: true).should eq([">a\nAC\n"])
        logs.check(:warn, /Expected ">" at the start of an entry .*skipped the line/)
        logs.entry.exception.should be_a(Bio::ParseError)
      end
    end

    it "logs to the log it is given" do
      Log.capture("bio.custom") do |logs|
        splitter = header_splitter(log: Log.for("bio.custom"))
        split(splitter, "junk\n>a\n", lenient: true).should eq([">a\n"])
        logs.check(:warn, /skipped the line/)
      end
    end
  end

  describe "with a terminator" do
    it "ends each entry after its terminator line and skips blank lines between entries" do
      text = "\nA 1\nB\n//\n\n\nA 2\n//  \r\nA 3\n// \n"

      split(terminator_splitter, text).should eq(["A 1\nB\n//\n", "A 2\n//  \r\n", "A 3\n// \n"])
      (1..9).each { |chunk| split(terminator_splitter, text, chunk: chunk).size.should eq(3) }
    end

    it "does not end an entry at lines that only start with the terminator" do
      split(terminator_splitter, "A\n//x\n///\n//\n").should eq(["A\n//x\n///\n//\n"])
    end

    it "accepts a final terminator without a newline" do
      split(terminator_splitter, "A\n//").should eq(["A\n//"])
    end

    it "raises when the input ends inside an entry, or keeps the entry when lenient" do
      error = split_error(terminator_splitter, "A\n//\nB\nC\n")

      error.message.to_s.should contain(%(Entry ends without its terminator "//"))
      {error.line_number, error.byte_offset}.should eq({5, 9})

      Log.capture("bio.flat_file") do |logs|
        split(terminator_splitter, "A\n//\nB\nC\n", lenient: true).should eq(["A\n//\n", "B\nC\n"])
        logs.check(:warn, /without its terminator.*kept the entry/)
      end
    end

    it "raises at a terminator without an entry, or skips it when lenient" do
      error = split_error(terminator_splitter, "A\n//\n\n//\nB\n//\n")
      error.message.to_s.should contain(%(Terminator "//" without an entry))
      error.line_number.should eq(4)

      Log.capture("bio.flat_file") do
        split(terminator_splitter, "A\n//\n\n//\nB\n//\n", lenient: true).should eq(["A\n//\n", "B\n//\n"])
      end
    end
  end

  describe "with a header and a terminator" do
    it "splits well-formed entries" do
      split(both_splitter, "LOCUS a\n//\nLOCUS b\nX\n//\n").should eq(["LOCUS a\n//\n", "LOCUS b\nX\n//\n"])
    end

    it "raises at a header inside an unterminated entry, or ends the entry there when lenient" do
      text = "LOCUS a\nX\nLOCUS b\n//\n"
      error = split_error(both_splitter, text)

      error.message.to_s.should contain(%(Entry starts before the previous one ends with "//"))
      {error.line_number, error.byte_offset}.should eq({3, 10})

      Log.capture("bio.flat_file") do |logs|
        split(both_splitter, text, lenient: true).should eq(["LOCUS a\nX\n", "LOCUS b\n//\n"])
        logs.check(:warn, /ended the previous entry there/)
      end
    end

    it "raises at content before the header" do
      split_error(both_splitter, "ID   x\n//\n").line_number.should eq(1)
    end
  end

  describe "max_entry_size" do
    it "raises in both modes once an entry exceeds it, even within one line" do
      splitter = header_splitter(max_entry_size: 10)

      split(splitter, ">a\nACGTAC\n").should eq([">a\nACGTAC\n"])
      error = split_error(splitter, ">a\nACGT\n>b\n#{"A" * 100_000}\n")
      error.message.to_s.should contain("Entry exceeds max_entry_size (10 bytes)")
      {error.line_number, error.byte_offset}.should eq({3, 8})
      expect_raises(Bio::ParseError, /max_entry_size/) { split(splitter, ">#{"x" * 100}\n", lenient: true) }
    end

    it "must be positive" do
      expect_raises(ArgumentError) { header_splitter(max_entry_size: 0) }
    end
  end

  it "needs a header or a terminator, both non-empty and on one line" do
    expect_raises(ArgumentError) { Bio::FlatFile::Delimited.new("demo") }
    expect_raises(ArgumentError) { Bio::FlatFile::Delimited.new("demo", header: "") }
    expect_raises(ArgumentError) { Bio::FlatFile::Delimited.new("demo", header: ">\n") }
    expect_raises(ArgumentError) { Bio::FlatFile::Delimited.new("demo", terminator: "") }
    expect_raises(ArgumentError) { Bio::FlatFile::Delimited.new("demo", terminator: "/ /") }
  end

  describe "positions and buffer ownership" do
    it "reports each entry's first line and byte range" do
      input = Bio::FlatFile::Buffer.new(IO::Memory.new("\n>a\nAC\n>b\nGT\n"))
      splitter = header_splitter

      first = splitter.next_entry(input).should_not be_nil
      {first.line_number, first.byte_offset, first.end_offset, first.byte_size}.should eq({2, 1, 7, 6})
      first.format.should eq("demo")
      second = splitter.next_entry(input).should_not be_nil
      {second.line_number, second.byte_offset, second.end_offset}.should eq({4, 7, 13})
    end

    it "lends read-only bytes that the next entry overwrites, while copies stay intact" do
      input = Bio::FlatFile::Buffer.new(IO::Memory.new(">aaaa\n>bbbb\n"))
      splitter = header_splitter

      first = splitter.next_entry(input).should_not be_nil
      copy = first.to_s
      first.bytes.read_only?.should be_true
      expect_raises(Exception) { first.bytes[0] = 0_u8 }

      splitter.next_entry(input)
      String.new(first.bytes).should eq(">bbbb\n")
      copy.should eq(">aaaa\n")
    end

    it "keeps one scratch buffer however many entries it cuts" do
      input = Bio::FlatFile::Buffer.new(SyntheticFastaIO.new(records: 2_000_i64, length: 600))
      splitter = header_splitter
      pointers = Set(UInt64).new
      count = 0
      while entry = splitter.next_entry(input)
        pointers << entry.bytes.to_unsafe.address
        count += 1
      end

      count.should eq(2_000)
      pointers.size.should eq(1)
    end
  end

  it "supports format-specific splitters" do
    # Fixed groups of four lines, as FASTQ records without wrapping.
    splitter = FourLineSplitter.new
    input = Bio::FlatFile::Buffer.new(IO::Memory.new("@a\nAC\n+\nII\n@b\nGT\n+\n@I\n"))

    splitter.next_entry(input).try(&.to_s).should eq("@a\nAC\n+\nII\n")
    splitter.next_entry(input).try(&.to_s).should eq("@b\nGT\n+\n@I\n")
    splitter.next_entry(input).should be_nil
  end
end

private class FourLineSplitter < Bio::FlatFile::Splitter
  @scratch = IO::Memory.new

  def initialize
    super("four-line")
  end

  def next_entry(input : Bio::FlatFile::Buffer, lenient : Bool = false) : Bio::FlatFile::RawEntry?
    return if input.eof?
    @scratch.clear
    line_number = input.line_number
    byte_offset = input.byte_offset
    4.times do
      read_line(input, @scratch, line_number, byte_offset) || raise parse_error("Truncated record", input)
    end
    Bio::FlatFile::RawEntry.new(@scratch.to_slice, line_number, byte_offset, format)
  end
end
