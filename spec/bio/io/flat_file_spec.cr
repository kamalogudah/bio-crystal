require "compress/gzip"
require "http/client"
require "http/server"
require "log/spec"
require "../../spec_helper"

private EXAMPLE1 = fixture_path("fasta", "example1.txt")

private def gzip(text : String) : Bytes
  io = IO::Memory.new
  Compress::Gzip::Writer.open(io) { |writer| writer << text }
  io.to_slice
end

# Yields the path of a temporary file holding *content*, then deletes it.
private def with_tempfile(content : String | Bytes, & : String ->) : Nil
  file = File.tempfile("bio-flat-file") { |io| io.write(content.to_slice) }
  begin
    yield file.path
  ensure
    file.delete
  end
end

private def ids(reader : Bio::FlatFile::Reader) : Array(String?)
  reader.map(&.entry_id).to_a
end

private EXAMPLE1_IDS = ["At1g02580", "At1g65300:", "At1g65300:", "At1g65300:", "At1g02580"]

# An IO that records whether it was closed and cannot peek.
private class TrackedIO < IO
  getter? closed = false

  def initialize(text : String | Bytes)
    @source = IO::Memory.new(text.to_slice)
  end

  def read(slice : Bytes) : Int32
    @source.read(slice[0, Math.min(slice.size, 3)])
  end

  def write(slice : Bytes) : NoReturn
    raise IO::Error.new("read-only")
  end

  def close : Nil
    @closed = true
  end
end

# A PIR-like mock format whose records start like FASTA headers (">X1;", not a
# real NBRF type, which FASTA detection rejects), so input matches both.
private def ambiguous_autodetect : Bio::FlatFile::AutoDetect
  detector = Bio::FormatDetector.default.register("PIR") { |head| head.size > 3 && head[3] == ';'.ord }
  Bio::FlatFile::AutoDetect.new(detector).register("FASTA", Bio::FastaFormat)
end

describe Bio::FlatFile do
  describe ".open with an entry class" do
    it "reads a file by path and closes it after the block" do
      ids = Bio::FlatFile.open(Bio::FastaFormat, EXAMPLE1) do |reader|
        reader.format.should eq("FASTA")
        reader.path.should eq(EXAMPLE1)
        ids(reader)
      end

      ids.should eq(EXAMPLE1_IDS)
    end

    it "returns an open reader without a block" do
      reader = Bio::FlatFile.open(Bio::FastaFormat, Path[EXAMPLE1])
      reader.first.entry_id.should eq("At1g02580")
      reader.close
      reader.closed?.should be_true
      expect_raises(IO::Error, /Closed/) { reader.next }
      reader.close
    end

    it "reads from an IO without closing it unless asked" do
      io = TrackedIO.new(">a\nAC\n")
      Bio::FlatFile.open(Bio::FastaFormat, io) { |reader| ids(reader).should eq(["a"]) }
      io.closed?.should be_false

      io = TrackedIO.new(">a\nAC\n")
      Bio::FlatFile.open(Bio::FastaFormat, io, sync_close: true) { |reader| ids(reader) }
      io.closed?.should be_true
    end

    it "reads input that detection finds ambiguous, without detecting" do
      text = ">X1;CRAB\nMDIAIHHPWIRRP\n"

      expect_raises(Bio::FormatDetectionError, /Ambiguous/) do
        Bio::FlatFile.auto(IO::Memory.new(text), autodetect: ambiguous_autodetect)
      end
      Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(text)) { |reader| ids(reader).should eq(["X1;CRAB"]) }
    end

    it "is available as Bio::DB.open on the entry class" do
      Bio::FastaFormat.open(EXAMPLE1) { |reader| ids(reader).should eq(EXAMPLE1_IDS) }
    end

    it "raises when the file does not exist" do
      expect_raises(File::NotFoundError) { Bio::FlatFile.open(Bio::FastaFormat, "/nonexistent/x.fa") }
    end
  end

  describe ".auto" do
    it "detects the format of a file and yields Bio::DB entries" do
      Bio::FlatFile.auto(EXAMPLE1) do |reader|
        reader.format.should eq("FASTA")
        entries = reader.to_a
        entries.map(&.entry_id).should eq(EXAMPLE1_IDS)
        entries.first.should be_a(Bio::FastaFormat)
        entries.first.as(Bio::FastaFormat).size.should be > 0
      end
    end

    it "reads every entry of an IO that cannot peek, replaying the detected bytes" do
      text = File.read(EXAMPLE1)
      expected = Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(text), &.map(&.to_biosequence).to_a)

      Bio::FlatFile.auto(ChunkedIO.new(IO::Memory.new(text), 1)) do |reader|
        reader.map(&.to_biosequence).to_a.should eq(expected)
      end
    end

    it "reads input longer than the detection head across entries" do
      text = (1..200).join { |index| ">s#{index}\n#{"ACGT" * 25}\n" }

      Bio::FlatFile.auto(ChunkedIO.new(IO::Memory.new(text), 7)) do |reader|
        ids(reader).should eq((1..200).map { |index| "s#{index}" })
      end
    end

    it "is used by .foreach" do
      seen = [] of String?
      Bio::FlatFile.foreach(EXAMPLE1) { |entry| seen << entry.entry_id }
      seen.should eq(EXAMPLE1_IDS)

      seen.clear
      Bio::FlatFile.foreach(Bio::FastaFormat, EXAMPLE1) { |entry| seen << entry.entry_id }
      seen.should eq(EXAMPLE1_IDS)
    end

    it "names the format with .detect" do
      Bio::FlatFile.detect(EXAMPLE1).should eq("FASTA")
      Bio::FlatFile.detect(IO::Memory.new(gzip(">a\nAC\n"))).should eq("FASTA")
    end
  end

  describe "detection errors" do
    it "raises a typed error for unknown input and closes the file" do
      with_tempfile("ID   X; SV 1\n//\n") do |path|
        error = expect_raises(Bio::FormatDetectionError) { Bio::FlatFile.auto(path) }
        error.candidates.should be_empty
        error.ambiguous?.should be_false
        error.message.to_s.should contain("Unknown input format")
      end
    end

    it "raises for empty input" do
      expect_raises(Bio::FormatDetectionError, /empty input/) { Bio::FlatFile.auto(IO::Memory.new("")) }
      expect_raises(Bio::FormatDetectionError, /empty input/) { Bio::FlatFile.auto(IO::Memory.new(gzip(" \n"))) }
    end

    it "lists every candidate for ambiguous input" do
      error = expect_raises(Bio::FormatDetectionError) do
        Bio::FlatFile.auto(IO::Memory.new(">X1;CRAB\nMDI\n"), autodetect: ambiguous_autodetect)
      end

      error.ambiguous?.should be_true
      error.candidates.should eq(["FASTA", "PIR"])
    end

    it "raises when the detected format has no entry class" do
      detector = Bio::FormatDetector.new.register("PIR") { |head| head.size > 3 && head[3] == ';'.ord }
      autodetect = Bio::FlatFile::AutoDetect.new(detector)

      error = expect_raises(Bio::FormatDetectionError, /Detected PIR input, but no FlatFile entry class/) do
        Bio::FlatFile.auto(IO::Memory.new(">X1;CRAB\nMDI\n"), autodetect: autodetect)
      end
      error.candidates.should eq(["PIR"])
    end

    it "closes what it opened when detection fails" do
      io = TrackedIO.new("not a format\n")
      expect_raises(Bio::FormatDetectionError) { Bio::FlatFile.auto(io, sync_close: true) }
      io.closed?.should be_true

      io = TrackedIO.new("not a format\n")
      expect_raises(Bio::FormatDetectionError) { Bio::FlatFile.auto(io) }
      io.closed?.should be_false
    end
  end

  describe Bio::FlatFile::AutoDetect do
    it "knows every registered entry class" do
      Bio::FlatFile::AutoDetect.default.names.should contain("FASTA")
    end

    it "registers on one instance without changing the default" do
      autodetect = Bio::FlatFile::AutoDetect.default.register("PIR", Bio::FastaFormat)

      autodetect.names.should contain("PIR")
      Bio::FlatFile::AutoDetect.default.names.should_not contain("PIR")
    end
  end

  describe "gzip input" do
    it "decompresses files by their magic bytes, whatever their name" do
      with_tempfile(gzip(File.read(EXAMPLE1))) do |path|
        path.ends_with?(".gz").should be_false
        Bio::FlatFile.open(Bio::FastaFormat, path) { |reader| ids(reader).should eq(EXAMPLE1_IDS) }
        Bio::FlatFile.auto(path) { |reader| ids(reader).should eq(EXAMPLE1_IDS) }
      end
    end

    it "decompresses an IO that cannot peek, one byte per read" do
      Bio::FlatFile.auto(ChunkedIO.new(IO::Memory.new(gzip(">a\nAC\n>b\nGT\n")), 1)) do |reader|
        ids(reader).should eq(["a", "b"])
      end
    end

    it "reads concatenated gzip members as one stream" do
      bytes = IO::Memory.new
      bytes.write(gzip(">a\nAC\n"))
      bytes.write(gzip(">b\nGT\n"))

      Bio::FlatFile.auto(IO::Memory.new(bytes.to_slice)) { |reader| ids(reader).should eq(["a", "b"]) }
    end

    it "reports positions in the decompressed text" do
      error = expect_raises(Bio::ParseError) do
        Bio::FlatFile.auto(IO::Memory.new(gzip(">a\nAC\n>b\nA1\n")), &.to_a)
      end
      {error.line_number, error.byte_offset, error.entry_id}.should eq({4, 10, "b"})
    end

    it "can be forced on or off" do
      Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(gzip(">a\nAC\n")), gzip: true) do |reader|
        ids(reader).should eq(["a"])
      end
      expect_raises(Compress::Gzip::Error) do
        Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(">a\nACGTACGTACGT\n"), gzip: true)
      end
      expect_raises(IO::EOFError) { Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(">a\n"), gzip: true) }
      expect_raises(Bio::ParseError) do
        Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(gzip(">a\nAC\n")), gzip: false, &.to_a)
      end
    end

    it "does not treat a one-byte input as gzip" do
      Bio::FlatFile.uncompressed(IO::Memory.new(Bytes[0x1f])).gets_to_end.to_slice.should eq(Bytes[0x1f])
      Bio::FlatFile.uncompressed(ChunkedIO.new(IO::Memory.new(Bytes[0x1f]))).gets_to_end.to_slice.should eq(Bytes[0x1f])
    end

    it "raises when compressed input is truncated" do
      bytes = gzip(">a\n" + "ACGT" * 1000 + "\n")
      expect_raises(Exception) do
        Bio::FlatFile.auto(IO::Memory.new(bytes[0, bytes.size // 2]), &.to_a)
      end
    end

    it "closes the decompressor but not the IO unless asked" do
      io = TrackedIO.new(gzip(">a\nAC\n"))
      reader = Bio::FlatFile.auto(io)
      reader.close
      io.closed?.should be_false

      io = TrackedIO.new(gzip(">a\nAC\n"))
      Bio::FlatFile.auto(io, sync_close: true, &.to_a)
      io.closed?.should be_true
    end
  end

  describe "streams" do
    it "reads a pipe written concurrently, like STDIN" do
      reader_end, writer_end = IO.pipe
      spawn do
        3.times { |index| writer_end << ">p" << index << "\nACGT\n" }
        writer_end.close
      end

      Bio::FlatFile.auto(reader_end, sync_close: true) { |reader| ids(reader).should eq(["p0", "p1", "p2"]) }
      reader_end.closed?.should be_true
    end

    it "reads an HTTP response body, gzip included" do
      server = HTTP::Server.new do |context|
        context.response.content_type = "application/gzip"
        context.response.write(gzip(File.read(EXAMPLE1)))
      end
      address = server.bind_tcp("127.0.0.1", 0)
      spawn { server.listen }

      begin
        HTTP::Client.get("http://127.0.0.1:#{address.port}/example1.fa.gz") do |response|
          Bio::FlatFile.auto(response.body_io) { |reader| ids(reader).should eq(EXAMPLE1_IDS) }
        end
      ensure
        server.close
      end
    end
  end

  describe Bio::FlatFile::Reader do
    it "reports the position and text of the entry read last" do
      Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new("\n>a\nAC\n>b\nGT\n")) do |reader|
        reader.entry_raw.should be_nil
        reader.entry_start_pos.should be_nil

        reader.next
        {reader.entry_line_number, reader.entry_start_pos, reader.entry_ended_pos}.should eq({2, 1, 7})
        reader.entry_raw.should eq(">a\nAC\n")
        reader.pos.should eq(7)
        reader.eof?.should be_false

        reader.next
        {reader.entry_start_pos, reader.entry_ended_pos}.should eq({7, 13})
        reader.eof?.should be_true
        reader.next.should be_a(Iterator::Stop)
        reader.entry_raw.should be_nil
      end
    end

    it "returns raw entries without parsing them" do
      Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(">a\nA1\n>b\nGT\n")) do |reader|
        reader.next_raw.try(&.to_s).should eq(">a\nA1\n")
        reader.next.as(Bio::FastaFormat).entry_id.should eq("b")
        reader.next_raw.should be_nil
      end
    end

    it "yields entries that stay valid after reading moves on" do
      entries = Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(">a\nAAAA\n>b\nCCCC\n>c\nGGGG\n"), &.to_a)

      entries.map(&.seq).should eq(["AAAA", "CCCC", "GGGG"])
      entries.map(&.definition).should eq(["a", "b", "c"])
    end

    it "passes lenient mode to the splitter and the parser" do
      Log.capture("bio.fasta") do |logs|
        Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new("junk\n>a\nA1C\n"), lenient: true) do |reader|
          reader.lenient?.should be_true
          reader.map(&.seq).to_a.should eq(["AC"])
        end
        logs.check(:warn, /Expected ">" at the start of an entry/)
        logs.next(:warn, /Invalid sequence character '1' \(format FASTA, line 3, byte 9, entry a\)/)
      end
    end

    it "reads any entry type with a custom splitter and parser" do
      splitter = Bio::FlatFile::Delimited.new("lines", terminator: "//")
      reader = Bio::FlatFile::Reader(String).new(IO::Memory.new(gzip("a\n//\nb\n//\n")), splitter) do |raw, _lenient|
        raw.to_s.lines.first
      end

      reader.to_a.should eq(["a", "b"])
    end

    it "reads //-terminated entries of a custom class (BioRuby SimpleFormat2)" do
      text = "test01\nThis is a test.\n//\ntest02\nThis is an example.\n//\n"
      splitter = Bio::FlatFile::Delimited.new("simple", terminator: "//")
      reader = Bio::FlatFile::Reader(String).new(IO::Memory.new(text), splitter) { |raw, _lenient| raw.to_s }

      reader.to_a.should eq(["test01\nThis is a test.\n//\n", "test02\nThis is an example.\n//\n"])
    end

    it "keeps memory bounded while streaming a large gzip input from a pipe" do
      records = 17_000_i64
      source = SyntheticFastaIO.new(records: records, length: 4_000)
      reader_end, writer_end = IO.pipe
      spawn do
        Compress::Gzip::Writer.open(writer_end, level: Compress::Deflate::BEST_SPEED) do |gzip|
          IO.copy(source, gzip)
        end
        writer_end.close
      end

      baseline = used_heap
      peak_growth = 0_i64
      count = 0_i64
      residues = 0_i64
      Bio::FlatFile.auto(reader_end, sync_close: true) do |reader|
        reader.each do |entry|
          count += 1
          residues += entry.to_biosequence.size
          if count % 1_000 == 0
            peak_growth = Math.max(peak_growth, used_heap - baseline)
          end
        end
      end

      count.should eq(records)
      residues.should eq(records * 4_000)
      source.bytes_produced.should be > 64 * 1024 * 1024
      # Retaining entries would grow the heap by over 64 MiB.
      peak_growth.should be < 8 * 1024 * 1024
    end
  end
end
