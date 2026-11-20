require "compress/gzip"
require "../../spec_helper"

# All data here is invented or random; no upstream fixture is used.

private def text(size : Int32) : Bytes
  random = Random.new(42)
  # Compressible but not trivial.
  Bytes.new(size) { "ACGT\n"[random.rand(5)].ord.to_u8 }
end

private def noise(size : Int32) : Bytes
  Random.new(7).random_bytes(size)
end

describe Bio::BGZF do
  describe Bio::BGZF::VirtualOffset do
    it "packs and unpacks 48+16 bits" do
      offset = Bio::BGZF::VirtualOffset.new(123_456_u64, 789_u16)
      offset.to_u64.should eq((123_456_u64 << 16) | 789)
      Bio::BGZF::VirtualOffset.from_u64(offset.to_u64).should eq(offset)
      offset.to_s.should eq("123456:789")
    end

    it "orders by block, then data offset" do
      a = Bio::BGZF::VirtualOffset.new(10_u64, 60_000_u16)
      b = Bio::BGZF::VirtualOffset.new(11_u64, 0_u16)
      (a < b).should be_true
    end

    it "rejects a block offset over 48 bits" do
      expect_raises(ArgumentError) { Bio::BGZF::VirtualOffset.new(1_u64 << 48) }
      Bio::BGZF::VirtualOffset.new((1_u64 << 48) - 1, 0xffff_u16).to_u64.should eq(UInt64::MAX)
    end
  end

  it "round trips empty, small, block-sized, and multi-block data" do
    [0, 1, 0xff00 - 1, 0xff00, 0xff00 + 1, 3 * 0xff00 + 17].each do |size|
      data = text(size)
      Bio::BGZF.decompress(Bio::BGZF.compress(data)).should eq(data)
    end
  end

  it "fits incompressible blocks under 64 KiB" do
    data = noise(5 * 0xff00)
    compressed = Bio::BGZF.compress(data)
    Bio::BGZF.decompress(compressed).should eq(data)
    Bio::BGZF::Reader.open(IO::Memory.new(compressed), record_blocks: true) do |reader|
      reader.gets_to_end
      reader.blocks.each { |block| block.compressed_size.should be <= 0x10000 }
    end
  end

  it "writes the standard EOF block and a gzip stream other tools read" do
    compressed = Bio::BGZF.compress("hello\nworld\n")
    compressed[-28..].should eq(Bio::BGZF::EOF_BLOCK)
    Compress::Gzip::Reader.open(IO::Memory.new(compressed), &.gets_to_end).should eq("hello\nworld\n")
    Bio::BGZF.bgzf?(compressed).should be_true
    Bio::BGZF.bgzf?("plain".to_slice).should be_false
  end

  it "reports virtual offsets and seeks to them across blocks" do
    io = IO::Memory.new
    marks = [] of {Bio::BGZF::VirtualOffset, Int32}
    Bio::BGZF::Writer.open(io) do |writer|
      writer.virtual_offset.to_u64.should eq(0)
      200.times do |i|
        marks << {writer.virtual_offset, i}
        writer << "line " << i << " " << "x" * 700 << "\n"
      end
    end
    marks.map(&.first.block_offset).uniq!.size.should be > 2
    Bio::BGZF::Reader.open(IO::Memory.new(io.to_slice)) do |reader|
      marks.shuffle(Random.new(1)).each do |(offset, i)|
        reader.seek(offset)
        reader.virtual_offset.should eq(offset)
        reader.gets.should eq("line #{i} #{"x" * 700}")
      end
    end
  end

  it "reads a virtual offset taken at a block boundary as the next block's start" do
    io = IO::Memory.new
    Bio::BGZF::Writer.open(io) do |writer|
      writer << "aaa\n"
      writer.flush_block
      writer.virtual_offset.data_offset.should eq(0)
      writer.virtual_offset.block_offset.should eq(writer.block_offset)
      writer << "bbb\n"
    end
    Bio::BGZF::Reader.open(IO::Memory.new(io.to_slice)) do |reader|
      reader.gets.should eq("aaa")
      reader.virtual_offset.data_offset.should eq(0)
      reader.virtual_offset.block_offset.should be > 0
      reader.gets.should eq("bbb")
      reader.gets.should be_nil
    end
  end

  it "seeks in a file and detects a missing EOF block" do
    path = File.tempname("bgzf")
    begin
      Bio::BGZF::Writer.open(path) { |writer| writer << "abc\ndef\n" }
      Bio::BGZF.bgzf?(path).should be_true
      Bio::BGZF::Reader.open(path) do |reader|
        reader.gets.should eq("abc")
        reader.gets.should eq("def")
        reader.gets.should be_nil
        reader.eof_marker?.should be_true
      end
      bytes = File.read(path).to_slice
      File.write(path, bytes[0, bytes.size - 28])
      Bio::BGZF::Reader.open(path) { |reader| reader.gets_to_end.should eq("abc\ndef\n"); reader.eof_marker?.should be_false }
      expect_raises(Bio::ParseError, /EOF block/) do
        Bio::BGZF::Reader.open(path, require_eof: true) { |reader| reader.gets_to_end }
      end
    ensure
      File.delete?(path)
    end
  end

  describe "malformed input" do
    good = Bio::BGZF.compress("some data for the block\n")

    it "rejects plain gzip and text" do
      gzip = IO::Memory.new
      Compress::Gzip::Writer.open(gzip) { |writer| writer << "x" }
      expect_raises(Bio::ParseError, /Not a BGZF/) { Bio::BGZF.decompress(gzip.to_slice) }
      expect_raises(Bio::ParseError, /Not a BGZF/) { Bio::BGZF.decompress("plain text, 18+ bytes".to_slice) }
    end

    it "rejects a flipped data byte through the CRC" do
      bad = good.dup
      bad[20] ^= 0xff
      expect_raises(Bio::ParseError, /CRC32|Corrupt/) { Bio::BGZF.decompress(bad) }
    end

    it "rejects a wrong size field and truncated blocks" do
      bad = good.dup
      bad[good.size - 28 - 4] = 0x7f # ISIZE low byte of the first block
      expect_raises(Bio::ParseError) { Bio::BGZF.decompress(bad) }
      expect_raises(Bio::ParseError, /Truncated block \(/) { Bio::BGZF.decompress(good[0, 30]) }
      expect_raises(Bio::ParseError, /Truncated block header/) { Bio::BGZF.decompress(good[0, 10]) }
    end

    it "reports the block's file offset" do
      bad = good.dup
      second = Bytes.new(good.size + good.size - 28)
      good[0, good.size - 28].copy_to(second)
      bad.copy_to(second + (good.size - 28))
      second[good.size - 28 + 20] ^= 0xff
      error = expect_raises(Bio::ParseError) { Bio::BGZF.decompress(second) }
      error.format.should eq("BGZF")
      error.byte_offset.should eq(good.size - 28)
    end

    it "rejects a virtual offset past its block or file" do
      Bio::BGZF::Reader.open(IO::Memory.new(good)) do |reader|
        expect_raises(Bio::ParseError, /past the/) { reader.seek(Bio::BGZF::VirtualOffset.new(0_u64, 1000_u16)) }
        expect_raises(Bio::ParseError) { reader.seek(Bio::BGZF::VirtualOffset.new(5_u64, 0_u16)); reader.gets_to_end }
      end
    end

    it "treats an empty input as empty" do
      Bio::BGZF.decompress(Bytes.empty).should eq(Bytes.empty)
    end
  end
end
