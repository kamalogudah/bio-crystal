require "compress/deflate"
require "digest/crc32"
require "../errors"

module Bio
  # BGZF (blocked GNU zip format), the gzip variant used by BAM, tabix, and
  # bgzip. A BGZF file is a series of independent gzip members of at most
  # 64 KiB, each carrying its own compressed size in a `BC` extra field, so
  # any block can be decompressed alone.
  #
  # ```
  # io = IO::Memory.new
  # Bio::BGZF::Writer.open(io) do |writer|
  #   writer << ">a\nACGT\n"
  #   @mark = writer.virtual_offset # where the next byte goes
  #   writer << ">b\nTTTT\n"
  # end
  #
  # Bio::BGZF::Reader.open(IO::Memory.new(io.to_slice)) do |reader|
  #   reader.seek(mark)
  #   reader.gets # => ">b"
  # end
  # ```
  #
  # A `VirtualOffset` packs the file offset of a block (48 bits) and a byte
  # offset inside its decompressed data (16 bits) into one `UInt64`, the
  # form BAM and tabix indexes store. Output is a valid gzip file: `gunzip`,
  # `zcat`, and `Compress::Gzip::Reader` read it as a single stream.
  #
  # Core only: needs just `compress/deflate` and `digest/crc32` from the
  # standard library.
  module BGZF
    FORMAT_NAME = "BGZF"

    # The most decompressed bytes one block holds (`0xff00`, as bgzip does),
    # which keeps even incompressible blocks under the 64 KiB limit.
    MAX_BLOCK_DATA = 0xff00

    # The empty block that ends a complete BGZF file.
    EOF_BLOCK = Bytes[
      0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
      0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    ]

    private HEADER_SIZE  = 18
    private TRAILER_SIZE =  8

    # A position in a BGZF file: the offset of a block and a byte offset
    # within that block's decompressed data.
    struct VirtualOffset
      include Comparable(VirtualOffset)

      getter block_offset : UInt64
      getter data_offset : UInt16

      # Raises `ArgumentError` if *block_offset* does not fit in 48 bits.
      def initialize(@block_offset : UInt64, @data_offset : UInt16 = 0_u16)
        raise ArgumentError.new("Block offset #{@block_offset} does not fit in 48 bits") if @block_offset >> 48 != 0
      end

      # Unpacks a 64-bit virtual offset.
      def self.from_u64(packed : UInt64) : VirtualOffset
        new(packed >> 16, (packed & 0xffff).to_u16)
      end

      # The packed 64-bit form, `block_offset << 16 | data_offset`.
      def to_u64 : UInt64
        (@block_offset << 16) | @data_offset
      end

      def <=>(other : VirtualOffset) : Int32
        to_u64 <=> other.to_u64
      end

      def to_s(io : IO) : Nil
        io << @block_offset << ':' << @data_offset
      end
    end

    # One block of a file: where it starts, its compressed size, and where
    # its data starts in the decompressed stream.
    record Block, offset : UInt64, compressed_size : Int32, data_start : Int64, data_size : Int32

    # Returns `true` if *head* starts a BGZF block: gzip magic, the extra
    # field flag, and a `BC` subfield.
    def self.bgzf?(head : Bytes) : Bool
      head.size >= HEADER_SIZE && head[0] == 0x1f && head[1] == 0x8b && head[2] == 8 && head[3] & 4 != 0 &&
        head[10] == 6 && head[11] == 0 && head[12] == 'B'.ord && head[13] == 'C'.ord && head[14] == 2 && head[15] == 0
    end

    # Returns `true` if the file at *path* starts with a BGZF block.
    def self.bgzf?(path : Path | String) : Bool
      File.open(path, "rb") do |file|
        head = Bytes.new(HEADER_SIZE)
        count = file.read(head)
        bgzf?(head[0, count])
      end
    end

    # Compresses *data* into BGZF bytes, ending with the EOF block.
    def self.compress(data : Bytes | String, level : Int32 = Compress::Deflate::DEFAULT_COMPRESSION) : Bytes
      io = IO::Memory.new
      Writer.open(io, level: level) { |writer| writer.write(data.to_slice) }
      io.to_slice
    end

    # Decompresses all of *bytes*.
    def self.decompress(bytes : Bytes) : Bytes
      io = IO::Memory.new
      Reader.open(IO::Memory.new(bytes)) { |reader| IO.copy(reader, io) }
      io.to_slice
    end

    # Writes BGZF. Data is buffered into blocks of `MAX_BLOCK_DATA` bytes;
    # `#close` flushes the last block and appends the EOF block.
    class Writer < IO
      # The file offset of the block being filled.
      getter block_offset : UInt64 = 0_u64
      @buffer = IO::Memory.new
      @closed = false

      def self.open(io : IO, *, level : Int32 = Compress::Deflate::DEFAULT_COMPRESSION, sync_close : Bool = false, & : self ->)
        writer = new(io, level: level, sync_close: sync_close)
        begin
          yield writer
        ensure
          writer.close
        end
      end

      def self.open(path : Path | String, *, level : Int32 = Compress::Deflate::DEFAULT_COMPRESSION, & : self ->)
        File.open(path, "wb") { |file| open(file, level: level) { |writer| yield writer } }
      end

      def initialize(@io : IO, *, @level : Int32 = Compress::Deflate::DEFAULT_COMPRESSION, @sync_close : Bool = false)
      end

      # Where the next byte written will be. Block-aligned positions are
      # normalized to a data offset of 0 in the next block.
      def virtual_offset : VirtualOffset
        VirtualOffset.new(@block_offset, @buffer.size.to_u16)
      end

      def write(slice : Bytes) : Nil
        raise IO::Error.new("Closed stream") if @closed
        until slice.empty?
          room = MAX_BLOCK_DATA - @buffer.size
          take = Math.min(room, slice.size)
          @buffer.write(slice[0, take])
          slice += take
          flush_block if @buffer.size == MAX_BLOCK_DATA
        end
      end

      def read(slice : Bytes) : NoReturn
        raise IO::Error.new("Can't read from BGZF::Writer")
      end

      # Compresses the buffered data into a block now, which makes the
      # next byte start a new block (useful so an index can point at it).
      def flush_block : Nil
        return if @buffer.size == 0
        data = @buffer.to_slice
        compressed = IO::Memory.new
        Compress::Deflate::Writer.open(compressed, level: @level) { |deflate| deflate.write(data) }
        deflated = compressed.to_slice
        total = HEADER_SIZE + deflated.size + TRAILER_SIZE
        raise Error.new("BGZF block of #{total} bytes exceeds 64 KiB") if total > 0x10000
        header = Bytes[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 6, 0, 'B'.ord, 'C'.ord, 2, 0, 0, 0]
        IO::ByteFormat::LittleEndian.encode((total - 1).to_u16, header[16, 2])
        @io.write(header)
        @io.write(deflated)
        trailer = Bytes.new(TRAILER_SIZE)
        IO::ByteFormat::LittleEndian.encode(Digest::CRC32.checksum(data), trailer[0, 4])
        IO::ByteFormat::LittleEndian.encode(data.size.to_u32, trailer[4, 4])
        @io.write(trailer)
        @block_offset += total
        @buffer.clear
      end

      def flush : Nil
        @io.flush
      end

      # Writes the last block and the EOF block, and closes the underlying
      # `IO` if *sync_close*.
      def close : Nil
        return if @closed
        flush_block
        @io.write(EOF_BLOCK)
        @block_offset += EOF_BLOCK.size
        @closed = true
        @io.flush
        @io.close if @sync_close
      end

      def closed? : Bool
        @closed
      end
    end

    # Reads BGZF, block by block, and seeks by virtual offset.
    #
    # Strict by default: a block that is not BGZF, a size or CRC32 mismatch,
    # or a truncated block raises `Bio::ParseError` (format `"BGZF"`) with
    # the file offset of the block. A file without the final EOF block was
    # probably cut off; `#eof_marker?` tells after reading to the end, and
    # *require_eof* raises instead.
    class Reader < IO
      # The file offset of the block holding the next byte.
      getter block_offset : UInt64 = 0_u64
      # Whether the last block read was the empty EOF block.
      getter? eof_marker : Bool = false
      # The blocks read so far, if *record_blocks*.
      getter blocks : Array(Block) = [] of Block
      @data = Bytes.empty
      @pos = 0
      @next_offset : UInt64 = 0_u64
      @data_start = 0_i64
      @loaded = false
      @at_end = false
      @closed = false

      def self.open(io : IO, *, require_eof : Bool = false, record_blocks : Bool = false,
                    sync_close : Bool = false, & : self ->)
        reader = new(io, require_eof: require_eof, record_blocks: record_blocks, sync_close: sync_close)
        begin
          yield reader
        ensure
          reader.close
        end
      end

      def self.open(path : Path | String, *, require_eof : Bool = false, record_blocks : Bool = false, & : self ->)
        File.open(path, "rb") do |file|
          open(file, require_eof: require_eof, record_blocks: record_blocks) { |reader| yield reader }
        end
      end

      def initialize(@io : IO, *, @require_eof : Bool = false, @record_blocks : Bool = false,
                     @sync_close : Bool = false)
        @next_offset = @io.is_a?(IO::FileDescriptor) || @io.is_a?(IO::Memory) ? @io.pos.to_u64 : 0_u64
        @block_offset = @next_offset
      end

      # The position of the next byte. At the end of a block this is the
      # start of the following block, as htslib reports it.
      def virtual_offset : VirtualOffset
        if @loaded && @pos < @data.size
          VirtualOffset.new(@block_offset, @pos.to_u16)
        else
          VirtualOffset.new(@loaded ? @next_offset : @block_offset, 0_u16)
        end
      end

      # The count of decompressed bytes before the next byte (counting from
      # where reading started).
      def data_position : Int64
        @loaded ? @data_start + @pos : @data_start
      end

      # Moves to *offset*. The `IO` must be seekable (a file or
      # `IO::Memory`). Raises `Bio::ParseError` if no block starts at
      # `offset.block_offset` or it is shorter than `offset.data_offset`.
      def seek(offset : VirtualOffset) : Nil
        check_open
        @io.seek(offset.block_offset.to_i64)
        @next_offset = offset.block_offset
        @block_offset = offset.block_offset
        @loaded = false
        @at_end = false
        @data = Bytes.empty
        @pos = 0
        if offset.data_offset > 0
          load_block || raise ParseError.new("No block at the end of the file for virtual offset #{offset}",
            format: FORMAT_NAME, byte_offset: offset.block_offset.to_i64)
          if offset.data_offset > @data.size
            raise ParseError.new("Virtual offset #{offset} is past the #{@data.size} bytes of its block",
              format: FORMAT_NAME, byte_offset: offset.block_offset.to_i64)
          end
          @pos = offset.data_offset.to_i32
        end
      end

      def read(slice : Bytes) : Int32
        check_open
        return 0 if slice.empty?
        loop do
          if @loaded && @pos < @data.size
            count = Math.min(slice.size, @data.size - @pos)
            @data[@pos, count].copy_to(slice.to_unsafe, count)
            @pos += count
            return count
          end
          return 0 unless load_block
        end
      end

      def peek : Bytes?
        check_open
        until @loaded && @pos < @data.size
          return Bytes.empty unless load_block
        end
        @data[@pos..]
      end

      def write(slice : Bytes) : NoReturn
        raise IO::Error.new("Can't write to BGZF::Reader")
      end

      def close : Nil
        return if @closed
        @closed = true
        @io.close if @sync_close
      end

      def closed? : Bool
        @closed
      end

      private def check_open : Nil
        raise IO::Error.new("Closed stream") if @closed
      end

      # Loads the block at `@next_offset`. Returns `false` at the end of the
      # input.
      private def load_block : Bool
        return false if @at_end
        @data_start += @data.size if @loaded
        header = Bytes.new(HEADER_SIZE)
        got = read_up_to(header)
        fail("Truncated block header", @next_offset) if got > 0 && got < HEADER_SIZE
        if got == 0
          @at_end = true
          @loaded = false
          @data = Bytes.empty
          @pos = 0
          @block_offset = @next_offset
          if @require_eof && !@eof_marker
            fail("Missing the BGZF EOF block; the file may be truncated", @next_offset)
          end
          return false
        end
        start = @next_offset
        fail("Not a BGZF block (missing gzip magic or BC extra field)", start) unless BGZF.bgzf?(header)
        total = IO::ByteFormat::LittleEndian.decode(UInt16, header[16, 2]).to_i32 + 1
        fail("Block size #{total} is too small", start) if total < HEADER_SIZE + TRAILER_SIZE
        body = Bytes.new(total - HEADER_SIZE)
        fail("Truncated block", start) unless @io.read_fully?(body)
        deflated = body[0, body.size - TRAILER_SIZE]
        expected_crc = IO::ByteFormat::LittleEndian.decode(UInt32, body[body.size - 8, 4])
        expected_size = IO::ByteFormat::LittleEndian.decode(UInt32, body[body.size - 4, 4])
        fail("Block claims #{expected_size} bytes, over the BGZF limit", start) if expected_size > 0x10000
        data = Bytes.new(expected_size.to_i32)
        begin
          Compress::Deflate::Reader.open(IO::Memory.new(deflated)) do |inflate|
            inflate.read_fully(data)
            fail("Block has more data than its size field says", start) unless inflate.read(Bytes.new(1)) == 0
          end
        rescue error : IO::EOFError | Compress::Deflate::Error
          fail("Corrupt or short block data: #{error.message}", start)
        end
        fail("CRC32 mismatch", start) unless Digest::CRC32.checksum(data) == expected_crc
        @block_offset = start
        @next_offset = start + total
        @data = data
        @pos = 0
        @loaded = true
        @eof_marker = data.empty?
        @blocks << Block.new(start, total, @data_start, data.size) if @record_blocks
        true
      end

      private def read_up_to(buffer : Bytes) : Int32
        total = 0
        while total < buffer.size
          count = @io.read(buffer + total)
          break if count == 0
          total += count
        end
        total
      end

      private def fail(message : String, offset : UInt64) : NoReturn
        raise ParseError.new(message, format: FORMAT_NAME, byte_offset: offset.to_i64)
      end
    end
  end
end
