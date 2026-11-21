require "./mmcif"

module Bio::Structure
  # Reads BinaryCIF (`.bcif`): MessagePack-encoded CIF with typed, compressed
  # columns. No external MessagePack library is used.
  #
  # ```
  # s = Bio::Structure::BinaryCIFFile.read(File.read("1crn.bcif").to_slice)
  # blocks = Bio::Structure::BinaryCIFFile.parse(bytes) # => Array(CIF::DataBlock)
  # ```
  #
  # Supported column encodings: `ByteArray`, `FixedPoint`,
  # `IntervalQuantization`, `RunLength`, `Delta`, `IntegerPacking`, and
  # `StringArray`, in any order the file stacks them, plus masks. Decoded
  # values are written into `CIF::Category` as text (numbers use Crystal's
  # shortest round-trip form, so a coordinate re-parses to the same
  # `Float64`). Any other encoding kind, a truncated stream, or a value out
  # of its documented range raises `Bio::ParseError`.
  module BinaryCIFFile
    # ameba:disable Style/VerboseNilType
    alias Value = Nil | Bool | Int64 | UInt64 | Float64 | String | Bytes | Array(Value) | Hash(String, Value)

    def self.read(bytes : Bytes, *, block : String? = nil, chain : MMCIFFile::Chains = MMCIFFile::Chains::Auth) : Structure
      blocks = parse(bytes)
      b = block ? (blocks.find { |x| x.name == block } || raise KeyError.new("No data block #{block}")) : blocks.first? || raise Bio::ParseError.new("No data block", format: "BinaryCIF")
      MMCIFFile.from_block(b, chain)
    end

    def self.read_file(path : Path | String, **options) : Structure
      read(File.read(path).to_slice, **options)
    end

    def self.parse(bytes : Bytes) : Array(CIF::DataBlock)
      root = MsgPack.new(bytes).read
      h = root.as?(Hash(String, Value)) || fail("The top-level value is not a map")
      blocks = h["dataBlocks"]?.as?(Array(Value)) || fail("Missing dataBlocks")
      blocks.map { |bv| block(bv.as?(Hash(String, Value)) || fail("A data block is not a map")) }
    end

    def self.fail(msg : String) : NoReturn
      raise Bio::ParseError.new(msg, format: "BinaryCIF")
    end

    private def self.block(h : Hash(String, Value)) : CIF::DataBlock
      name = h["header"]?.as?(String) || ""
      b = CIF::DataBlock.new(name)
      (h["categories"]?.as?(Array(Value)) || fail("A data block has no categories")).each do |cv|
        c = cv.as?(Hash(String, Value)) || fail("A category is not a map")
        cname = (c["name"]?.as?(String) || fail("A category has no name")).lchop('_').downcase
        rows = to_i(c["rowCount"]?) || fail("Category #{cname} has no rowCount")
        cols = [] of String
        arrays = [] of Array(String)
        (c["columns"]?.as?(Array(Value)) || fail("Category #{cname} has no columns")).each do |colv|
          col = colv.as?(Hash(String, Value)) || fail("A column is not a map")
          cols << (col["name"]?.as?(String) || fail("A column has no name")).downcase
          values = decode_data(col["data"]?, cname)
          mask = col["mask"]?
          if mask.is_a?(Hash(String, Value))
            m = decode_ints(mask, cname)
            m.each_with_index { |kind, i| values[i] = (kind == 1 ? "." : "?") if kind != 0 && i < values.size }
          end
          fail("Column #{cols.last} of #{cname} has #{values.size} values for #{rows} rows") if values.size != rows
          arrays << values
        end
        data = Array(String).new(rows * cols.size)
        rows.times { |r| arrays.each { |a| data << a[r] } }
        b.add(CIF::Category.new(cname, cols, data))
      end
      b
    end

    private def self.to_i(v : Value) : Int32?
      case v
      when Int64  then v.to_i32
      when UInt64 then v.to_i32
      end
    end

    private def self.to_f(v : Value) : Float64?
      case v
      when Float64 then v
      when Int64   then v.to_f64
      when UInt64  then v.to_f64
      end
    end

    # Intermediate decoded data: integers, floats, or strings.
    private alias Data = Array(Int64) | Array(Float64) | Array(String)

    private def self.decode_ints(h : Hash(String, Value), where : String) : Array(Int64)
      d = decode(h, where)
      d.as?(Array(Int64)) || fail("#{where}: a mask does not decode to integers")
    end

    private def self.decode_data(v : Value, where : String) : Array(String)
      h = v.as?(Hash(String, Value)) || fail("#{where}: column data is not a map")
      d = decode(h, where)
      case d
      in Array(String)  then d
      in Array(Int64)   then d.map(&.to_s)
      in Array(Float64) then d.map(&.to_s)
      end
    end

    private def self.decode(h : Hash(String, Value), where : String) : Data
      encs = h["encoding"]?.as?(Array(Value)) || fail("#{where}: no encoding list")
      bytes = h["data"]?.as?(Bytes) || fail("#{where}: no data bytes")
      current : Data = [] of Int64 # set by ByteArray (the last encoding in the list)
      first = true
      encs.reverse_each do |ev|
        e = ev.as?(Hash(String, Value)) || fail("#{where}: an encoding is not a map")
        kind = e["kind"]?.as?(String) || fail("#{where}: an encoding has no kind")
        case kind
        when "ByteArray"
          current = byte_array(bytes, to_i(e["type"]?) || fail("#{where}: ByteArray without type"), where)
        when "FixedPoint"
          factor = to_f(e["factor"]?) || fail("#{where}: FixedPoint without factor")
          ints = current.as?(Array(Int64)) || fail("#{where}: FixedPoint over non-integers")
          current = ints.map { |i| i / factor }
        when "IntervalQuantization"
          lo = to_f(e["min"]?) || fail("#{where}: IntervalQuantization without min")
          hi = to_f(e["max"]?) || fail("#{where}: IntervalQuantization without max")
          steps = to_i(e["numSteps"]?) || fail("#{where}: IntervalQuantization without numSteps")
          ints = current.as?(Array(Int64)) || fail("#{where}: IntervalQuantization over non-integers")
          delta = steps > 1 ? (hi - lo) / (steps - 1) : 0.0
          current = ints.map { |i| lo + i * delta }
        when "RunLength"
          ints = current.as?(Array(Int64)) || fail("#{where}: RunLength over non-integers")
          size = to_i(e["srcSize"]?) || fail("#{where}: RunLength without srcSize")
          fail("#{where}: RunLength data has an odd length") if ints.size.odd?
          out_values = Array(Int64).new(size)
          (0...ints.size).step(2) do |i|
            ints[i + 1].times { out_values << ints[i] }
          end
          fail("#{where}: RunLength expands to #{out_values.size}, not #{size}") if out_values.size != size
          current = out_values
        when "Delta"
          ints = current.as?(Array(Int64)) || fail("#{where}: Delta over non-integers")
          acc = (e["origin"]? ? (to_f(e["origin"]?) || 0.0).to_i64 : 0_i64)
          current = ints.map { |i| acc += i; acc }
        when "IntegerPacking"
          ints = current.as?(Array(Int64)) || fail("#{where}: IntegerPacking over non-integers")
          unsigned = e["isUnsigned"]? == true
          byte_count = to_i(e["byteCount"]?) || fail("#{where}: IntegerPacking without byteCount")
          current = unpack(ints, byte_count, unsigned, where)
        when "StringArray"
          current = string_array(e, bytes, where)
        else
          fail("#{where}: unsupported encoding #{kind}")
        end
        first = false
      end
      fail("#{where}: no encodings") if first
      current
    end

    private def self.byte_array(bytes : Bytes, type : Int32, where : String) : Array(Int64) | Array(Float64)
      width = case type
              when 1, 4     then 1
              when 2, 5     then 2
              when 3, 6, 32 then 4
              when 33       then 8
              else               fail("#{where}: unknown ByteArray type #{type}")
              end
      fail("#{where}: #{bytes.size} bytes are not a multiple of #{width}") if bytes.size % width != 0
      n = bytes.size // width
      io = IO::Memory.new(bytes)
      f = IO::ByteFormat::LittleEndian
      case type
      when  1 then Array(Int64).new(n) { io.read_bytes(Int8, f).to_i64 }
      when  2 then Array(Int64).new(n) { io.read_bytes(Int16, f).to_i64 }
      when  3 then Array(Int64).new(n) { io.read_bytes(Int32, f).to_i64 }
      when  4 then Array(Int64).new(n) { io.read_byte.not_nil!.to_i64 }
      when  5 then Array(Int64).new(n) { io.read_bytes(UInt16, f).to_i64 }
      when  6 then Array(Int64).new(n) { io.read_bytes(UInt32, f).to_i64 }
      when 32 then Array(Float64).new(n) { io.read_bytes(Float32, f).to_f64 }
      else         Array(Float64).new(n) { io.read_bytes(Float64, f) }
      end
    end

    private def self.unpack(packed : Array(Int64), byte_count : Int32, unsigned : Bool, where : String) : Array(Int64)
      limit_up, limit_down = case {byte_count, unsigned}
                             when {1, true}  then {255_i64, 0_i64}
                             when {1, false} then {127_i64, -128_i64}
                             when {2, true}  then {65535_i64, 0_i64}
                             when {2, false} then {32767_i64, -32768_i64}
                             else                 fail("#{where}: IntegerPacking byteCount #{byte_count} is not 1 or 2")
                             end
      result = [] of Int64
      i = 0
      while i < packed.size
        value = 0_i64
        t = packed[i]
        while (t == limit_up || (!unsigned && t == limit_down)) && i + 1 < packed.size
          value += t
          i += 1
          t = packed[i]
        end
        value += t
        result << value
        i += 1
      end
      result
    end

    private def self.string_array(e : Hash(String, Value), _bytes : Bytes, where : String) : Array(String)
      string_data = e["stringData"]?.as?(String) || fail("#{where}: StringArray without stringData")
      data_enc = e["dataEncoding"]?.as?(Array(Value)) || fail("#{where}: StringArray without dataEncoding")
      off_enc = e["offsetEncoding"]?.as?(Array(Value)) || fail("#{where}: StringArray without offsetEncoding")
      indices = decode({"encoding" => data_enc, "data" => _bytes.as(Value)} of String => Value, where).as?(Array(Int64)) || fail("#{where}: string indices are not integers")
      raw_offsets = e["offsets"]?.as?(Bytes) || fail("#{where}: StringArray without offsets")
      offsets = decode({"encoding" => off_enc, "data" => raw_offsets.as(Value)} of String => Value, where).as?(Array(Int64)) || fail("#{where}: string offsets are not integers")
      strings = Array(String).new(offsets.size - 1)
      chars = string_data.bytes
      (0...offsets.size - 1).each do |i|
        a = offsets[i].to_i
        b = offsets[i + 1].to_i
        fail("#{where}: string offsets out of range") if a < 0 || b < a || b > chars.size
        strings << String.new(chars[a, b - a].to_unsafe, b - a)
      end
      indices.map do |ix|
        if ix < 0
          "?"
        else
          strings[ix.to_i]? || fail("#{where}: string index #{ix} out of range")
        end
      end
    end

    # A MessagePack decoder over a byte buffer.
    private class MsgPack
      def initialize(@b : Bytes)
        @i = 0
      end

      def read : Value
        byte = take(1)[0]
        case byte
        when 0x00..0x7f then byte.to_i64
        when 0x80..0x8f then map(byte & 0x0f)
        when 0x90..0x9f then array(byte & 0x0f)
        when 0xa0..0xbf then str(byte & 0x1f)
        when 0xc0       then nil
        when 0xc2       then false
        when 0xc3       then true
        when 0xc4       then bin(uint(1))
        when 0xc5       then bin(uint(2))
        when 0xc6       then bin(uint(4))
        when 0xca       then IO::ByteFormat::BigEndian.decode(Float32, take(4)).to_f64
        when 0xcb       then IO::ByteFormat::BigEndian.decode(Float64, take(8))
        when 0xcc       then uint(1).to_i64
        when 0xcd       then uint(2).to_i64
        when 0xce       then uint(4).to_i64
        when 0xcf       then v = uint(8); v > Int64::MAX ? v : v.to_i64
        when 0xd0       then IO::ByteFormat::BigEndian.decode(Int8, take(1)).to_i64
        when 0xd1       then IO::ByteFormat::BigEndian.decode(Int16, take(2)).to_i64
        when 0xd2       then IO::ByteFormat::BigEndian.decode(Int32, take(4)).to_i64
        when 0xd3       then IO::ByteFormat::BigEndian.decode(Int64, take(8))
        when 0xd9       then str(uint(1))
        when 0xda       then str(uint(2))
        when 0xdb       then str(uint(4))
        when 0xdc       then array(uint(2))
        when 0xdd       then array(uint(4))
        when 0xde       then map(uint(2))
        when 0xdf       then map(uint(4))
        when 0xe0..0xff then (byte.to_i8!).to_i64
        else                 BinaryCIFFile.fail("Unsupported MessagePack type 0x#{byte.to_s(16)} at byte #{@i - 1}")
        end
      end

      private def take(n : Int) : Bytes
        BinaryCIFFile.fail("Truncated MessagePack data") if n < 0 || @i + n > @b.size
        s = @b[@i, n]
        @i += n
        s
      end

      private def uint(n : Int32) : UInt64
        s = take(n)
        v = 0_u64
        s.each { |x| v = (v << 8) | x }
        v
      end

      private def str(n : Int) : String
        String.new(take(n.to_i))
      end

      private def bin(n : Int) : Bytes
        take(n.to_i).dup
      end

      private def array(n : Int) : Value
        BinaryCIFFile.fail("Implausible array length #{n}") if n > @b.size
        a = Array(Value).new(n.to_i)
        n.times { a << read }
        a
      end

      private def map(n : Int) : Value
        BinaryCIFFile.fail("Implausible map length #{n}") if n > @b.size
        h = {} of String => Value
        n.times do
          k = read
          BinaryCIFFile.fail("A map key is not a string") unless k.is_a?(String)
          h[k] = read
        end
        h
      end
    end
  end
end
