require "../../support/structure"

# A minimal MessagePack writer for building BinaryCIF test documents.
module MP
  # ameba:disable Style/VerboseNilType
  alias V = Nil | Bool | Int64 | Float64 | String | Bytes | Array(V) | Hash(String, V)

  def self.pack(v : V, io : IO = IO::Memory.new) : IO::Memory
    io = io.as(IO::Memory)
    case v
    when Nil  then io.write_byte 0xc0
    when Bool then io.write_byte(v ? 0xc3_u8 : 0xc2_u8)
    when Int64
      if 0 <= v < 128
        io.write_byte v.to_u8
      elsif v < 0 && v >= -32
        io.write_byte v.to_i8!.to_u8!
      elsif v >= 0 && v < 65536
        io.write_byte 0xcd
        io.write_bytes(v.to_u16, IO::ByteFormat::BigEndian)
      else
        io.write_byte 0xd3
        io.write_bytes(v, IO::ByteFormat::BigEndian)
      end
    when Float64
      io.write_byte 0xcb
      io.write_bytes(v, IO::ByteFormat::BigEndian)
    when String
      io.write_byte 0xdb
      io.write_bytes(v.bytesize.to_u32, IO::ByteFormat::BigEndian)
      io << v
    when Bytes
      io.write_byte 0xc6
      io.write_bytes(v.size.to_u32, IO::ByteFormat::BigEndian)
      io.write v
    when Array
      io.write_byte 0xdd
      io.write_bytes(v.size.to_u32, IO::ByteFormat::BigEndian)
      v.each { |x| pack(x, io) }
    when Hash
      io.write_byte 0xdf
      io.write_bytes(v.size.to_u32, IO::ByteFormat::BigEndian)
      v.each { |k, x| pack(k, io); pack(x, io) }
    end
    io
  end

  def self.le(values : Array(Number), type : Symbol) : Bytes
    io = IO::Memory.new
    f = IO::ByteFormat::LittleEndian
    values.each do |x|
      case type
      when :i8  then io.write_bytes(x.to_i8, f)
      when :i16 then io.write_bytes(x.to_i16, f)
      when :i32 then io.write_bytes(x.to_i32, f)
      when :u8  then io.write_bytes(x.to_u8, f)
      when :u16 then io.write_bytes(x.to_u16, f)
      when :u32 then io.write_bytes(x.to_u32, f)
      when :f32 then io.write_bytes(x.to_f32, f)
      when :f64 then io.write_bytes(x.to_f64, f)
      end
    end
    io.to_slice.dup
  end

  def self.enc(kind : String, **opts) : V
    h = {"kind" => kind.as(V)} of String => V
    opts.each { |k, v| h[k.to_s] = v.as(V) }
    h
  end

  # A one-category document: `columns` is name => {encodings, data, mask?}.
  def self.document(category : String, rows : Int, columns : Array({String, Array(V), Bytes, Bytes?})) : Bytes
    cols = columns.map do |(name, encodings, data, mask)|
      m = mask ? ({"encoding" => [enc("ByteArray", type: 4_i64)] of V, "data" => mask.as(V)} of String => V).as(V) : nil.as(V)
      {"name" => name.as(V), "data" => ({"encoding" => encodings.as(V), "data" => data.as(V)} of String => V).as(V), "mask" => m} of String => V
    end
    cat = {"name" => category.as(V), "rowCount" => rows.to_i64.as(V), "columns" => cols.map(&.as(V)).as(V)} of String => V
    cats = [cat.as(V)] of V
    block = {"header" => "T".as(V), "categories" => cats.as(V)} of String => V
    blocks = [block.as(V)] of V
    doc = {"version" => "0.3.0".as(V), "dataBlocks" => blocks.as(V)} of String => V
    pack(doc).to_slice.dup
  end
end

private def parse_one(columns, rows = 3, category = "_t")
  blocks = BS::BinaryCIFFile.parse(MP.document(category, rows, columns))
  blocks.first["t"]
end

describe BS::BinaryCIFFile do
  it "decodes ByteArray element types" do
    cols = [
      {"i8", [MP.enc("ByteArray", type: 1_i64)] of MP::V, MP.le([-1, 2, 3], :i8), nil},
      {"i16", [MP.enc("ByteArray", type: 2_i64)] of MP::V, MP.le([-300, 2, 3], :i16), nil},
      {"i32", [MP.enc("ByteArray", type: 3_i64)] of MP::V, MP.le([-70000, 2, 3], :i32), nil},
      {"u8", [MP.enc("ByteArray", type: 4_i64)] of MP::V, MP.le([255, 2, 3], :u8), nil},
      {"u16", [MP.enc("ByteArray", type: 5_i64)] of MP::V, MP.le([65535, 2, 3], :u16), nil},
      {"u32", [MP.enc("ByteArray", type: 6_i64)] of MP::V, MP.le([4_000_000_000_u32, 2, 3], :u32), nil},
      {"f32", [MP.enc("ByteArray", type: 32_i64)] of MP::V, MP.le([1.5, -2.25, 0.0], :f32), nil},
      {"f64", [MP.enc("ByteArray", type: 33_i64)] of MP::V, MP.le([0.1, -2.25e300, 3.0], :f64), nil},
    ]
    t = parse_one(cols)
    t.column("i8").should eq %w[-1 2 3]
    t.column("i16").should eq %w[-300 2 3]
    t.column("i32").should eq %w[-70000 2 3]
    t.column("u8").should eq %w[255 2 3]
    t.column("u16").should eq %w[65535 2 3]
    t.column("u32").should eq %w[4000000000 2 3]
    t.column("f32").should eq %w[1.5 -2.25 0.0]
    t.column("f64").map(&.to_f).should eq [0.1, -2.25e300, 3.0]
  end

  it "decodes integer packing, delta, run length, fixed point, and interval quantization" do
    # signed 1-byte packing: 300 = 127 + 127 + 46, -200 = -128 + -72, 5
    packed = MP.le([127, 127, 46, -128, -72, 5], :i8)
    cols = [
      {"packed", [MP.enc("IntegerPacking", byteCount: 1_i64, isUnsigned: false, srcSize: 3_i64), MP.enc("ByteArray", type: 1_i64)] of MP::V, packed, nil},
      # unsigned 2-byte packing: 70000 = 65535 + 4465
      {"upacked", [MP.enc("IntegerPacking", byteCount: 2_i64, isUnsigned: true, srcSize: 3_i64), MP.enc("ByteArray", type: 5_i64)] of MP::V, MP.le([65535, 4465, 1, 2], :u16), nil},
      {"delta", [MP.enc("Delta", origin: 100_i64, srcType: 3_i64), MP.enc("ByteArray", type: 3_i64)] of MP::V, MP.le([1, 1, -5], :i32), nil},
      {"runs", [MP.enc("RunLength", srcType: 3_i64, srcSize: 3_i64), MP.enc("ByteArray", type: 3_i64)] of MP::V, MP.le([7, 2, 9, 1], :i32), nil},
      {"fixed", [MP.enc("FixedPoint", factor: 100.0, srcType: 33_i64), MP.enc("ByteArray", type: 3_i64)] of MP::V, MP.le([150, -25, 0], :i32), nil},
      {"quant", [MP.enc("IntervalQuantization", min: 0.0, max: 10.0, numSteps: 11_i64, srcType: 33_i64), MP.enc("ByteArray", type: 3_i64)] of MP::V, MP.le([0, 5, 10], :i32), nil},
    ]
    t = parse_one(cols)
    t.column("packed").should eq %w[300 -200 5]
    t.column("upacked").should eq %w[70000 1 2]
    t.column("delta").should eq %w[101 102 97]
    t.column("runs").should eq %w[7 7 9]
    t.column("fixed").should eq %w[1.5 -0.25 0.0]
    t.column("quant").map(&.to_f).should eq [0.0, 5.0, 10.0]
  end

  it "decodes string arrays, missing indices, and masks" do
    string_enc = MP.enc("StringArray", dataEncoding: [MP.enc("ByteArray", type: 4_i64)] of MP::V, stringData: "abcde",
      offsetEncoding: [MP.enc("ByteArray", type: 4_i64)] of MP::V, offsets: MP.le([0, 2, 5], :u8))
    cols = [
      {"s", [string_enc] of MP::V, MP.le([1, 0, 255], :u8), nil}, # 255 is not -1 in u8; use i8 below
      {"m", [MP.enc("ByteArray", type: 3_i64)] of MP::V, MP.le([10, 20, 30], :i32), MP.le([0, 1, 2], :u8)},
    ]
    expect_raises(Bio::ParseError, /string index/) { parse_one(cols) }
    signed = MP.enc("StringArray", dataEncoding: [MP.enc("ByteArray", type: 1_i64)] of MP::V, stringData: "abcde",
      offsetEncoding: [MP.enc("ByteArray", type: 4_i64)] of MP::V, offsets: MP.le([0, 2, 5], :u8))
    cols2 = [
      {"s", [signed] of MP::V, MP.le([1, 0, -1], :i8), nil},
      cols[1],
    ]
    t = parse_one(cols2)
    t.column("s").should eq ["cde", "ab", "?"]
    t.column("m").should eq ["10", ".", "?"]
    t.present(1, "m").should be_nil
  end

  it "rejects malformed documents" do
    fixture = File.read(fixture_path("structure", "disorder.bcif")).to_slice
    expect_raises(Bio::ParseError, /Truncated/) { BS::BinaryCIFFile.parse(fixture[0, fixture.size // 2]) }
    expect_raises(Bio::ParseError, /top-level/) { BS::BinaryCIFFile.parse(MP.le([1], :u8)) }
    expect_raises(Bio::ParseError, /Unsupported MessagePack/) { BS::BinaryCIFFile.parse(MP.le([0xc1], :u8)) }
    broken = fixture.dup
    text = String.new(broken)
    idx = text.byte_index("IntegerPacking").not_nil!
    broken[idx] = 'X'.ord.to_u8
    expect_raises(Bio::ParseError, /unsupported encoding/) { BS::BinaryCIFFile.parse(broken) }
    bad_count = [{"x", [MP.enc("ByteArray", type: 3_i64)] of MP::V, MP.le([1, 2], :i32), nil}]
    expect_raises(Bio::ParseError, /2 values for 3 rows/) { parse_one(bad_count) }
    bad_type = [{"x", [MP.enc("ByteArray", type: 99_i64)] of MP::V, MP.le([1, 2, 3], :i32), nil}]
    expect_raises(Bio::ParseError, /unknown ByteArray type/) { parse_one(bad_type) }
    odd = [{"x", [MP.enc("ByteArray", type: 3_i64)] of MP::V, MP.le([1, 2, 3], :u8), nil}]
    expect_raises(Bio::ParseError, /multiple/) { parse_one(odd) }
    rl = [{"x", [MP.enc("RunLength", srcType: 3_i64, srcSize: 5_i64), MP.enc("ByteArray", type: 3_i64)] of MP::V, MP.le([7, 2, 9, 1], :i32), nil}]
    expect_raises(Bio::ParseError, /RunLength expands/) { parse_one(rl, 5) }
    bad_pack = [{"x", [MP.enc("IntegerPacking", byteCount: 4_i64, isUnsigned: false, srcSize: 3_i64), MP.enc("ByteArray", type: 3_i64)] of MP::V, MP.le([1, 2, 3], :i32), nil}]
    expect_raises(Bio::ParseError, /byteCount/) { parse_one(bad_pack) }
  end

  it "selects a block by name" do
    bytes = File.read(fixture_path("structure", "disorder.bcif")).to_slice
    BS::BinaryCIFFile.read(bytes, block: "9TST").id.should eq "9TST"
    expect_raises(KeyError) { BS::BinaryCIFFile.read(bytes, block: "nope") }
  end

  it "is not fooled by a hostile length prefix" do
    # an array claiming 4 billion elements in a few bytes
    expect_raises(Bio::ParseError, /Implausible|Truncated/) { BS::BinaryCIFFile.parse(MP.le([0xdd, 0xff, 0xff, 0xff, 0xff], :u8)) }
  end
end

describe BS::PDBMLFile do
  it "reads the fixture and honors xsi:nil" do
    s = BS::PDBMLFile.read(StructureSpec.fixture("disorder.xml"))
    s[0]["A"][2]["CB"].as(BS::DisorderedAtom).altlocs.should eq ['A', 'B']
    s[0]["A"][{" ", 3, 'A'}].resname.should eq "ALA"
    s[0]["A"][{"H_ZN", 102, ' '}]["ZN"].charge.should eq "2+"
  end

  it "rejects malformed XML and documents without categories" do
    expect_raises(Bio::ParseError, /Malformed XML/) { BS::PDBMLFile.read("<a><b></a>") }
    expect_raises(Bio::ParseError, /No categories/) { BS::PDBMLFile.read("<datablock/>") }
  end

  it "does not load external entities" do
    xml = %(<?xml version="1.0"?><!DOCTYPE d [<!ENTITY x SYSTEM "file:///etc/passwd">]><datablock><atom_siteCategory><atom_site id="1"><group_PDB>&x;</group_PDB></atom_site></atom_siteCategory></datablock>)
    block = BS::PDBMLFile.parse(xml)
    block["atom_site"][0, "group_PDB"].should_not contain("root:")
  end
end
