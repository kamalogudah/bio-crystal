require "../../support/structure"

alias D = Bio::Structure::Density

# Builds a map file byte by byte, independently of the reader: the layout is
# the CCP4/MRC2014 header written with explicit offsets.
private def map_file(values : Array(Float64), *, stored : {Int32, Int32, Int32}, mode : Int32 = 2, order : {Int32, Int32, Int32} = {1, 2, 3},
                     big : Bool = false, starts : {Int32, Int32, Int32} = {0, 0, 0}, sampling : {Int32, Int32, Int32}? = nil,
                     cell : Array(Float32) = [10_f32, 20_f32, 30_f32, 90_f32, 90_f32, 90_f32], origin : Array(Float32) = [0_f32, 0_f32, 0_f32],
                     nsymbt : Int32 = 0, stamp : Bool = true, magic : String = "MAP ", labels : Array(String) = [] of String) : Bytes
  fmt = big ? IO::ByteFormat::BigEndian : IO::ByteFormat::LittleEndian
  io = IO::Memory.new
  head = Bytes.new(1024)
  put_i = ->(off : Int32, v : Int32) { fmt.encode(v, head[off, 4]) }
  put_f = ->(off : Int32, v : Float32) { fmt.encode(v, head[off, 4]) }
  sm = sampling || stored
  put_i.call(0, stored[0])
  put_i.call(4, stored[1])
  put_i.call(8, stored[2])
  put_i.call(12, mode)
  put_i.call(16, starts[0])
  put_i.call(20, starts[1])
  put_i.call(24, starts[2])
  put_i.call(28, sm[0])
  put_i.call(32, sm[1])
  put_i.call(36, sm[2])
  cell.each_with_index { |c, i| put_f.call(40 + i * 4, c) }
  put_i.call(64, order[0])
  put_i.call(68, order[1])
  put_i.call(72, order[2])
  put_i.call(88, 1)
  put_i.call(92, nsymbt)
  origin.each_with_index { |c, i| put_f.call(196 + i * 4, c) }
  head[208, 4].copy_from(magic.to_slice)
  if stamp
    head[212] = big ? 0x11_u8 : 0x44_u8
    head[213] = big ? 0x11_u8 : 0x44_u8
  end
  put_i.call(220, labels.size)
  labels.each_with_index { |l, i| head[224 + i * 80, 80].copy_from(l.ljust(80).to_slice) }
  io.write(head)
  io.write(Bytes.new(nsymbt, 0x55_u8))
  values.each do |v|
    case mode
    when  0 then io.write_byte(v.to_i8.to_u8!)
    when  1 then fmt.encode(v.to_i16, io)
    when  2 then fmt.encode(v.to_f32, io)
    when  6 then fmt.encode(v.to_u16, io)
    when 12 then fmt.encode(half(v), io)
    end
  end
  io.to_slice.dup
end

# IEEE half-precision bits of a value that is exactly representable.
private def half(v : Float64) : UInt16
  return 0_u16 if v == 0
  sign = v < 0 ? 0x8000_u16 : 0_u16
  a = v.abs
  e = Math.log2(a).floor.to_i
  frac = ((a / 2.0 ** e - 1.0) * 1024).round.to_u16
  sign | ((e + 15).to_u16 << 10) | frac
end

# A value that identifies a voxel: 100 x + 10 y + z (crystal-axis indices).
private def code(x, y, z)
  100.0 * x + 10.0 * y + z
end

describe D::Map do
  describe "a real CCP4 map (PDBe 1UBQ, written by GEMMI)" do
    # Reference values read from the file with Python's struct module.
    map = D::Map.read_file(fixture_path("structure", "chemistry", "1ubq.ccp4"))

    it "reads the header" do
      map.extent.should eq({60, 48, 36})
      map.sampling.should eq({60, 48, 36})
      map.start.should eq({0, 0, 0})
      map.mode.should eq 2
      map.space_group_number.should eq 19
      map.labels.should eq ["written by GEMMI"]
      map.size.should eq 103_680
      map.cell.a.should be_close(50.84, 1e-5)
      map.cell.b.should be_close(42.77, 1e-5)
      map.cell.c.should be_close(28.95, 1e-5)
      map.cell.alpha.should eq 90.0
      map.voxel_size.x.should be_close(50.84 / 60, 1e-5)
    end

    it "keeps the four symmetry records of P 21 21 21 that follow the header" do
      map.extended_header.size.should eq 320
      ops = (0...4).map { |i| String.new(map.extended_header[i * 80, 80]).strip }
      ops.should eq ["x,y,z", "-x+1/2,-y,z+1/2", "x+1/2,-y+1/2,-z", "-x,y+1/2,-z+1/2"]
    end

    it "computes statistics from the voxels, in agreement with the header and the Python values" do
      st = map.stats
      st.min.should be_close(-1.1207895278930664, 1e-9)
      st.max.should be_close(3.016204357147217, 1e-9)
      st.mean.should be_close(0.0, 1e-7)
      st.rms.should be_close(0.48567652702331543, 1e-6)
      map.header_stats.min.should be_close(st.min, 1e-6)
      map.header_stats.max.should be_close(st.max, 1e-6)
      map.header_stats.rms.should be_close(st.rms, 1e-6)
    end

    it "indexes voxels with the fastest axis first" do
      map[0, 0, 0].should be_close(-0.19823426008224487, 1e-9)
      map[1, 2, 3].should be_close(-0.21222403645515442, 1e-9)
      map[59, 47, 35].should eq map.data.last
      map[-1, 0, 0]?.should be_nil
      expect_raises(IndexError) { map[60, 0, 0] }
    end

    it "places voxels on the grid in Å" do
      p = map.position(5, 6, 7)
      p.x.should be_close(5.0 / 60 * 50.84, 1e-5)
      p.y.should be_close(6.0 / 48 * 42.77, 1e-5)
      p.z.should be_close(7.0 / 36 * 28.95, 1e-5)
    end

    it "interpolates trilinearly: exact on voxels, linear between them, periodic past the cell edge" do
      map.value_at(map.position(5, 6, 7)).not_nil!.should be_close(map[5, 6, 7], 1e-6)
      mid = (map.position(5, 6, 7) + map.position(6, 6, 7)) / 2.0
      map.value_at(mid).not_nil!.should be_close((map[5, 6, 7] + map[6, 6, 7]) / 2.0, 1e-6)
      centre = map.position(5, 6, 7) + (map.position(6, 7, 8) - map.position(5, 6, 7)) / 2.0
      avg = [0, 1].flat_map { |a| [0, 1].flat_map { |b| [0, 1].map { |c| map[5 + a, 6 + b, 7 + c].to_f64 } } }.sum / 8
      map.value_at(centre).not_nil!.should be_close(avg, 1e-6)
      map.value_at(map.position(60, 0, 0)).not_nil!.should be_close(map[0, 0, 0], 1e-6)
      map.value_at(map.position(-1, 0, 0)).not_nil!.should be_close(map[59, 0, 0], 1e-6)
    end

    it "reads a gzip-compressed copy to the same voxels" do
      raw = File.read(fixture_path("structure", "chemistry", "1ubq.ccp4")).to_slice
      io = IO::Memory.new
      Compress::Gzip::Writer.open(io) { |gz| gz.write(raw) }
      D::Map.read(io.to_slice.dup).data.should eq map.data
    end

    it "writes and reads back the same map" do
      sink = IO::Memory.new
      D::Map.write(map, sink)
      back = D::Map.read(sink.to_slice.dup)
      back.data.should eq map.data
      back.cell.should eq map.cell
      back.labels.should eq map.labels
      back.space_group_number.should eq 19
      sink.size.should eq 1024 + 320 + 4 * 103_680
      back.extended_header.should eq map.extended_header
    end
  end

  describe "axis order" do
    # Stored as sections of rows of columns along crystal axes (3, 1, 2): the
    # fastest axis is Z, then X, then Y.
    it "permutes voxels back to X, Y, Z order" do
      nx, ny, nz = 2, 3, 4
      vals = [] of Float64
      ny.times { |y| nx.times { |x| nz.times { |z| vals << code(x, y, z) } } } # slowest Y, then X, fastest Z
      m = D::Map.read(map_file(vals, stored: {nz, nx, ny}, order: {3, 1, 2}, sampling: {nx, ny, nz}))
      m.extent.should eq({nx, ny, nz})
      nx.times { |x| ny.times { |y| nz.times { |z| m[x, y, z].should eq code(x, y, z) } } }
    end

    it "permutes the start indices with the axes" do
      vals = (0...24).map(&.to_f)
      m = D::Map.read(map_file(vals, stored: {4, 2, 3}, order: {3, 1, 2}, starts: {7, 8, 9}, sampling: {20, 20, 20}))
      # column axis is Z (start 7), row axis X (start 8), section axis Y (start 9)
      m.start.should eq({8, 9, 7})
      m.extent.should eq({2, 3, 4})
    end
  end

  describe "modes and byte order" do
    expected = (0...6).map { |i| (i - 2).to_f }
    {0 => "signed byte", 1 => "signed 16-bit", 2 => "float", 12 => "half float"}.each do |mode, name|
      [false, true].each do |big|
        it "reads mode #{mode} (#{name}) #{big ? "big" : "little"} endian" do
          m = D::Map.read(map_file(expected, stored: {6, 1, 1}, mode: mode, big: big))
          m.data.map(&.to_f64).should eq expected
          m.mode.should eq mode
        end
      end
    end

    it "reads mode 6 (unsigned 16-bit) values above 32767" do
      m = D::Map.read(map_file([0.0, 40000.0, 65535.0], stored: {3, 1, 1}, mode: 6))
      m.data.map(&.to_f64).should eq [0.0, 40000.0, 65535.0]
    end

    it "decodes half-precision subnormals, infinities and NaN" do
      D.half_to_f32(0x0001_u16).should eq (2.0 ** -24).to_f32
      D.half_to_f32(0x7c00_u16).should eq Float32::INFINITY
      D.half_to_f32(0xfc00_u16).should eq -Float32::INFINITY
      D.half_to_f32(0x7e00_u16).nan?.should be_true
      D.half_to_f32(0x3c00_u16).should eq 1.0_f32
      D.half_to_f32(0xc000_u16).should eq -2.0_f32
    end

    it "guesses the byte order when the machine stamp is blank" do
      vals = [1.0, 2.0, 3.0]
      D::Map.read(map_file(vals, stored: {3, 1, 1}, stamp: false)).data.map(&.to_f64).should eq vals
      D::Map.read(map_file(vals, stored: {3, 1, 1}, big: true, stamp: false)).data.map(&.to_f64).should eq vals
    end

    it "skips the symmetry records or extended header" do
      m = D::Map.read(map_file([1.0, 2.0], stored: {2, 1, 1}, nsymbt: 80))
      m.data.map(&.to_f64).should eq [1.0, 2.0]
      m.extended_header.size.should eq 80
    end
  end

  describe "origin and start" do
    it "adds the MRC2014 origin and the start offset to the position" do
      m = D::Map.read(map_file((0...8).map(&.to_f), stored: {2, 2, 2}, sampling: {10, 10, 10}, starts: {1, 0, 0},
        cell: [10_f32, 10_f32, 10_f32, 90_f32, 90_f32, 90_f32], origin: [-5_f32, 2_f32, 0_f32]))
      m.position(0, 0, 0).x.should be_close(1.0 - 5.0, 1e-6) # start 1 of 10 samples over 10 Å
      m.position(0, 1, 0).y.should be_close(1.0 + 2.0, 1e-6)
    end

    it "returns nil from value_at outside a box that is not a whole period" do
      m = D::Map.read(map_file((0...8).map(&.to_f), stored: {2, 2, 2}, sampling: {10, 10, 10}))
      m.value_at(m.position(0, 0, 0)).not_nil!.should be_close(0.0, 1e-6)
      m.value_at(m.position(1, 1, 1)).not_nil!.should be_close(7.0, 1e-6)
      m.value_at(m.position(2, 0, 0)).should be_nil
      m.value_at(m.position(-1, 0, 0)).should be_nil
      m.values_at([] of BS::Atom).should eq [] of Float64?
    end

    it "handles a non-orthogonal cell through the orthogonalization matrix" do
      m = D::Map.read(map_file((0...8).map(&.to_f), stored: {2, 2, 2}, sampling: {2, 2, 2},
        cell: [10_f32, 10_f32, 10_f32, 90_f32, 90_f32, 120_f32]))
      p = m.position(1, 0, 0) # a: along x
      p.x.should be_close(5.0, 1e-5)
      m.position(0, 1, 0).x.should be_close(-2.5, 1e-5) # b = (10 cos 120°, 10 sin 120°, 0) / 2
      m.position(0, 1, 0).y.should be_close(10 * Math.sin(2 * Math::PI / 3) / 2, 1e-5)
      m.value_at(m.position(1, 0, 0)).not_nil!.should be_close(1.0, 1e-5)
    end

    it "wraps periodic maps modulo sampling when extent exceeds sampling (inclusive 0..N cell)" do
      # sampling is 4 along X, stored extent is 5 (voxels 0,1,2,3 and duplicate 4 == 0)
      vals = [10.0, 20.0, 30.0, 40.0, 10.0]
      m = D::Map.read(map_file(vals, stored: {5, 1, 1}, sampling: {4, 1, 1}, cell: [4_f32, 1_f32, 1_f32, 90_f32, 90_f32, 90_f32]))
      m.value_at(m.position(4, 0, 0)).not_nil!.should be_close(10.0, 1e-6)
      m.value_at(m.position(5, 0, 0)).not_nil!.should be_close(20.0, 1e-6)
      m.value_at(m.position(-1, 0, 0)).not_nil!.should be_close(40.0, 1e-6)
    end
  end

  describe "malformed input" do
    good = map_file([1.0, 2.0, 3.0, 4.0], stored: {2, 2, 1})

    it "rejects a file shorter than a header" do
      e = expect_raises(Bio::ParseError) { D::Map.read(good[0, 1000]) }
      e.format.should eq "CCP4/MRC"
      e.byte_offset.should eq 0
    end

    it "rejects missing voxels and reports where the data stops" do
      e = expect_raises(Bio::ParseError, /Truncated/) { D::Map.read(good[0, good.size - 1]) }
      e.byte_offset.should_not be_nil
      expect_raises(Bio::ParseError, /Truncated/) { D::Map.read(good[0, 1024]) }
    end

    it "rejects a header that claims a huge box on a short file without allocating it" do
      huge = map_file([1.0], stored: {1, 1, 1})
      IO::ByteFormat::LittleEndian.encode(40_000, huge[0, 4])
      IO::ByteFormat::LittleEndian.encode(40_000, huge[4, 4])
      IO::ByteFormat::LittleEndian.encode(40_000, huge[8, 4])
      expect_raises(Bio::ParseError, /Truncated/) { D::Map.read(huge) }
    end

    it "rejects a truncated extended header and a huge NSYMBT on a short file" do
      expect_raises(Bio::ParseError, /extended header/) { D::Map.read(map_file([1.0], stored: {1, 1, 1}, nsymbt: 80)[0, 1024 + 10]) }
      huge_ext = map_file([1.0], stored: {1, 1, 1})
      IO::ByteFormat::LittleEndian.encode(500_000_000, huge_ext[92, 4])
      expect_raises(Bio::ParseError, /extended header/) { D::Map.read(huge_ext) }
    end

    it "accepts a legacy pre-CCP4-v2 map with NUL magic and blank machine stamp" do
      legacy = map_file([1.0, 2.0], stored: {2, 1, 1}, stamp: false, magic: "\0\0\0\0")
      D::Map.read(legacy).data.map(&.to_f64).should eq [1.0, 2.0]
    end

    it "rejects a wrong magic string" do
      expect_raises(Bio::ParseError, /MAP/) { D::Map.read(map_file([1.0], stored: {1, 1, 1}, magic: "XXXX")) }
    end

    it "rejects an unsupported mode" do
      expect_raises(Bio::ParseError, /mode 3/) { D::Map.read(map_file([1.0], stored: {1, 1, 1}, mode: 3)) }
      expect_raises(Bio::ParseError, /mode 4/) { D::Map.read(map_file([1.0], stored: {1, 1, 1}, mode: 4)) }
    end

    it "rejects non-positive dimensions, sampling, and an axis order that is not a permutation" do
      expect_raises(Bio::ParseError, /dimensions/) { D::Map.read(map_file([] of Float64, stored: {0, 1, 1})) }
      expect_raises(Bio::ParseError, /Sampling/) { D::Map.read(map_file([1.0], stored: {1, 1, 1}, sampling: {1, 0, 1})) }
      expect_raises(Bio::ParseError, /permutation/) { D::Map.read(map_file([1.0], stored: {1, 1, 1}, order: {1, 1, 3})) }
    end

    it "rejects a cell that is not a parallelepiped" do
      expect_raises(Bio::ParseError, /unit cell/) { D::Map.read(map_file([1.0], stored: {1, 1, 1}, cell: [10_f32, 10_f32, 10_f32, 120_f32, 120_f32, 120_f32])) }
      expect_raises(Bio::ParseError, /unit cell/) { D::Map.read(map_file([1.0], stored: {1, 1, 1}, cell: [0_f32, 10_f32, 10_f32, 90_f32, 90_f32, 90_f32])) }
    end

    it "rejects a header that is valid in neither byte order" do
      bad = map_file([1.0], stored: {1, 1, 1}, stamp: false)
      IO::ByteFormat::LittleEndian.encode(999, bad[12, 4]) # mode
      expect_raises(Bio::ParseError) { D::Map.read(bad) }
    end

    it "rejects a corrupt gzip file" do
      expect_raises(Bio::ParseError, /gzip/) { D::Map.read(Bytes[0x1f, 0x8b, 0x08, 0x00, 1, 2, 3, 4, 5, 6, 7, 8]) }
    end

    it "rejects invalid arguments to the constructor" do
      cell = BS::Cell.new(10.0, 10.0, 10.0)
      expect_raises(ArgumentError) { D::Map.new([1_f32], {2, 1, 1}, {0, 0, 0}, {2, 1, 1}, cell) }
      expect_raises(ArgumentError) { D::Map.new([1_f32], {1, 1, 1}, {0, 0, 0}, {1, 1, 1}, BS::Cell.new(0.0, 1.0, 1.0)) }
    end
  end
end
