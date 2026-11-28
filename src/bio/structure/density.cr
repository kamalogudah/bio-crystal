require "./entities"
require "./gzip"
require "../errors"

module Bio::Structure
  # Electron-density and cryo-EM maps in the CCP4 and MRC2014 layouts.
  #
  # ```
  # map = Bio::Structure::Density::Map.read_file("emd_1001.map.gz")
  # map.stats.mean           # statistics of the voxels actually read
  # map.value_at(atom.coord) # trilinear interpolation, in the map's unit; nil outside
  # map.position(0, 0, 0)    # Cartesian position of a voxel, in Å
  # Bio::Structure::Density::Map.write(map, io)
  # ```
  #
  # ## Layout
  #
  # A 1024-byte header of 56 four-byte words and ten 80-character labels,
  # `NSYMBT` bytes of symmetry records or an extended header, then the voxels.
  # Words used here (1-based): 1-3 `NC NR NS` (columns, rows, sections as
  # stored), 4 `MODE`, 5-7 `NCSTART NRSTART NSSTART`, 8-10 `NX NY NZ` (grid
  # samples along the cell edges), 11-13 cell edges in Å, 14-16 cell angles in
  # degrees, 17-19 `MAPC MAPR MAPS` (which of the crystal axes 1=X, 2=Y, 3=Z
  # the columns, rows, sections run along), 20-22 `DMIN DMAX DMEAN`, 23
  # `ISPG`, 24 `NSYMBT`, 50-52 `ORIGIN` (MRC2014, Å), 53 `MAP ` (the magic
  # string), 54 `MACHST` (byte order), 55 `RMS`, 56 `NLABL`.
  #
  # Byte order comes from `MACHST` (`0x44` or `0x41` first byte: little endian,
  # `0x11`: big endian); when that word is blank, a byte order in which `MODE`
  # is a valid mode and the dimensions are positive is used, and a map that
  # fits neither raises. Modes read: 0 (signed byte), 1 (signed 16-bit), 2
  # (32-bit float), 6 (unsigned 16-bit), 12 (16-bit float). Complex modes 3 and
  # 4, and any other mode, raise. Voxels are stored as `Float32`.
  #
  # ## Axes and units
  #
  # `Map#[]` and `Map#position` use *crystal-axis* indices (`i` along X, `j`
  # along Y, `k` along Z), counted from the first stored voxel along each axis
  # (so `0` is the voxel at `start`); a permuted file is permuted back on
  # reading. The position in Å of grid point `g = start + index` is
  # `cell.orthogonalization · (g / sampling) + origin`: for CCP4 maps the
  # origin is zero and the `start` words place the box; for MRC2014 EM maps
  # `start` is usually zero and `ORIGIN` places the box. A file that sets both
  # has them added.
  #
  # `DMIN DMAX DMEAN RMS` of the header are kept as `header_stats` and never
  # used in place of `stats`, which is computed from the voxels (`RMS` is the
  # standard deviation about the mean, as CCP4 defines it).
  #
  # Malformed input (not a map, a bad dimension or mode, a cell that is not a
  # real parallelepiped, or fewer voxel bytes than the header promises) raises
  # `Bio::ParseError` with `format` `"CCP4/MRC"` and the byte offset.
  module Density
    FORMAT      = "CCP4/MRC"
    HEADER_SIZE = 1024

    record Stats, min : Float64, max : Float64, mean : Float64, rms : Float64
    record HeaderStats, min : Float32, max : Float32, mean : Float32, rms : Float32

    class Map
      getter data : Array(Float32)
      # Stored extent along the crystal axes X, Y, Z.
      getter extent : {Int32, Int32, Int32}
      # Grid index (along X, Y, Z) of the first stored voxel.
      getter start : {Int32, Int32, Int32}
      # Grid samples along the cell edges (`NX NY NZ`).
      getter sampling : {Int32, Int32, Int32}
      getter cell : Cell
      # `ORIGIN` in Å.
      getter origin : Vec3
      getter mode : Int32
      getter space_group_number : Int32
      getter labels : Array(String)
      # The `NSYMBT` bytes after the header, unread.
      getter extended_header : Bytes
      getter header_stats : HeaderStats

      def initialize(@data : Array(Float32), @extent : {Int32, Int32, Int32}, @start : {Int32, Int32, Int32},
                     @sampling : {Int32, Int32, Int32}, @cell : Cell, *, @origin : Vec3 = Vec3::ZERO, @mode : Int32 = 2,
                     @space_group_number : Int32 = 1, @labels : Array(String) = [] of String,
                     @extended_header : Bytes = Bytes.empty, @header_stats : HeaderStats = HeaderStats.new(0_f32, 0_f32, 0_f32, 0_f32))
        raise ArgumentError.new("Map has #{@data.size} voxels but the extent #{@extent} needs #{@extent[0].to_i64 * @extent[1] * @extent[2]}") if @data.size.to_i64 != @extent[0].to_i64 * @extent[1] * @extent[2]
        raise ArgumentError.new("Extent #{@extent} and sampling #{@sampling} must be positive") unless @extent.to_a.all? { |v| v > 0 } && @sampling.to_a.all? { |v| v > 0 }
        raise ArgumentError.new("Not a valid unit cell: #{@cell}") unless @cell.valid?
      end

      def size : Int32
        @data.size
      end

      # The voxel at crystal-axis indices *i*, *j*, *k* (0-based from `start`).
      # Raises `IndexError` outside the stored box.
      def [](i : Int32, j : Int32, k : Int32) : Float32
        raise IndexError.new("Voxel (#{i}, #{j}, #{k}) outside the stored extent #{@extent}") unless 0 <= i < @extent[0] && 0 <= j < @extent[1] && 0 <= k < @extent[2]
        @data.unsafe_fetch((k * @extent[1] + j) * @extent[0] + i)
      end

      def []?(i : Int32, j : Int32, k : Int32) : Float32?
        return unless 0 <= i < @extent[0] && 0 <= j < @extent[1] && 0 <= k < @extent[2]
        @data.unsafe_fetch((k * @extent[1] + j) * @extent[0] + i)
      end

      # The position in Å of voxel *i*, *j*, *k* (any integers, also outside
      # the stored box).
      def position(i : Int, j : Int, k : Int) : Vec3
        frac = Vec3.new((@start[0] + i).to_f / @sampling[0], (@start[1] + j).to_f / @sampling[1], (@start[2] + k).to_f / @sampling[2])
        @cell.to_cartesian(frac) + @origin
      end

      # Voxel spacing in Å along the cell edges: edge length over samples.
      def voxel_size : Vec3
        Vec3.new(@cell.a / @sampling[0], @cell.b / @sampling[1], @cell.c / @sampling[2])
      end

      # Whether the box covers a whole period along each axis (so the map
      # repeats and `value_at` wraps).
      def periodic?(axis : Int32) : Bool
        @extent[axis] >= @sampling[axis]
      end

      # Minimum, maximum, mean and standard deviation of the voxels.
      def stats : Stats
        n = @data.size
        lo = Float64::INFINITY
        hi = -Float64::INFINITY
        sum = 0.0
        @data.each do |v|
          f = v.to_f64
          lo = f if f < lo
          hi = f if f > hi
          sum += f
        end
        mean = sum / n
        ss = 0.0
        @data.each { |v| ss += (v - mean) ** 2 }
        Stats.new(lo, hi, mean, Math.sqrt(ss / n))
      end

      # Trilinear interpolation at *point* (Å). `nil` where any of the eight
      # surrounding voxels is outside the stored box, except that along an axis
      # whose box covers a full period the map wraps.
      def value_at(point : Vec3) : Float64?
        frac = @cell.to_fractional(point - @origin)
        g = {frac.x * @sampling[0] - @start[0], frac.y * @sampling[1] - @start[1], frac.z * @sampling[2] - @start[2]}
        base = StaticArray(Int32, 3).new(0)
        t = StaticArray(Float64, 3).new(0.0)
        3.times do |ax|
          v = g[ax]
          if periodic?(ax)
            period = @sampling[ax]
            v = v % period
            v += period if v < 0
            f = v.floor
            base[ax] = f.to_i % period
            t[ax] = v - f
          elsif v < 0 || v > @extent[ax] - 1
            return
          else
            f = v.floor
            base[ax] = f.to_i
            t[ax] = v - f
            base[ax] = @extent[ax] - 1 if base[ax] >= @extent[ax]
          end
        end
        acc = 0.0
        8.times do |c|
          w = 1.0
          idx = StaticArray(Int32, 3).new(0)
          3.times do |ax|
            hit = (c >> ax) & 1
            idx[ax] = base[ax] + hit
            w *= hit == 1 ? t[ax] : 1.0 - t[ax]
          end
          next if w == 0.0
          3.times do |ax|
            if periodic?(ax)
              idx[ax] %= @sampling[ax]
            elsif idx[ax] >= @extent[ax]
              return
            end
          end
          acc += w * @data.unsafe_fetch((idx[2] * @extent[1] + idx[1]) * @extent[0] + idx[0])
        end
        acc
      end

      # The interpolated value at each atom, `nil` outside the map.
      def values_at(atoms : Enumerable(Atom)) : Array(Float64?)
        atoms.map { |a| value_at(a.coord) }.to_a
      end

      # Reads a map from *io*. Raises `Bio::ParseError`.
      def self.read(io : ::IO) : Map
        head = Bytes.new(HEADER_SIZE)
        got = io.read_fully?(head)
        raise Bio::ParseError.new("Truncated map: the header needs #{HEADER_SIZE} bytes", format: FORMAT, byte_offset: 0_i64) unless got
        Parser.new(head).run(io)
      end

      def self.read(bytes : Bytes) : Map
        read(IO::Memory.new(Bio::Structure.gunzip(bytes)))
      end

      # Reads *path*; a gzip-compressed file is unpacked first (EMDB serves
      # `.map.gz`).
      def self.read_file(path : Path | String) : Map
        read(File.read(path).to_slice)
      end

      # Writes *map* as little-endian 32-bit floats (mode 2) with the stored
      # axes in X, Y, Z order (`MAPC MAPR MAPS` = 1 2 3), statistics computed
      # from the voxels, and the labels and extended header kept.
      def self.write(map : Map, io : ::IO) : Nil
        Writer.write(map, io)
      end
    end

    # :nodoc:
    class Parser
      def initialize(@head : Bytes)
        @little = true
      end

      private def fail(message : String, offset : Int64 = 0_i64) : NoReturn
        raise Bio::ParseError.new(message, format: FORMAT, byte_offset: offset)
      end

      private def i32(word : Int32) : Int32
        (@little ? IO::ByteFormat::LittleEndian : IO::ByteFormat::BigEndian).decode(Int32, @head[word * 4, 4])
      end

      private def f32(word : Int32) : Float32
        (@little ? IO::ByteFormat::LittleEndian : IO::ByteFormat::BigEndian).decode(Float32, @head[word * 4, 4])
      end

      private def plausible? : Bool
        m = i32(3)
        (0..12).includes?(m) && i32(0) > 0 && i32(1) > 0 && i32(2) > 0 && i32(0) < 1_000_000 && i32(1) < 1_000_000 && i32(2) < 1_000_000
      end

      def run(io : ::IO) : Map
        stamp = @head[212]
        magic = String.new(@head[208, 4])
        case stamp
        when 0x44, 0x41 then @little = true
        when 0x11       then @little = false
        else
          @little = true
          unless plausible?
            @little = false
            fail("Not a CCP4/MRC map: no byte order stamp and the header is not valid in either order") unless plausible?
          end
        end
        fail("Not a CCP4/MRC map: word 53 is #{magic.inspect}, not \"MAP \"", 208_i64) unless magic == "MAP " || magic == "MAP\0" || (magic == "\0\0\0\0" && stamp == 0)
        nc, nr, ns = i32(0), i32(1), i32(2)
        mode = i32(3)
        starts = {i32(4), i32(5), i32(6)}
        nx, ny, nz = i32(7), i32(8), i32(9)
        fail("Grid dimensions must be positive: #{nc} x #{nr} x #{ns}", 0_i64) unless nc > 0 && nr > 0 && ns > 0
        fail("Sampling must be positive: #{nx} x #{ny} x #{nz}", 28_i64) unless nx > 0 && ny > 0 && nz > 0
        mapc, mapr, maps = i32(16), i32(17), i32(18)
        order = [mapc, mapr, maps]
        fail("Axis order #{order} is not a permutation of 1, 2, 3", 64_i64) unless order.sort == [1, 2, 3]
        fail("Unsupported mode #{mode} (read 0, 1, 2, 6, 12)", 12_i64) unless {0, 1, 2, 6, 12}.includes?(mode)
        cell = Cell.new(f32(10).to_f64, f32(11).to_f64, f32(12).to_f64, f32(13).to_f64, f32(14).to_f64, f32(15).to_f64, "P 1", 1)
        fail("Not a valid unit cell: #{cell}", 40_i64) unless cell.valid?
        nsymbt = i32(23)
        fail("Negative NSYMBT #{nsymbt}", 92_i64) if nsymbt < 0
        total = nc.to_i64 * nr * ns
        bytes_per = {0 => 1, 1 => 2, 2 => 4, 6 => 2, 12 => 2}[mode]
        ext = read_extended_header(io, nsymbt)
        # Read the voxels in chunks so that a header claiming a huge box on a
        # short file fails before it allocates the box.
        voxels = Array(Float32).new({total, 1_i64 << 22}.min)
        chunk = Bytes.new({total * bytes_per, 1_i64 << 20}.min.to_i)
        remaining = total * bytes_per
        offset = HEADER_SIZE.to_i64 + nsymbt
        while remaining > 0
          want = {remaining, chunk.size.to_i64}.min.to_i
          part = chunk[0, want]
          n = io.read_fully?(part) ? want : fail("Truncated map: #{total} voxels of mode #{mode} need #{total * bytes_per} bytes, the file ends #{remaining} bytes short", offset)
          decode(part, mode, voxels)
          offset += n
          remaining -= n
        end
        data, extent = permute(voxels, {nc, nr, ns}, order)
        st = StaticArray(Int32, 3).new(0)
        3.times { |c| st[order[c] - 1] = starts[c] }
        extent_start = {st[0], st[1], st[2]}
        origin = Vec3.new(f32(49).to_f64, f32(50).to_f64, f32(51).to_f64)
        fail("Non-finite ORIGIN", 196_i64) unless origin.x.finite? && origin.y.finite? && origin.z.finite?
        labels = [] of String
        count = i32(55).clamp(0, 10)
        count.times { |l| labels << String.new(@head[224 + l * 80, 80]).rstrip(" \0") }
        stats = HeaderStats.new(f32(19), f32(20), f32(21), f32(54))
        Map.new(data, extent, extent_start, {nx, ny, nz}, cell, origin: origin, mode: mode, space_group_number: i32(22),
          labels: labels, extended_header: ext, header_stats: stats)
      end

      private def read_extended_header(io : ::IO, nsymbt : Int32) : Bytes
        return Bytes.empty if nsymbt == 0
        # Read in chunks so a corrupt header claiming a huge NSYMBT on a short
        # file fails before allocating it.
        buf = IO::Memory.new({nsymbt, 1 << 20}.min)
        chunk = Bytes.new({nsymbt, 1 << 20}.min)
        remaining = nsymbt
        while remaining > 0
          want = {remaining, chunk.size}.min
          part = chunk[0, want]
          fail("Truncated map: the extended header needs #{nsymbt} bytes", HEADER_SIZE.to_i64) unless io.read_fully?(part)
          buf.write(part)
          remaining -= want
        end
        buf.to_slice.dup
      end

      private def decode(part : Bytes, mode : Int32, sink : Array(Float32)) : Nil
        fmt = @little ? IO::ByteFormat::LittleEndian : IO::ByteFormat::BigEndian
        case mode
        when 0
          part.each { |b| sink << b.to_i8!.to_f32 }
        when 1
          (part.size // 2).times { |i| sink << fmt.decode(Int16, part[i * 2, 2]).to_f32 }
        when 6
          (part.size // 2).times { |i| sink << fmt.decode(UInt16, part[i * 2, 2]).to_f32 }
        when 12
          (part.size // 2).times { |i| sink << Density.half_to_f32(fmt.decode(UInt16, part[i * 2, 2])) }
        else
          (part.size // 4).times { |i| sink << fmt.decode(Float32, part[i * 4, 4]) }
        end
      end

      # Reorders voxels stored (column, row, section) along axes (c, r, s) into
      # X-fastest, then Y, then Z order. Returns the data and the extent in X, Y, Z.
      private def permute(v : Array(Float32), dims : {Int32, Int32, Int32}, order : Array(Int32)) : {Array(Float32), {Int32, Int32, Int32}}
        ext = StaticArray(Int32, 3).new(0)
        3.times { |c| ext[order[c] - 1] = dims[c] }
        extent = {ext[0], ext[1], ext[2]}
        return {v, extent} if order == [1, 2, 3]
        out = Array(Float32).new(v.size, 0_f32)
        # stride of the output index for each stored axis
        out_stride = {1_i64, ext[0].to_i64, ext[0].to_i64 * ext[1]}
        s_col = out_stride[order[0] - 1]
        s_row = out_stride[order[1] - 1]
        s_sec = out_stride[order[2] - 1]
        idx = 0
        dims[2].times do |s|
          dims[1].times do |r|
            base = s * s_sec + r * s_row
            dims[0].times do |c|
              out[base + c * s_col] = v[idx]
              idx += 1
            end
          end
        end
        {out, extent}
      end
    end

    # :nodoc:
    module Writer
      def self.write(map : Map, io : ::IO) : Nil
        le = IO::ByteFormat::LittleEndian
        head = Bytes.new(HEADER_SIZE)
        put_i = ->(word : Int32, v : Int32) { le.encode(v, head[word * 4, 4]) }
        put_f = ->(word : Int32, v : Float32) { le.encode(v, head[word * 4, 4]) }
        put_i.call(0, map.extent[0])
        put_i.call(1, map.extent[1])
        put_i.call(2, map.extent[2])
        put_i.call(3, 2)
        put_i.call(4, map.start[0])
        put_i.call(5, map.start[1])
        put_i.call(6, map.start[2])
        put_i.call(7, map.sampling[0])
        put_i.call(8, map.sampling[1])
        put_i.call(9, map.sampling[2])
        c = map.cell
        {c.a, c.b, c.c, c.alpha, c.beta, c.gamma}.each_with_index { |v, i| put_f.call(10 + i, v.to_f32) }
        put_i.call(16, 1)
        put_i.call(17, 2)
        put_i.call(18, 3)
        s = map.stats
        put_f.call(19, s.min.to_f32)
        put_f.call(20, s.max.to_f32)
        put_f.call(21, s.mean.to_f32)
        put_i.call(22, map.space_group_number)
        put_i.call(23, map.extended_header.size)
        put_f.call(49, map.origin.x.to_f32)
        put_f.call(50, map.origin.y.to_f32)
        put_f.call(51, map.origin.z.to_f32)
        head[208, 4].copy_from("MAP ".to_slice)
        head[212] = 0x44_u8
        head[213] = 0x44_u8
        put_f.call(54, s.rms.to_f32)
        labels = map.labels.first(10)
        put_i.call(55, labels.size)
        labels.each_with_index do |l, i|
          text = l.byte_slice(0, 80).ljust(80)
          head[224 + i * 80, 80].copy_from(text.to_slice)
        end
        io.write(head)
        io.write(map.extended_header)
        buf = Bytes.new(4)
        map.data.each do |v|
          le.encode(v, buf)
          io.write(buf)
        end
      end
    end

    # The 16-bit IEEE half-precision value *h* as a `Float32`.
    def self.half_to_f32(h : UInt16) : Float32
      sign = (h >> 15) & 1
      exp = ((h >> 10) & 0x1f).to_i
      frac = (h & 0x3ff).to_i
      v = if exp == 0
            frac * 2.0 ** -24
          elsif exp == 31
            frac == 0 ? Float64::INFINITY : Float64::NAN
          else
            (1.0 + frac / 1024.0) * 2.0 ** (exp - 15)
          end
      (sign == 1 ? -v : v).to_f32
    end
  end
end
