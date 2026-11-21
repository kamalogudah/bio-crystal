require "./chromatogram"

module Bio
  # A chromatogram in the Applied Biosystems ABIF format (`.ab1`, `.abi`),
  # as written by ABI capillary sequencers.
  #
  # ```
  # abif = Bio::Abif.read("sample.ab1")
  # abif.sequence[11, 8] # => "ttggttgg"
  # abif.sample_title    # => the sample name entered on the instrument
  # abif.chemistry       # => "term."
  # abif.data("FWO_")    # => "GATC" (any directory entry, decoded)
  # ```
  #
  # An ABIF file is a directory of typed, numbered entries (`PBAS 1`,
  # `DATA 9`, ...), all big-endian. The called bases come from `PBAS`, the
  # peak positions from `PLOC`, and the qualities from `PCON`, each from
  # entry number 1 (edited by the user) or, if the file has none, number 2
  # (as called). The traces are `DATA` 9 to 12 in the dye order given by
  # `FWO_`. `SMPL 1` is `#sample_title`, `phCH 1` is `#chemistry`, and
  # `PDMF` (2, else 1) is `#dye_mobility`; these and `PCON` are optional.
  #
  # Every entry is listed in `#entries`, and `#entry` and `#data` look one up.
  # `Entry#value` decodes it by its element type as the ABIF specification
  # defines them; user-defined and compressed types are left as bytes.
  #
  # Raises `Bio::ParseError` with format `ABIF` and a byte offset if the data
  # does not start with `ABIF`, if an entry's data lies outside the file or
  # holds fewer bytes than its element count needs, if a required entry is
  # missing, or if `FWO_` is not an order of the four bases.
  #
  # ## Differences from BioRuby
  #
  # `short` and `long` values are signed and `word` values unsigned, as the
  # specification defines them (BioRuby reads all three unsigned); `char`
  # data is a `String`. `#version` is a `String` (`"1.01"`, where BioRuby
  # gives the `Float` `1.01`). `PBAS`, `PLOC`, and `PCON` fall back to entry
  # number 2, and `#data` returns `nil` for a missing entry number as well
  # as a missing name.
  class Abif < SangerChromatogram
    FORMAT_NAME = "ABIF"

    # The first four bytes of every ABIF file.
    MAGIC = "ABIF"

    # The names of the ABIF element types, by type number. Types from 1024
    # are user-defined.
    DATA_TYPES = {1 => "byte", 2 => "char", 3 => "word", 4 => "short", 5 => "long", 6 => "rational",
                  7 => "float", 8 => "double", 9 => "BCD", 10 => "date", 11 => "time", 12 => "thumb",
                  13 => "bool", 14 => "point", 15 => "rect", 16 => "vPoint", 17 => "vRect",
                  18 => "pString", 19 => "cString", 20 => "tag", 128 => "deltaComp", 256 => "LZWComp",
                  384 => "deltaLZW", 1024 => "user"}

    # Size in bytes of each directory entry.
    ENTRY_SIZE = 28

    # A decoded entry value: integers, reals, text, or (for user-defined,
    # compressed, and BCD data) the bytes as stored.
    alias Value = Array(Int32) | Array(Float64) | String | Bytes

    # One directory entry and its data.
    struct Entry
      # The four-character tag name, for example `"PBAS"`.
      getter name : String

      # The tag number that tells entries of the same name apart.
      getter number : Int32

      getter element_type : Int32
      getter element_size : Int32

      # The number of elements.
      getter count : Int32

      getter data_size : Int32

      # Where the data starts in the file, or the data itself for 4 bytes
      # or fewer (see `#data`).
      getter data_offset : Int32

      # The entry's data bytes, as stored.
      getter data : Bytes

      def initialize(@name : String, @number : Int32, @element_type : Int32, @element_size : Int32,
                     @count : Int32, @data_size : Int32, @data_offset : Int32, @data : Bytes)
      end

      # The name of `element_type` (see `DATA_TYPES`), `"user"` for any
      # user-defined type, or `nil` for an unknown one.
      def type_name : String?
        element_type >= 1024 ? "user" : DATA_TYPES[element_type]?
      end

      # The bytes each element of a fixed-size type needs, `nil` for text,
      # BCD, compressed, user-defined, and unknown types.
      def self.fixed_size(element_type : Int32) : Int32?
        case element_type
        when 1, 2, 13         then 1
        when 3, 4             then 2
        when 5, 7, 10, 11, 14 then 4
        when 6, 8, 15, 16, 20 then 8
        when 12               then 10
        when 17               then 16
        else                       nil
        end
      end

      # The data decoded by element type: `byte`, `word`, `short`, `long`,
      # and `bool` as one integer each; `rational`, `date` (year, month,
      # day), `time` (hour, minute, second, hundredths), `thumb`, `point`,
      # `rect`, `vPoint`, `vRect`, and `tag` as their integer fields in turn;
      # `float` and `double` as reals; `char`, `pString`, and `cString` as
      # text; anything else as bytes.
      def value : Value
        case element_type
        when 2         then String.new(@data[0, count.clamp(0, @data.size)])
        when 18        then String.new(@data.size > 0 ? @data[1, Math.min(@data[0].to_i, @data.size - 1)] : @data)
        when 19        then String.new(@data[0, @data.index(0_u8) || @data.size])
        when 7         then Array.new(count) { |i| decode(Float32, i * 4).to_f64 }
        when 8         then Array.new(count) { |i| decode(Float64, i * 8) }
        when 1, 13     then Array.new(count) { |i| @data[i].to_i32 }
        when 3         then Array.new(count) { |i| decode(UInt16, i * 2).to_i32 }
        when 4         then Array.new(count) { |i| decode(Int16, i * 2).to_i32 }
        when 5         then Array.new(count) { |i| decode(Int32, i * 4) }
        when 6, 16, 20 then Array.new(count * 2) { |i| decode(Int32, i * 4) }
        when 17        then Array.new(count * 4) { |i| decode(Int32, i * 4) }
        when 14        then Array.new(count * 2) { |i| decode(Int16, i * 2).to_i32 }
        when 15        then Array.new(count * 4) { |i| decode(Int16, i * 2).to_i32 }
        when 10        then fields(4) { |base| [decode(Int16, base).to_i32, @data[base + 2].to_i32, @data[base + 3].to_i32] }
        when 11        then fields(4) { |base| (0...4).map { |j| @data[base + j].to_i32 } }
        when 12        then fields(10) { |base| [decode(Int32, base), decode(Int32, base + 4), @data[base + 8].to_i32, @data[base + 9].to_i32] }
        else                @data
        end
      end

      # The data as integers: `byte`, `char` (signed), `bool`, `word`,
      # `short`, and `long` elements, one each. Raises `ArgumentError` for
      # any other type.
      def ints : Array(Int32)
        case element_type
        when 2 then Array.new(count) { |i| @data[i].to_i8!.to_i32 }
        when 1, 3, 4, 5, 13
          value.as(Array(Int32))
        else
          raise ArgumentError.new("#{name} #{number} is #{type_name || element_type}, not integer data")
        end
      end

      private def decode(type : T.class, offset : Int32) : T forall T
        IO::ByteFormat::BigEndian.decode(type, @data[offset, sizeof(T)])
      end

      private def fields(size : Int32, & : Int32 -> Array(Int32)) : Array(Int32)
        (0...count).flat_map { |i| yield i * size }
      end
    end

    # The sample name (`SMPL 1`), if the file has one.
    getter sample_title : String?

    # The sequencing chemistry (`phCH 1`), for example `"term."` for dye
    # terminators, if the file has it.
    getter chemistry : String?

    # Every directory entry, in directory order.
    getter entries : Slice(Entry)

    @index : Hash({String, Int32}, Entry)

    # Reads the chromatogram in *data*, the bytes of an ABIF file.
    def initialize(data : Bytes)
      file = Data.new(data, FORMAT_NAME)
      magic = String.new(file.slice(0, 4, "the ABIF magic"))
      raise file.error("Not an ABIF file: expected #{MAGIC.inspect}, found #{magic.inspect}", 0) unless magic == MAGIC
      raw_version = file.uint16(4, "the version")
      version = "#{raw_version // 100}.#{(raw_version % 100).to_s.rjust(2, '0')}"
      entries = Abif.read_directory(file)
      index = {} of {String, Int32} => Entry
      entries.each { |entry| index[{entry.name, entry.number}] ||= entry }
      @entries = Bio.read_only(entries)
      @index = index

      sequence = Abif.text(Abif.required(index, "PBAS", 1, 2), file).downcase
      peaks = Abif.required(index, "PLOC", 1, 2).ints
      qualities = (index[{"PCON", 1}]? || index[{"PCON", 2}]?).try(&.data.map(&.to_i32).to_a) || [] of Int32
      fwo = Abif.required(index, "FWO_", 1)
      order = Abif.text(fwo, file).downcase
      unless order.size == 4 && order.chars.sort == ['a', 'c', 'g', 't']
        raise file.error("FWO_ must name each of the bases A, C, G, and T once, found #{order.inspect}", Abif.data_position(fwo))
      end
      traces = order.chars.zip((9..12).map { |number| Abif.required(index, "DATA", number).ints }).to_h
      @sample_title = index[{"SMPL", 1}]?.try { |entry| Abif.text(entry, file) }
      @chemistry = index[{"phCH", 1}]?.try { |entry| Abif.text(entry, file) }
      dye = (index[{"PDMF", 2}]? || index[{"PDMF", 1}]?).try { |entry| Abif.text(entry, file) }
      super(MAGIC, version, sequence, qualities, peaks, traces['a'], traces['c'], traces['g'], traces['t'], dye)
    end

    # Reads the chromatogram from the rest of *io*.
    def self.new(io : IO) : self
      new(io.getb_to_end)
    end

    # Reads the ABIF file at *path*.
    def self.read(path : Path | String) : self
      new(File.open(path, "rb", &.getb_to_end))
    end

    def format_name : String
      FORMAT_NAME
    end

    # Returns `true` if *head*, the first bytes of an input, is ABIF.
    def self.detect?(head : Bytes) : Bool
      head.size >= 4 && head[0, 4] == MAGIC.to_slice
    end

    # The entry *name* with *number*, or `nil`.
    def entry(name : String, number : Int32 = 1) : Entry?
      @index[{name, number}]?
    end

    # The decoded value of entry *name* with *number* (see `Entry#value`),
    # or `nil` if there is no such entry.
    def data(name : String, number : Int32 = 1) : Value?
      entry(name, number).try(&.value)
    end

    # :nodoc:
    def self.read_directory(file : Data) : Array(Entry)
      element_size = file.uint16(16, "the directory header").to_i32
      count = file.int32(18, "the directory header")
      offset = file.int32(26, "the directory header").to_i64
      raise file.error("Directory entries are #{element_size} bytes; at least #{ENTRY_SIZE} expected", 16) if element_size < ENTRY_SIZE
      raise file.error("Negative directory entry count #{count}", 18) if count < 0
      file.slice(offset, count.to_i64 * element_size, "the directory of #{count} entries")
      Array.new(count) do |i|
        at = offset + i.to_i64 * element_size
        name = String.new(file.slice(at, 4, "directory entry #{i}"))
        number = file.int32(at + 4, "directory entry #{name}")
        element_type = file.uint16(at + 8, "directory entry #{name}").to_i32
        size = file.int16(at + 10, "directory entry #{name}").to_i32
        elements = file.int32(at + 12, "directory entry #{name}")
        data_size = file.int32(at + 16, "directory entry #{name}")
        data_offset = file.int32(at + 20, "directory entry #{name}")
        what = "the data of #{name} #{number}"
        raise file.error("Negative element count or data size in #{name} #{number}", at + 12) if elements < 0 || data_size < 0
        bytes = data_size <= 4 ? file.slice(at + 20, data_size, what) : file.slice(data_offset, data_size, what)
        if (fixed = Entry.fixed_size(element_type)) && fixed.to_i64 * elements > data_size
          raise file.error("#{name} #{number} declares #{elements} elements of #{fixed} bytes but holds #{data_size} bytes",
            data_size <= 4 ? at + 20 : data_offset)
        end
        Entry.new(name, number, element_type, size, elements, data_size, data_offset, bytes)
      end
    end

    # :nodoc:
    def self.required(index : Hash({String, Int32}, Entry), name : String, *numbers : Int32) : Entry
      numbers.each { |number| index[{name, number}]?.try { |found| return found } }
      raise ParseError.new("Missing required entry #{name} #{numbers.join(" or ")}", format: FORMAT_NAME)
    end

    # :nodoc:
    def self.text(entry : Entry, file : Data) : String
      value = entry.value
      return value if value.is_a?(String)
      raise file.error("#{entry.name} #{entry.number} is #{entry.type_name || entry.element_type}, not text",
        data_position(entry))
    end

    # :nodoc:
    #
    # Where *entry*'s data is in the file. Data of 4 bytes or fewer is in
    # the directory entry, whose position is not kept, so it is reported as 0.
    def self.data_position(entry : Entry) : Int32
      entry.data_size <= 4 ? 0 : entry.data_offset
    end
  end
end
