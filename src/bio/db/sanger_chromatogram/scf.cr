require "./chromatogram"

module Bio
  # A chromatogram in the Standard Chromatogram Format (SCF), versions 2
  # and 3, as Staden's `io_lib` defines it.
  #
  # ```
  # scf = Bio::Scf.read("sample.scf")
  # scf.version           # => "3.00"
  # scf.sequence[0, 8]    # => "attaacgt"
  # scf.aqual[0, 3]       # => the probability that each of the first bases is an A
  # scf.comments["NAME"]? # => the sample name, from the comment block
  # ```
  #
  # A 128-byte big-endian header gives the number and size of the trace
  # samples, the number of bases, and where the samples, bases, and comments
  # are. Version 2 files store the four traces interleaved, sample by sample,
  # and each base as a 12-byte record (peak, the four probabilities, the
  # base). Version 3 files store each trace in turn as second-order
  # differences, and the bases as separate arrays of peaks, probabilities,
  # and bases. Version 3 traces are undone with the same 8- or 16-bit
  # wrapping arithmetic the format's C implementation uses. `qualities` is the
  # probability of the called base, or 0 for any base other than `a`, `c`,
  # `g`, and `t`.
  #
  # The comment block is `KEY=value` lines; `#comments` maps each key to its
  # value (a later line wins), and `DYEP` is `#dye_mobility`.
  #
  # Raises `Bio::ParseError` with format `SCF` and a byte offset if the data
  # does not start with `.scf`, if the version is not 1.x, 2.x, or 3.x
  # (version 1 files have the version 2 layout), if the sample size is not 1
  # or 2 bytes, or if a block lies outside the file.
  #
  # ## Differences from BioRuby
  #
  # Any 1.x, 2.x, or 3.x version is read (BioRuby reads only `"2.00"` and
  # `"3.00"` and leaves the fields of any other version unset). One-byte
  # version 2 samples are unsigned (BioRuby reads them signed). A missing
  # `DYEP` comment gives a `nil` dye mobility, not `"Unnown"`.
  class Scf < SangerChromatogram
    FORMAT_NAME = "SCF"

    # The first four bytes of every SCF file.
    MAGIC = ".scf"

    # Size of the header in bytes.
    HEADER_SIZE = 128

    # The number of samples in each trace.
    getter samples : Int32

    # The number of bases.
    getter bases : Int32

    # The bases to clip from the left and from the right as poor quality, as
    # the file records them.
    getter bases_left_clip : Int32
    getter bases_right_clip : Int32

    # The size of each trace sample: 1 or 2 bytes.
    getter sample_size : Int32

    # The code set of the bases (0 for the default, `A`, `C`, `G`, `T`).
    getter code_set : Int32

    # The probability, at each base, that the base is an A, C, G, or T.
    getter aqual : Slice(Int32)
    getter cqual : Slice(Int32)
    getter gqual : Slice(Int32)
    getter tqual : Slice(Int32)

    # The `KEY=value` lines of the comment block.
    getter comments : Hash(String, String)

    # Reads the chromatogram in *data*, the bytes of an SCF file.
    def initialize(data : Bytes)
      file = Data.new(data, FORMAT_NAME)
      magic = String.new(file.slice(0, 4, "the SCF magic"))
      raise file.error("Not an SCF file: expected #{MAGIC.inspect}, found #{magic.inspect}", 0) unless magic == MAGIC
      file.slice(0, HEADER_SIZE, "the header")
      @samples = Scf.count(file, 4, "sample count")
      sample_offset = file.uint32(8, "the header").to_i64
      @bases = Scf.count(file, 12, "base count")
      @bases_left_clip = file.uint32(16, "the header").to_i32!
      @bases_right_clip = file.uint32(20, "the header").to_i32!
      bases_offset = file.uint32(24, "the header").to_i64
      comment_size = file.uint32(28, "the header").to_i64
      comments_offset = file.uint32(32, "the header").to_i64
      version = String.new(file.slice(36, 4, "the header"))
      @sample_size = file.uint32(40, "the header").to_i32!
      @code_set = file.uint32(44, "the header").to_i32!
      major = version[0]?
      unless {'1', '2', '3'}.includes?(major) && version[1]? == '.'
        raise file.error("Unsupported SCF version #{version.inspect}", 36)
      end
      raise file.error("Sample size must be 1 or 2 bytes, not #{@sample_size}", 40) unless {1, 2}.includes?(@sample_size)

      if major == '3'
        traces = (0...4).map do |i|
          Scf.v3_trace(file, sample_offset + i.to_i64 * @samples * @sample_size, @samples, @sample_size, "ACGT"[i])
        end
        peaks = Array.new(@bases) { |i| file.int32(bases_offset + 4_i64 * i, "the peak indices") }
        quals = (0...4).map do |i|
          probabilities = file.slice(bases_offset + 4_i64 * @bases + i.to_i64 * @bases, @bases, "the base probabilities")
          probabilities.map(&.to_i32).to_a
        end
        sequence = String.new(file.slice(bases_offset + 8_i64 * @bases, @bases, "the bases")).downcase
      else
        block = file.slice(sample_offset, 4_i64 * @samples * @sample_size, "the samples")
        traces = (0...4).map do |base|
          Array.new(@samples) do |i|
            at = (i * 4 + base) * @sample_size
            @sample_size == 2 ? IO::ByteFormat::BigEndian.decode(UInt16, block[at, 2]).to_i32 : block[at].to_i32
          end
        end
        records = file.slice(bases_offset, 12_i64 * @bases, "the bases")
        peaks = Array.new(@bases) { |i| IO::ByteFormat::BigEndian.decode(Int32, records[12 * i, 4]) }
        quals = (0...4).map { |base| Array.new(@bases) { |i| records[12 * i + 4 + base].to_i32 } }
        sequence = String.new(Bytes.new(@bases) { |i| records[12 * i + 8] }).downcase
      end
      @aqual, @cqual, @gqual, @tqual = quals.map { |values| Bio.read_only(values) }
      qualities = sequence.each_char.with_index.map do |base, i|
        index = "acgt".index(base)
        index ? quals[index][i] : 0
      end.to_a
      @comments = Scf.comments(file.slice(comments_offset, comment_size, "the comments"))
      super(MAGIC, version, sequence, qualities, peaks, traces[0], traces[1], traces[2], traces[3], @comments["DYEP"]?)
    end

    # Reads the chromatogram from the rest of *io*.
    def self.new(io : IO) : self
      new(io.getb_to_end)
    end

    # Reads the SCF file at *path*.
    def self.read(path : Path | String) : self
      new(File.open(path, "rb", &.getb_to_end))
    end

    def format_name : String
      FORMAT_NAME
    end

    # Returns `true` if *head*, the first bytes of an input, is SCF.
    def self.detect?(head : Bytes) : Bool
      head.size >= 4 && head[0, 4] == MAGIC.to_slice
    end

    protected def complement_fields : Nil
      super
      @aqual, @tqual = SangerChromatogram.reversed(@tqual), SangerChromatogram.reversed(@aqual)
      @cqual, @gqual = SangerChromatogram.reversed(@gqual), SangerChromatogram.reversed(@cqual)
    end

    # :nodoc:
    def self.count(file : Data, offset : Int32, what : String) : Int32
      value = file.uint32(offset, "the header")
      raise file.error("The #{what} #{value} is too large", offset) if value > Int32::MAX
      value.to_i32
    end

    # :nodoc:
    #
    # One version 3 trace: *samples* second-order differences of
    # *sample_size* bytes at *offset*, summed twice with wrapping.
    def self.v3_trace(file : Data, offset : Int64, samples : Int32, sample_size : Int32, base : Char) : Array(Int32)
      block = file.slice(offset, samples.to_i64 * sample_size, "the #{base} trace")
      if sample_size == 2
        deltas = Array.new(samples) { |i| IO::ByteFormat::BigEndian.decode(UInt16, block[2 * i, 2]) }
        undelta(deltas).map(&.to_i32)
      else
        undelta(block.to_a).map(&.to_i32)
      end
    end

    private def self.undelta(values : Array(T)) : Array(T) forall T
      2.times do
        previous = T.zero
        values.map! { |value| previous = value &+ previous }
      end
      values
    end

    # :nodoc:
    def self.comments(block : Bytes) : Hash(String, String)
      text = String.new(block).delete('\0')
      text.each_line.compact_map { |line| line.match(/(\w+)=(.*)/) }.to_h { |match| {match[1], match[2]} }
    end
  end
end
