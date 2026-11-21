# Packed-sequence memory, access-cost, and view-allocation benchmark. See
# bench/README.md.
#
#     crystal build --release bench/packed.cr -o bin/bench_packed
#     bin/bench_packed string|packed2|packed4|file|views MBP
#
# `string`, `packed2`, `packed4`, and `file` hold one synthetic chromosome of
# MBP million residues in a `String`, a two-bit or four-bit `PackedSequence`,
# or a `FileSequence` over a FASTA file in bench/data/, and measure memory
# and access time. Run each in its own process: peak RSS covers the process.
# `views` measures the heap allocated by making views.
require "./support"

# A deterministic chromosome-like sequence, produced a chunk at a time so no
# mode needs it as one String to be built: unique sequence (upper-case ACGT,
# a rare R or Y), repeats (lower-case ACGT), and gaps (runs of N), in segments
# of 200 to 20,000 residues, with a 10,000-residue gap first.
class Chromosome
  def initialize(@length : Int64, seed : UInt64 = 7_u64)
    @rng = Bench::XorShift.new(seed)
    @remaining = 10_000_i64
    @kind = 2
  end

  # Yields the chromosome in chunks of at most *size* bytes (one reused buffer).
  def each_chunk(size : Int32 = 1_048_576, & : Bytes ->) : Nil
    buffer = Bytes.new(size)
    left = @length
    while left > 0
      count = Math.min(size.to_i64, left).to_i32
      fill(buffer[0, count])
      yield buffer[0, count]
      left -= count
    end
  end

  private def fill(chunk : Bytes) : Nil
    position = 0
    while position < chunk.size
      if @remaining == 0
        @remaining = 200_i64 + (@rng.next_u64 % 19_800).to_i64
        pick = @rng.next_u64 % 100
        @kind = pick < 70 ? 0 : (pick < 95 ? 1 : 2)
        @remaining *= 2 if @kind == 2
      end
      take = Math.min(@remaining, (chunk.size - position).to_i64).to_i32
      take.times do |i|
        random = @rng.next_u64
        chunk[position + i] = case @kind
                              when 0 then random % 100_000 == 0 ? "RY".byte_at((random >> 20) & 1) : "ACGT".byte_at((random >> 33) & 3)
                              when 1 then "acgt".byte_at((random >> 33) & 3)
                              else        'N'.ord.to_u8
                              end
      end
      position += take
      @remaining -= take
    end
  end
end

def megabytes(bytes : Number) : Float64
  (bytes / (1024.0 * 1024.0)).round(1)
end

# FNV-1a over every residue, so that modes can be compared for equality.
def checksum(residues : Bio::Residues) : UInt64
  hash = 14695981039346656037_u64
  residues.each_chunk { |chunk| chunk.each { |byte| hash = (hash ^ byte) &* 1099511628211_u64 } }
  hash
end

def checksum(text : String) : UInt64
  hash = 14695981039346656037_u64
  text.to_slice.each { |byte| hash = (hash ^ byte) &* 1099511628211_u64 }
  hash
end

def report(mode : String, length : Int64, baseline : Int64) : Nil
  puts "implementation: bio-crystal #{Bio::VERSION} (#{Bench::GIT_REVISION})"
  puts "crystal:        #{Crystal::VERSION} LLVM #{Crystal::LLVM_VERSION}, release=#{{{ flag?(:release) }}}"
  puts "platform:       #{{{ flag?(:darwin) ? "darwin" : flag?(:linux) ? "linux" : "other" }}} #{{{ flag?(:x86_64) ? "x86_64" : flag?(:aarch64) ? "aarch64" : "other" }}}"
  puts "mode:           #{mode}, #{length} residues"
  puts "RSS at start:   #{megabytes(baseline)} MiB"
end

def time_ns(count : Int32, & : ->) : Float64
  elapsed = Time.measure { yield }
  elapsed.total_nanoseconds / count
end

def access_times(length : Int64, label : String, read_byte : Int64 -> UInt8, slice : Int64 -> Int32) : Nil
  rng = Bench::XorShift.new(99_u64)
  positions = Array.new(1_000_000) { (rng.next_u64 % length.to_u64).to_i64 }
  sink = 0_u64
  read_byte.call(positions[0]) # warm-up
  per = time_ns(positions.size) { positions.each { |p| sink &+= read_byte.call(p) } }
  puts "random access:  #{per.round(1)} ns per residue (1,000,000 random positions)"
  windows = positions.first(100_000).map { |p| Math.min(p, length - 1_000) }
  per = time_ns(windows.size) { windows.each { |p| sink &+= slice.call(p) } }
  puts "1 kb slice:     #{per.round(0)} ns per slice, to_s included (100,000 random windows)"
  puts "sink:           #{sink}" # keeps the loops from being optimised away
end

mode = ARGV[0]? || abort("usage: bench_packed string|packed2|packed4|file|views MBP")
length = ((ARGV[1]? || abort("usage: bench_packed #{mode} MBP")).to_f * 1_000_000).to_i64
baseline = Bench.peak_rss_bytes

case mode
when "string"
  text = String.build(length.to_i32) { |io| Chromosome.new(length).each_chunk { |chunk| io.write(chunk) } }
  build = nil
  report(mode, length, baseline)
  GC.collect
  puts "sequence:       #{megabytes(text.bytesize)} MiB of residues (String)"
  puts "checksum:       #{checksum(text).to_s(16)}"
  access_times(length, mode, ->(p : Int64) { text.to_unsafe[p] }, ->(p : Int64) { text.byte_slice(p, 1000).bytesize })
when "packed2", "packed4"
  encoding = mode == "packed2" ? Bio::PackedSequence::Encoding::TwoBit : Bio::PackedSequence::Encoding::FourBit
  builder = Bio::PackedSequence::Builder.new(encoding, capacity: length)
  built = Time.measure { Chromosome.new(length).each_chunk { |chunk| builder << chunk } }
  packed = builder.build
  report(mode, length, baseline)
  puts "build:          #{built.total_seconds.round(2)} s (#{(length / built.total_seconds / 1_000_000).round(1)} Mresidues/s), chunks of 1 MiB, no String"
  puts "sequence:       #{megabytes(packed.bytesize)} MiB (#{packed.data.size} data bytes, #{packed.exception_runs} exception runs, #{packed.lowercase_runs} lower-case runs)"
  puts "checksum:       #{checksum(packed).to_s(16)}"
  scan = Time.measure { checksum(packed) }
  puts "full scan:      #{scan.total_seconds.round(2)} s (decode, #{(length / scan.total_seconds / 1_000_000).round(1)} Mresidues/s, with the checksum)"
  access_times(length, mode, ->(p : Int64) { packed.byte_at(p) }, ->(p : Int64) { packed[p, 1000].to_s.bytesize })
when "file"
  path = "bench/data/chromosome-#{length}.fa"
  Dir.mkdir_p("bench/data")
  unless File.exists?(path) && File.size(path) > length
    File.open(path, "wb") do |file|
      file << ">chr synthetic\n"
      pending = IO::Memory.new
      Chromosome.new(length).each_chunk do |chunk|
        pending.write(chunk)
        bytes = pending.to_slice
        whole = bytes.size // 60 * 60
        (0...whole).step(60) { |at| file.write(bytes[at, 60]); file << '\n' }
        rest = bytes[whole, bytes.size - whole].dup
        pending = IO::Memory.new
        pending.write(rest)
      end
      unless pending.empty?
        file.write(pending.to_slice)
        file << '\n'
      end
    end
  end
  sequence = Bio::FileSequence.new(path, offset: 15_i64, size: length, line_bases: 60, line_width: 61)
  report(mode, length, baseline)
  puts "sequence:       0 bytes of residues held; file #{megabytes(File.size(path))} MiB, read on demand"
  puts "checksum:       #{checksum(sequence).to_s(16)}"
  access_times(length, mode, ->(p : Int64) { sequence.byte_at(p) }, ->(p : Int64) { sequence[p, 1000].to_s.bytesize })
when "views"
  packed = Bio::PackedSequence.new(String.new(Math.min(length, 100_000_000_i64).to_i32) { |buffer|
    Bytes.new(buffer, Math.min(length, 100_000_000_i64).to_i32).fill('A'.ord.to_u8)
    {Math.min(length, 100_000_000_i64).to_i32, 0}
  })
  report(mode, length, baseline)
  text = packed.to_s
  GC.collect
  iterations = 10_000_000
  sink = 0_i64
  before = GC.stats.total_bytes
  elapsed = Time.measure do
    iterations.times do |i|
      view = packed[i % 1000, 50_000].reverse_complement[7, 20_000].rna[3, 1_000]
      sink += view.size
    end
  end
  allocated = GC.stats.total_bytes - before
  puts "views:          #{iterations} chains of 3 windows/flips each: #{allocated} bytes allocated, #{(elapsed.total_nanoseconds / iterations).round(1)} ns per chain"
  before = GC.stats.total_bytes
  slices = 100_000
  elapsed = Time.measure { slices.times { |i| sink += text.byte_slice(i % 1000, 50_000).bytesize } }
  puts "String copies:  #{slices} byte_slice(…, 50_000): #{GC.stats.total_bytes - before} bytes allocated, #{(elapsed.total_nanoseconds / slices).round(0)} ns each"
  before = GC.stats.total_bytes
  elapsed = Time.measure { slices.times { |i| sink += packed[i % 1000, 50_000].to_s.bytesize } }
  puts "view#to_s:      #{slices} windows of 50_000 materialised: #{GC.stats.total_bytes - before} bytes allocated, #{(elapsed.total_nanoseconds / slices).round(0)} ns each"
  puts "sink:           #{sink}"
else
  abort "unknown mode #{mode}"
end
puts "peak RSS:       #{megabytes(Bench.peak_rss_bytes)} MiB"
