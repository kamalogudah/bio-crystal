# FASTA throughput and peak-memory benchmark. See bench/README.md.
#
#     crystal build --release bench/fasta.cr -o bin/bench_fasta
#     bin/bench_fasta generate OUT.fa RECORDS [MIN_LENGTH MAX_LENGTH SEED]
#     bin/bench_fasta read|transform IN.fa [ITERATIONS]
#
# `generate` writes a deterministic synthetic corpus (the same bytes on every
# platform for the same arguments). `read` parses every record; `transform`
# parses, upper-cases, and writes FASTA to the null device. Each run does one
# untimed warm-up pass, then ITERATIONS timed passes, and prints a report.
# Run each mode in its own process: peak RSS covers the whole process.
require "digest/sha256"
require "../src/bio-crystal"

GIT_REVISION = {{ `git describe --always --dirty 2>/dev/null || echo unknown`.chomp.stringify }}

# xorshift64*, fixed here so the corpus does not depend on stdlib PRNG changes.
struct XorShift
  def initialize(@state : UInt64)
  end

  def next_u64 : UInt64
    @state ^= @state >> 12
    @state ^= @state << 25
    @state ^= @state >> 27
    @state &* 0x2545F4914F6CDD1D_u64
  end

  def range(min : Int32, max : Int32) : Int32
    min + (next_u64 % (max - min + 1).to_u64).to_i32
  end
end

def generate(path : String, records : Int32, min_length : Int32, max_length : Int32, seed : UInt64) : Nil
  rng = XorShift.new(seed)
  alphabet = "ACGTACGTACGTACGN".to_slice
  File.open(path, "wb") do |file|
    writer = Bio::Fasta::Writer.new(file, 60)
    records.times do |index|
      length = rng.range(min_length, max_length)
      residues = String.new(length) do |buffer|
        length.times { |offset| buffer[offset] = alphabet[rng.next_u64 >> 60] }
        {length, length}
      end
      writer << Bio::Sequence.new(residues.downcase, entry_id: "seq#{index}", definition: "seq#{index} synthetic length=#{length}")
    end
  end
end

def peak_rss_bytes : Int64
  LibC.getrusage(LibC::RUSAGE_SELF, out usage)
  {% if flag?(:darwin) %}
    usage.ru_maxrss.to_i64
  {% else %}
    usage.ru_maxrss.to_i64 * 1024
  {% end %}
end

def pass(path : String, mode : String) : {Int64, Int64}
  records = 0_i64
  residues = 0_i64
  File.open(path, "rb") do |input|
    case mode
    when "read"
      Bio::Fasta::Reader.new(input).each do |record|
        records += 1
        residues += record.size
      end
    when "transform"
      File.open(File::NULL, "wb") do |sink|
        writer = Bio::Fasta::Writer.new(sink)
        Bio::Fasta::Reader.new(input).each do |record|
          records += 1
          residues += record.size
          writer << record.upcase
        end
      end
    else
      abort "unknown mode #{mode}"
    end
  end
  {records, residues}
end

def run(mode : String, path : String, iterations : Int32) : Nil
  size = File.size(path)
  checksum = Digest::SHA256.new.file(path).final.hexstring
  records, residues = pass(path, mode) # warm-up, untimed
  times = Array.new(iterations) do
    Time.measure { pass(path, mode) }.total_seconds
  end
  median = times.sort[times.size // 2]
  mib = size / (1024.0 * 1024.0)

  puts "implementation: bio-crystal #{Bio::VERSION} (#{GIT_REVISION})"
  puts "crystal:        #{Crystal::VERSION} LLVM #{Crystal::LLVM_VERSION}, release=#{{{ flag?(:release) }}}"
  puts "platform:       #{{{ flag?(:darwin) ? "darwin" : flag?(:linux) ? "linux" : "other" }}} #{{{ flag?(:x86_64) ? "x86_64" : flag?(:aarch64) ? "aarch64" : "other" }}}"
  puts "mode:           #{mode} (Reader default buffer, Writer width #{Bio::Fasta::Writer::DEFAULT_WIDTH})"
  puts "input:          #{File.basename(path)} #{size} bytes, sha256 #{checksum}"
  puts "records:        #{records}, residues #{residues}"
  puts "timing:         1 warm-up + #{iterations} timed passes; median #{median.round(4)} s, min #{times.min.round(4)} s"
  puts "throughput:     #{(records / median).round.to_i64} records/s, #{(mib / median).round(1)} MiB/s"
  puts "peak RSS:       #{(peak_rss_bytes / (1024.0 * 1024.0)).round(1)} MiB"
end

case ARGV[0]?
when "generate"
  abort "usage: generate OUT RECORDS [MIN MAX SEED]" unless ARGV.size >= 3
  generate(ARGV[1], ARGV[2].to_i, ARGV[3]?.try(&.to_i) || 100, ARGV[4]?.try(&.to_i) || 2_000,
    ARGV[5]?.try(&.to_u64) || 42_u64)
when "read", "transform"
  abort "usage: #{ARGV[0]} IN [ITERATIONS]" unless ARGV.size >= 2
  run(ARGV[0], ARGV[1], ARGV[2]?.try(&.to_i) || 5)
else
  abort "usage: bench_fasta generate|read|transform ..."
end
