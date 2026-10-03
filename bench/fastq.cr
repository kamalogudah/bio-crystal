# FASTQ throughput and peak-memory benchmark. See bench/README.md.
#
#     crystal build --release bench/fastq.cr -o bin/bench_fastq
#     bin/bench_fastq generate OUT.fq RECORDS [MIN_LENGTH MAX_LENGTH SEED]
#     bin/bench_fastq read|flatfile|transform IN.fq [ITERATIONS]
#
# `generate` writes a deterministic synthetic Sanger corpus (the same bytes on
# every platform for the same arguments). `read` parses every record with
# `Bio::Fastq::Reader`; `flatfile` reads `Bio::Fastq` entries through
# `Bio::FlatFile` and converts each with `#to_biosequence`; `transform` parses,
# masks residues below Phred 20, and writes Illumina 1.3+ FASTQ to the null
# device. Each run does one untimed warm-up pass, then ITERATIONS timed passes,
# and prints a report. Run each mode in its own process: peak RSS covers the
# whole process.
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
    writer = Bio::Fastq::Writer.new(file, encoding: :sanger)
    records.times do |index|
      length = rng.range(min_length, max_length)
      residues = String.new(length) do |buffer|
        length.times { |offset| buffer[offset] = alphabet[rng.next_u64 >> 60] }
        {length, length}
      end
      # Scores 2 to 41, falling towards the end of the read as in real runs.
      scores = Array.new(length) do |offset|
        Math.max(2, 41 - (offset * 20 // length) - (rng.next_u64 >> 60).to_i32)
      end
      writer << Bio::Sequence.new(residues, entry_id: "read#{index}", definition: "read#{index} synthetic length=#{length}",
        quality_scores: scores, quality_score_type: :phred)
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
      Bio::Fastq::Reader.new(input, encoding: :sanger).each do |record|
        records += 1
        residues += record.size
      end
    when "flatfile"
      Bio::Fastq.open(input, encoding: :sanger) do |file|
        file.each do |entry|
          records += 1
          residues += entry.to_biosequence.size
        end
      end
    when "transform"
      File.open(File::NULL, "wb") do |sink|
        writer = Bio::Fastq::Writer.new(sink, encoding: :illumina13)
        Bio::Fastq::Reader.new(input, encoding: :sanger).each do |record|
          records += 1
          residues += record.size
          writer << record.mask_with_quality_score(20, 'N')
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
  puts "mode:           #{mode} (Sanger input, default buffers, unwrapped output)"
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
when "read", "flatfile", "transform"
  abort "usage: #{ARGV[0]} IN [ITERATIONS]" unless ARGV.size >= 2
  run(ARGV[0], ARGV[1], ARGV[2]?.try(&.to_i) || 5)
else
  abort "usage: bench_fastq generate|read|flatfile|transform ..."
end
