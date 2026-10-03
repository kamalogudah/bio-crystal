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
require "./support"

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

case mode = ARGV[0]? || ""
when "generate"
  Bench.generate_command(ARGV[1..], 100, 2_000) { |io, *args| Bench.generate_fastq(io, *args) }
when "read", "flatfile", "transform"
  abort "usage: #{mode} IN [ITERATIONS]" unless ARGV.size >= 2
  Bench.run(ARGV[1], mode, "Sanger input, default buffers, unwrapped output", ARGV[2]?.try(&.to_i) || 5) { pass(ARGV[1], mode) }
else
  abort "usage: bench_fastq generate|read|flatfile|transform ..."
end
