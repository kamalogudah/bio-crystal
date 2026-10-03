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
require "./support"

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

case mode = ARGV[0]? || ""
when "generate"
  Bench.generate_command(ARGV[1..], 100, 2_000) { |io, *args| Bench.generate_fasta(io, *args) }
when "read", "transform"
  abort "usage: #{mode} IN [ITERATIONS]" unless ARGV.size >= 2
  Bench.run(ARGV[1], mode, "Reader default buffer, Writer width #{Bio::Fasta::Writer::DEFAULT_WIDTH}",
    ARGV[2]?.try(&.to_i) || 5) { pass(ARGV[1], mode) }
else
  abort "usage: bench_fasta generate|read|transform ..."
end
