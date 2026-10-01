# Streams FASTA records from a file or STDIN, keeps those with at least
# MIN_LENGTH residues, upper-cases and reverses them, and writes FASTA to STDOUT.
# A summary goes to STDERR. Malformed input exits with status 1.
#
#     crystal run examples/fasta_transform.cr -- spec/fixtures/fasta/example1.txt 500
#     cat in.fa | crystal run examples/fasta_transform.cr
#
# The output is FASTA again, so it can be piped back into this program.
require "../src/bio-crystal"

min_length = ARGV[1]?.try(&.to_i) || 0
input = ARGV[0]?.try { |path| File.open(path, "rb") } || STDIN
writer = Bio::Fasta::Writer.new(STDOUT, width: 60)
kept = 0

begin
  Bio::Fasta::Reader.new(input).each do |record|
    next if record.size < min_length
    writer << record.upcase.reverse
    kept += 1
  end
rescue error : Bio::ParseError
  STDERR.puts "error: #{error.message}"
  exit 1
ensure
  input.close unless input == STDIN
end

STDOUT.flush
STDERR.puts "wrote #{kept} records"
