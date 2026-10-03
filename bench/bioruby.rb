# BioRuby baseline for the bio-crystal benchmarks. See bench/README.md.
#
#     bench/baselines.sh ruby FORMAT MODE IN [ITERATIONS]
#
# FORMAT is fasta, fastq, or genbank; the modes do the work of the bio-crystal
# modes of the same name (bench/fasta.cr, fastq.cr, genbank.cr) with BioRuby's
# public API, and print the same report. BioRuby parses entry fields lazily,
# so `read` asks each entry for every field bio-crystal parses eagerly.
# Run each mode in its own process: peak RSS covers the whole process.
require "digest"
require "bio"

def each_entry(klass, path, &block)
  Bio::FlatFile.open(klass, path) do |file|
    # BioRuby yields an empty entry for text after the last `//`; there is none
    # in the corpora, but skip it so the record counts stay comparable.
    file.each { |entry| block.call(entry) unless klass == Bio::GenBank && entry.entry_id.nil? }
  end
end

def fasta_pass(path, mode, sink)
  records = residues = 0
  each_entry(Bio::FastaFormat, path) do |entry|
    records += 1
    residues += entry.length
    next unless mode == "transform"

    sequence = Bio::Sequence.new(Bio::Sequence::Generic.new(entry.seq.upcase))
    sink.write(sequence.output(:fasta, header: entry.definition, width: 70))
  end
  [records, residues]
end

def fastq_pass(path, mode, sink)
  records = residues = 0
  each_entry(Bio::Fastq, path) do |entry|
    records += 1
    case mode
    when "read"
      residues += entry.seq.length
      entry.quality_scores
    when "transform"
      record = entry.to_biosequence
      residues += record.seq.length
      masked = record.mask_with_quality_score(20, "N")
      sink.write(masked.output(:fastq_illumina, title: entry.definition))
    end
  end
  [records, residues]
end

def genbank_pass(path, mode, sink)
  records = residues = 0
  each_entry(Bio::GenBank, path) do |entry|
    records += 1
    case mode
    when "read"
      entry.locus
      entry.definition
      entry.accessions
      entry.versions
      entry.keywords
      entry.organism
      entry.classification
      entry.comment
      entry.references
      entry.features
      residues += entry.seq.length
    when "convert"
      record = entry.to_biosequence
      record.features.each(&:locations)
      residues += record.seq.length
    when "transform"
      record = entry.to_biosequence
      residues += record.seq.length
      sink.write(record.output(:genbank))
    end
  end
  [records, residues]
end

MODES = {
  "fasta" => %w[read transform],
  "fastq" => %w[read transform],
  "genbank" => %w[read convert transform],
}.freeze

OPTIONS = {
  "fasta" => "Bio::FlatFile + Bio::FastaFormat, output width 70",
  "fastq" => "Bio::FlatFile + Bio::Fastq (Sanger), output :fastq_illumina",
  "genbank" => "Bio::FlatFile + Bio::GenBank, output :genbank",
}.freeze

def peak_rss_mib
  status = File.read("/proc/self/status") rescue nil
  kib = status && status[/^VmHWM:\s+(\d+) kB/, 1]
  kib ? format("%.1f MiB", kib.to_i / 1024.0) : "unavailable (no /proc/self/status)"
end

def now
  Process.clock_gettime(Process::CLOCK_MONOTONIC)
end

format_name, mode, path, iterations = ARGV
iterations = (iterations || 5).to_i
unless MODES.fetch(format_name, []).include?(mode) && path
  abort "usage: bioruby.rb fasta|fastq|genbank MODE IN [ITERATIONS]"
end

size = File.size(path)
checksum = Digest::SHA256.file(path).hexdigest
pass = lambda do
  File.open(File::NULL, "wb") { |sink| send(:"#{format_name}_pass", path, mode, sink) }
end
records, residues = pass.call # warm-up, untimed
times = Array.new(iterations) do
  start = now
  pass.call
  now - start
end
median = times.sort[times.size / 2]
mib = size / (1024.0 * 1024.0)

puts "implementation: BioRuby #{Bio::BIORUBY_VERSION_ID}"
puts "ruby:           #{RUBY_DESCRIPTION}"
puts "platform:       #{RUBY_PLATFORM}"
puts "mode:           #{mode} (#{OPTIONS[format_name]})"
puts "input:          #{File.basename(path)} #{size} bytes, sha256 #{checksum}"
puts "records:        #{records}, residues #{residues}"
puts "timing:         1 warm-up + #{iterations} timed passes; median #{median.round(4)} s, min #{times.min.round(4)} s"
puts "throughput:     #{(records / median).round} records/s, #{(mib / median).round(1)} MiB/s"
puts "peak RSS:       #{peak_rss_mib}"
