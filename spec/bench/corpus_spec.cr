require "../spec_helper"
require "../../bench/support"

# The small corpora are regenerated here and compared with the checksums that
# bench/corpora.sh checks, so a change to a generator or to a writer it uses
# cannot silently change what the benchmarks measure.
private def pinned_sha256(name : String) : String
  path = File.join(__DIR__, "..", "..", "bench", "corpora.sha256")
  line = File.read_lines(path).find(&.ends_with?(" bench/data/#{name}")) || raise "#{name} not pinned"
  line.split.first
end

private def generated(&) : String
  io = IO::Memory.new
  yield io
  io.to_s
end

describe "benchmark corpora" do
  it "regenerates the small FASTA corpus byte for byte" do
    text = generated { |io| Bench.generate_fasta(io, 1000, 100, 2000, 42_u64) }
    Digest::SHA256.hexdigest(text).should eq(pinned_sha256("small.fa"))
  end

  it "regenerates the small FASTQ corpus byte for byte" do
    text = generated { |io| Bench.generate_fastq(io, 5000, 50, 300, 42_u64) }
    Digest::SHA256.hexdigest(text).should eq(pinned_sha256("small.fq"))
  end

  it "regenerates the small GenBank corpus byte for byte" do
    text = generated { |io| Bench.generate_genbank(io, 50, 1000, 20_000, 42_u64) }
    Digest::SHA256.hexdigest(text).should eq(pinned_sha256("small.gb"))
  end

  it "writes GenBank records that read back strictly with consistent features" do
    text = generated { |io| Bench.generate_genbank(io, 5, 1000, 20_000, 7_u64) }
    entries = Bio::FlatFile.open(Bio::GenBank, IO::Memory.new(text), &.to_a)

    entries.size.should eq(5)
    entries.each do |entry|
      entry.seq_len.should eq(entry.length)
      entry.references.size.should eq(2)
      entry.features.first.feature.should eq("source")
      genes = entry.features.select(&.feature.==("gene"))
      cdss = entry.features.select(&.feature.==("CDS"))
      genes.size.should eq(cdss.size)
      genes.zip(cdss) do |gene, cds|
        # Each CDS lies within its gene, and its translation has one residue
        # per codon, less the stop codon.
        gene_span = gene.locations.spans.first
        cds_spans = cds.locations.spans
        cds_spans.min_of(&.start).should eq(gene_span.start)
        cds_spans.max_of(&.stop).should eq(gene_span.stop)
        gene_span.stop.should be <= entry.seq_len
        translation = cds.qualifiers.find!(&.name.==("translation")).value || ""
        translation.size.should eq(cds_spans.sum { |span| span.stop - span.start } // 3 - 1)
      end
    end
  end

  it "keeps every corpus generator argument in bench/corpora.sh pinned" do
    script = File.read(File.join(__DIR__, "..", "..", "bench", "corpora.sh"))
    %w[small.fa large.fa small.fq large.fq small.gb large.gb].each do |name|
      pinned_sha256(name).size.should eq(64)
      corpus, extension = name.split('.')
      script.should contain(%("#{corpus} #{extension} ))
    end
  end
end
