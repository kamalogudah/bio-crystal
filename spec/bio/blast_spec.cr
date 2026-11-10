require "../spec_helper"
require "compress/gzip"
require "../../src/bio-crystal/bio/blast/xml"

private def blast_fixture(name : String) : Array(Bio::Blast::Report)
  Bio::Blast.open(fixture_path("blast", name), &.to_a)
end

# Counts the bytes read through it.
private class CountingIO < IO
  getter bytes_read = 0

  def initialize(@io : IO)
  end

  def read(slice : Bytes) : Int32
    count = @io.read(slice)
    @bytes_read += count
    count
  end

  def write(slice : Bytes) : Nil
    raise "read-only"
  end
end

private TABULAR_ROW = "q%d\ts1\t95.00\t100\t5\t0\t1\t100\t201\t300\t1e-50\t180\n"

describe Bio::Blast do
  describe ".detect" do
    it "names each layout from its first bytes" do
      {
        "blastp.txt"              => Bio::Blast::Format::Text,
        "psiblast.txt"            => Bio::Blast::Format::Text,
        "bioruby/b0002.faa.m0"    => Bio::Blast::Format::Text,
        "blastn.tsv"              => Bio::Blast::Format::Tabular,
        "blastn.commented.tsv"    => Bio::Blast::Format::Tabular,
        "psiblast.commented.tsv"  => Bio::Blast::Format::Tabular,
        "bioruby/b0002.faa.m8"    => Bio::Blast::Format::Tabular,
        "blastx.xml"              => Bio::Blast::Format::XML,
        "bioruby/blastp-multi.m7" => Bio::Blast::Format::XML,
      }.each do |name, format|
        bytes = File.read(fixture_path("blast", name)).to_slice
        Bio::Blast.detect(bytes[0, Math.min(bytes.size, 4096)]).should eq(format)
      end
    end

    it "treats empty input as a tabular report without rows" do
      Bio::Blast.detect(Bytes.empty).should eq(Bio::Blast::Format::Tabular)
      Bio::Blast.detect(" \n\n".to_slice).should eq(Bio::Blast::Format::Tabular)
      Bio::Blast.reports("").should be_empty
    end

    it "matches no other input" do
      Bio::Blast.detect(">seq1\nACGT\n".to_slice).should be_nil
      Bio::Blast.detect(%(<?xml version="1.0"?>\n<BlastXML2>\n).to_slice).should be_nil
      Bio::Blast.detect("Blast results\n".to_slice).should be_nil
      error = expect_raises(Bio::FormatDetectionError) { Bio::Blast.reports(">seq1\nACGT\n") }
      error.message.should eq("Unknown BLAST report format (checked BLAST text, WU-BLAST text, BLAST tabular, BLAST XML)")
    end
  end

  describe ".reader, .open, and .reports" do
    it "reads every layout with the reader for it" do
      Bio::Blast.open(fixture_path("blast", "blastp.txt")) { |reader| reader.should be_a(Bio::Blast::TextReader) }
      Bio::Blast.open(fixture_path("blast", "blastp.tsv")) { |reader| reader.should be_a(Bio::Blast::TabularReader) }
      Bio::Blast.open(fixture_path("blast", "blastp.xml")) { |reader| reader.should be_a(Bio::Blast::XMLReader) }
      Bio::Blast.reports(File.read(fixture_path("blast", "blastp.xml"))).size.should eq(3)
    end

    it "uses the format it is given without detecting" do
      reports = Bio::Blast.reports(TABULAR_ROW % 1, format: :tabular)
      reports[0].query_id.should eq("q1")
      expect_raises(Bio::ParseError) { Bio::Blast.reports(">x\n", format: :text) }
    end

    it "decompresses gzip input" do
      gzipped = IO::Memory.new
      Compress::Gzip::Writer.open(gzipped) { |gzip| gzip << File.read(fixture_path("blast", "blastn.txt")) }
      Bio::Blast.reader(gzipped.rewind).to_a.map(&.query_def.try(&.split.first)).should eq(["qchr1", "qmix1", "qorphan2"])
    end

    it "leaves the caller's IO open unless asked" do
      io = IO::Memory.new(TABULAR_ROW % 1)
      reader = Bio::Blast.reader(io)
      reader.to_a.size.should eq(1)
      reader.close
      reader.closed?.should be_true
      io.closed?.should be_false
      reader = Bio::Blast.reader(io.rewind, sync_close: true)
      reader.close
      io.closed?.should be_true
    end

    it "rejects a non-positive max_line_size" do
      expect_raises(ArgumentError) { Bio::Blast.reader(IO::Memory.new(""), max_line_size: 0) }
    end
  end

  describe "streaming" do
    it "returns the first tabular report before reading the whole input" do
      text = (1..30_000).join { |num| TABULAR_ROW % num }
      io = CountingIO.new(IO::Memory.new(text))
      reader = Bio::Blast.reader(io)
      reader.next.as(Bio::Blast::Report).query_id.should eq("q1")
      io.bytes_read.should be <= 2 * Bio::FlatFile::Buffer::CAPACITY
      text.bytesize.should be > 1_000_000
      reader.size.should eq(29_999)
    end

    it "returns the first text report before reading the whole input" do
      text = File.read(fixture_path("blast", "blastp.txt"))
      body = text[text.index!("Query=")...text.index!("  Database: proteins.fa")]
      big = text.sub(body, body * 300)
      io = CountingIO.new(IO::Memory.new(big))
      reader = Bio::Blast.reader(io)
      reader.next.as(Bio::Blast::Report).hits.size.should eq(2)
      io.bytes_read.should be <= 2 * Bio::FlatFile::Buffer::CAPACITY
      big.bytesize.should be > 1_000_000
      reader.size.should eq(899)
    end
  end

  describe "one search in every layout" do
    {"blastp", "blastn", "blastx"}.each do |search|
      it "gives the same queries, hits, coordinates, and scores for #{search}" do
        text = blast_fixture("#{search}.txt")
        xml = blast_fixture("#{search}.xml")
        tabular = blast_fixture("#{search}.fields.commented.tsv")
        [text.size, tabular.size].should eq([xml.size, xml.size])
        xml.each_with_index do |report, index|
          [text[index].query_def, tabular[index].query_def].should eq([report.query_def, report.query_def])
          text[index].query_len.should eq(report.query_len)
          # The qlen column gives the length only for queries with hits.
          tabular[index].query_len.should eq(report.hits.empty? ? nil : report.query_len)
          [text[index].hits.size, tabular[index].hits.size].should eq([report.hits.size, report.hits.size])
          report.hits.each_with_index do |hit, hit_index|
            text_hit = text[index].hits[hit_index]
            tabular_hit = tabular[index].hits[hit_index]
            [text_hit.len, tabular_hit.len].should eq([hit.len, hit.len])
            hit.hsps.each_with_index do |hsp, hsp_index|
              coordinates = {hsp.query_from, hsp.query_to, hsp.hit_from, hsp.hit_to}
              [text_hit.hsps[hsp_index], tabular_hit.hsps[hsp_index]].each do |other|
                {other.query_from, other.query_to, other.hit_from, other.hit_to}.should eq(coordinates)
                {other.score, other.identity, other.gaps}.should eq({hsp.score, hsp.identity, hsp.gaps})
                # Text BLASTN reports print no Positives line.
                other.positive.should eq(hsp.positive) unless other.positive.nil? && search == "blastn"
                other.query_span.should eq(hsp.query_span)
                other.hit_span.should eq(hsp.hit_span)
                other.bit_score.should be_close(hsp.bit_score, 1.0)
              end
              text_hit.hsps[hsp_index].qseq.should eq(hsp.qseq)
              text_hit.hsps[hsp_index].hseq.should eq(hsp.hseq)
              text_hit.hsps[hsp_index].midline.should eq(hsp.midline)
              tabular_hit.hsps[hsp_index].qseq.should eq(hsp.qseq)
            end
          end
        end
      end
    end
  end
end

describe Bio::Blast::Report do
  it "reads the last iteration for hits, statistics, and message" do
    report = blast_fixture("psiblast.txt")[0]
    report.hits.should be(report.iterations.last.hits)
    report.statistics.should eq(report.iterations.last.statistics)
    report.kappa.should eq(0.043)
    hits = [] of String?
    report.each_hit { |hit| hits << hit.hit_id }
    hits.should eq(["INV001", "INV002"])
    count = 0
    report.each_iteration { count += 1 }
    count.should eq(2)
  end

  it "holds read-only lists" do
    report = blast_fixture("blastp.xml")[0]
    report.iterations.read_only?.should be_true
    report.hits.read_only?.should be_true
    report.hits[0].hsps.read_only?.should be_true
  end

  it "needs at least one iteration" do
    expect_raises(ArgumentError, "A report needs at least one iteration") do
      Bio::Blast::Report.new(format: :text, iterations: [] of Bio::Blast::Iteration)
    end
  end
end

describe Bio::Blast::Hit do
  it "reads its single values from the best HSP" do
    hit = blast_fixture("blastp.xml")[2].hits[0]
    hsp = hit.hsps[0]
    {hit.evalue, hit.bit_score, hit.identity, hit.overlap}.should eq({hsp.evalue, hsp.bit_score, hsp.identity, hsp.align_len})
    {hit.query_seq, hit.target_seq, hit.midline}.should eq({hsp.qseq, hsp.hseq, hsp.midline})
    hit.lap_at.should eq({11, 81, 31, 101})
    {hit.target_id, hit.target_def, hit.target_len}.should eq({"INV003", hit.definition, 260})
    hit.percent_identity.should_not(be_nil).should be_close(90.14, 0.01)
  end

  it "has nil single values without HSPs or summary scores" do
    hit = Bio::Blast::Hit.new(num: 1, hit_id: "s1")
    {hit.evalue, hit.bit_score, hit.identity, hit.query_start}.should eq({nil, nil, nil, nil})
    hit.target_id.should eq("s1")
  end
end

describe Bio::Blast::Hsp do
  it "computes percent identity unless the report gives it" do
    hsp = Bio::Blast::Hsp.new(num: 1, bit_score: 1.0, evalue: 1.0, query_from: 1, query_to: 4, hit_from: 1, hit_to: 4,
      identity: 3, align_len: 4)
    hsp.percent_identity.should eq(75.0)
    Bio::Blast::Hsp.new(num: 1, bit_score: 1.0, evalue: 1.0, query_from: 1, query_to: 4, hit_from: 1, hit_to: 4)
      .percent_identity.should be_nil
  end

  it "gives one-residue spans for one-residue alignments" do
    hsp = Bio::Blast::Hsp.new(num: 1, bit_score: 1.0, evalue: 1.0, query_from: 5, query_to: 5, hit_from: 9, hit_to: 9)
    hsp.query_span.should eq(Bio::Span.new(4, 5))
    hsp.hit_span.to_one_based.should eq({9, 9})
  end
end
