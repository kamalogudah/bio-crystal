require "../spec_helper"

describe Bio::FeatureGC do
  chrom = "aagcgcttatgcatgcaaaa" # 20 bases

  it "counts GC, AT, and other bases of a span" do
    stats = Bio::FeatureGC.of(chrom, Bio::Span.new(2, 8)) # gcgctt
    stats.length.should eq(6)
    stats.gc.should eq(4)
    stats.at.should eq(2)
    stats.other.should eq(0)
    stats.gc_fraction.should eq(4.0 / 6)
    stats.gc_percent.not_nil!.should be_close(66.666, 0.01)
  end

  it "ignores case and counts N, IUPAC codes, and gaps as other" do
    stats = Bio::FeatureGC.of("GcAtUnRy-", Bio::Span.new(0, 9))
    {stats.length, stats.gc, stats.at, stats.other}.should eq({9, 2, 3, 4})
    stats.gc_fraction.should eq(0.4)
  end

  it "has no fraction when nothing is countable" do
    Bio::FeatureGC.of("nnnn", Bio::Span.new(0, 4)).gc_fraction.should be_nil
    empty = Bio::FeatureGC.of(chrom, Bio::Span.new(5, 5))
    empty.length.should eq(0)
    empty.gc_fraction.should be_nil
    empty.gc_percent.should be_nil
    Bio::FeatureGC::Stats.empty.length.should eq(0)
  end

  it "counts spliced locations and features in biological order" do
    joined = Bio::FeatureGC.of(chrom, Bio::Feature.new("CDS", "join(1..4,9..12)"))
    joined.length.should eq(8)
    joined.gc.should eq(4) # "aagc" and "atgc" have two G/C each
  end

  it "counts a complement location like its forward strand" do
    forward = Bio::FeatureGC.of(chrom, Bio::Feature.new("gene", "3..12"))
    reverse = Bio::FeatureGC.of(chrom, Bio::Feature.new("gene", "complement(3..12)"))
    {reverse.length, reverse.gc, reverse.at}.should eq({forward.length, forward.gc, forward.at})
  end

  it "accepts Locations, Sequence, and several spans, and sums stats" do
    sequence = Bio::Sequence.new(chrom)
    spans = [Bio::Span.new(0, 4), Bio::Span.new(8, 12)]
    both = Bio::FeatureGC.of(sequence, spans)
    parts = Bio::FeatureGC.of(sequence, spans[0]) + Bio::FeatureGC.of(sequence, spans[1])
    {both.length, both.gc, both.at}.should eq({parts.length, parts.gc, parts.at})
    Bio::FeatureGC.of(sequence, Bio::Locations.parse("join(1..4,9..12)")).gc.should eq(both.gc)
  end

  it "raises for a span past the end, or a remote span" do
    expect_raises(IndexError) { Bio::FeatureGC.of(chrom, Bio::Span.new(15, 25)) }
    expect_raises(ArgumentError, /remote/) { Bio::FeatureGC.of(chrom, Bio::Span.new(0, 4, accession: "X1")) }
  end

  it "yields the statistics of every feature of a record" do
    record = Bio::Sequence.new(chrom, features: [Bio::Feature.new("gene", "1..4"), Bio::Feature.new("misc", "1..20")])
    seen = [] of {String, Int64, Int64}
    Bio::FeatureGC.each_feature(record) { |feature, stats| seen << {feature.feature, stats.length, stats.gc} }
    seen.should eq([{"gene", 4, 2}, {"misc", 20, 8}])
  end

  describe "transcripts" do
    # exon 1 is 0...12, the intron 12...22, exon 2 is 22...34; the CDS is 3...31.
    sequence_t = Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Forward,
      [Bio::Span.new(0, 12), Bio::Span.new(22, 34)], cds: Bio::Span.new(3, 31))

    it "reports exons, introns, CDS, UTRs, GC3, and the mRNA" do
      full = "ggatgaaacccg" + "tttttttttt" + "ttaagctagggc" + "aaaa"
      report = Bio::FeatureGC.report(sequence_t, full)
      report.exons.length.should eq(24)
      report.introns.length.should eq(10)
      report.introns.gc.should eq(0)
      report.mrna.length.should eq(24)
      report.mrna.gc.should eq(report.exons.gc)
      report.cds.not_nil!.length.should eq(sequence_t.cds_size)
      report.utr5.not_nil!.length.should eq(3)
      report.utr3.not_nil!.length.should eq(3)
      (report.utr5.not_nil!.length + report.cds.not_nil!.length + report.utr3.not_nil!.length).should eq(report.exons.length)
    end

    it "computes GC3 over third codon positions" do
      tx = Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Forward, [Bio::Span.new(0, 12)], cds: Bio::Span.new(0, 12))
      stats = Bio::FeatureGC.gc3(tx, "atgaaacccgga").not_nil! # atg aaa ccc gga: g a c a
      {stats.length, stats.gc, stats.at}.should eq({4, 2, 2})
      shifted = Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Forward, [Bio::Span.new(0, 12)], cds: Bio::Span.new(0, 12), phase: 1)
      shifted_stats = Bio::FeatureGC.gc3(shifted, "xtgaaacccgga").not_nil! # tg|aaa ccc gga → drops 1 base: gaa acc cgg a → a c g
      shifted_stats.length.should eq(3)
    end

    it "gives nothing for a noncoding transcript" do
      tx = Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Forward, [Bio::Span.new(0, 12)])
      Bio::FeatureGC.gc3(tx, "atgaaacccgga").should be_nil
      report = Bio::FeatureGC.report(tx, "atgaaacccgga")
      report.cds.should be_nil
      report.utr5.should be_nil
      report.gc3.should be_nil
    end

    it "counts reverse-strand parts of a reverse-complemented chromosome the same way" do
      full = "ggatgaaacccg" + "tttttttttt" + "ttaagctagggc" + "aaaa"
      reverse_chrom = Bio::Sequence::NA.new(full).complement.seq
      length = full.size
      reverse_tx = Bio::GeneModel::Transcript.new("r", "c", Bio::Strand::Reverse,
        [Bio::Span.new(length - 34, length - 22), Bio::Span.new(length - 12, length)], cds: Bio::Span.new(length - 31, length - 3))
      a = Bio::FeatureGC.report(sequence_t, full)
      b = Bio::FeatureGC.report(reverse_tx, reverse_chrom)
      {b.exons.gc, b.mrna.gc, b.cds.not_nil!.gc, b.gc3.not_nil!.gc}.should eq({a.exons.gc, a.mrna.gc, a.cds.not_nil!.gc, a.gc3.not_nil!.gc})
    end
  end
end
