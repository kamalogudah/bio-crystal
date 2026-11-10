require "../spec_helper"

# spec/fixtures/spidey/spidey.txt is an original report in the Spidey 1.40
# layout (see LICENSES/provenance.md); BioRuby 2.0.6's Bio::Spidey::Report
# reads the same exons, flanks, and coordinates from it. BioRuby has no
# Spidey tests or data, and Spidey is no longer distributed.

describe Bio::Spidey::Report do
  reports = Bio::Spidey::Report.open(fixture_path("spidey", "spidey.txt"))
  report = reports.first
  hit = report.hits.first

  it "reads one report per --SPIDEY run" do
    reports.size.should eq(2)
    report.version.should eq("--SPIDEY version 1.40--")
    {report.num_hits, report.query_id, report.query_def, report.query_len}.should eq({1, "lcl|mrna1", "lcl|mrna1 invented mRNA", 100})
  end

  it "reads the summary" do
    {hit.target_id, hit.target_def, hit.target_len}.should eq({"lcl|genome1", "lcl|genome1 invented genomic sequence", 600})
    {hit.strand, hit.complement?, hit.number_of_exons, hit.number_of_splice_sites}.should eq({"plus", false, 2, 2})
    {hit.percent_identity, hit.mrna_coverage, hit.missing_mrna_ends}.should eq({98.0, 100.0, "neither"})
  end

  it "reads each exon's statistics and alignment" do
    first, second = hit.exons
    {first.hit_from, first.hit_to, first.query_from, first.query_to}.should eq({101, 140, 1, 40})
    {first.percent_identity, first.mismatches, first.gaps, first.splice_donor, first.splice_acceptor}
      .should eq({100.0, 0, 0, true, false})
    first.hseq.should eq("TATTGCATCAGTCTTGGGTCCCCCTTTAGTTTGATGCACC")
    first.qseq.should eq(first.hseq)
    first.midline.should eq("|" * 40)
    first.aaseqline.strip.should start_with("Y  C  I  S")
    second.hseq.should eq("TCTGCGATCAGTGACTGCCTTCGCTGAATGACCACGTAAGTTAATGTATCCTCTTCGGCT")
    second.qseq.should eq("TCTGCGATCATTGACTGCCTTCGCTGAATGACCACGTAAGTTAATTTATCCTCTTCGGCT")
    second.midline.count(' ').should eq(second.mismatches)
    {second.align_len, second.splice_donor, second.splice_acceptor}.should eq({60, false, true})
    second.genomic.span.should eq(Bio::Span.new(300, 360))
  end

  it "reads the intron bases printed beside each exon" do
    hit.segmentpairs.map(&.kind.to_s).to_a.should eq(%w[Exon Intron Intron Exon])
    after, before = hit.introns
    {after.hit_from, after.hit_to, after.hseq, after.qseq.strip}.should eq({141, nil, "GTATCGAG", ""})
    {before.hit_from, before.hit_to, before.hseq}.should eq({nil, 300, "CGTTGAAG"})
    after.genomic.span.should be_nil
  end

  it "reads a run without an alignment" do
    failed = reports[1]
    {failed.hits.size, failed.all_hits.size, failed.hit.target_id, failed.hit.exons.size}.should eq({0, 1, "lcl|genome2", 0})
  end

  describe "boundaries" do
    summary = "Genomic: g1 genomic, 900 bp\nmRNA: m1 mrna, 60 bp\nStrand: minus Reverse complement\nNumber of exons: 1\n" \
              "Exon 1(-): 400-341 (gen)  1-60 (mRNA)  id 100.0%  mismatches 0  gaps 0  splice site (d  a): 0  0\n"

    it "reads a minus-strand summary without a version line or alignment" do
      reports = Bio::Spidey::Report.parse(summary)
      hit = reports.first.hits.first
      {reports.first.version, hit.strand, hit.complement?, hit.number_of_splice_sites}.should eq({nil, "minus", true, nil})
      exon = hit.exons.first
      {exon.hit_from, exon.hit_to, exon.hseq}.should eq({400, 341, ""})
      exon.genomic.span.should eq(Bio::Span.new(340, 400, strand: Bio::Strand::Reverse))
    end

    it "raises with the line for malformed reports" do
      expect_raises(Bio::ParseError, /Empty Spidey report/) { Bio::Spidey::Report.parse("\n") }
      expect_raises(Bio::ParseError, /without a Genomic: line/) { Bio::Spidey::Report.parse("mRNA: m, 3 bp\n") }
      expect_raises(Bio::ParseError, /without an mRNA: line/) { Bio::Spidey::Report.parse("Genomic: g, 3 bp\n") }
      error = expect_raises(Bio::ParseError, /Invalid exon line/) { Bio::Spidey::Report.parse(summary.sub("id 100.0%", "id x%")) }
      {error.format, error.line_number}.should eq({"Spidey", 5})
      expect_raises(Bio::ParseError, /Number of exons is 2, but 1 exon lines follow/) do
        Bio::Spidey::Report.parse(summary.sub("Number of exons: 1", "Number of exons: 2"))
      end
      expect_raises(Bio::ParseError, /2 exon alignments for 1 exons/) do
        Bio::Spidey::Report.parse(summary + "\nExon 1: x\n\nAC\n||\nAC\n\nExon 2: y\n\nGG\n||\nGG\n")
      end
      expect_raises(Bio::ParseError, /Alignment rows before an exon heading/) { Bio::Spidey::Report.parse(summary + "\nAC\n||\nAC\n") }
      expect_raises(Bio::ParseError, /Alignment block of 2 rows/) { Bio::Spidey::Report.parse(summary + "\nExon 1: x\n\nAC\n||\n") }
    end
  end
end
