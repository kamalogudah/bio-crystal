require "../spec_helper"

# spec/fixtures/sim4/bioruby holds BioRuby's three sim4 A=4 reports (see
# LICENSES/provenance.md). The runner specs run
# spec/support/command/fake_report.sh; no sim4 install is needed.

private def sim4(name : String) : Bio::Sim4::Report
  Bio::Sim4::Report.open(fixture_path("sim4", "bioruby", name))
end

describe Bio::Sim4::Report do
  describe "test_report.rb (simple-A4.sim4)" do
    report = sim4("simple-A4.sim4")
    hit = report.hits.first

    it "reads the report (TestSim4Report)" do
      {report.hits.size, report.all_hits.size, report.num_hits}.should eq({1, 1, 1})
      {report.query_id, report.query_def, report.query_len}.should eq({"mrna1", "mrna1", 94})
      report.seq1.should eq(Bio::Sim4::SeqDesc.new("mrna1", "mrna1", 94, "sample10-1.fst"))
      count = 0
      report.each_hit { count += 1 }
      count.should eq(1)
    end

    it "reads the hit (TestSim4ReportHit)" do
      {hit.complement?, hit.hit_id, hit.definition, hit.len, hit.target_id, hit.target_def, hit.target_len}
        .should eq({false, "genome1", "genome1", 599, "genome1", "genome1", 599})
      {hit.query_id, hit.query_def, hit.query_len}.should eq({"mrna1", "mrna1", 94})
      hit.seq2.should eq(Bio::Sim4::SeqDesc.new("genome1", "genome1", 599, "sample10-2.fst (genome1)"))
      {hit.exons.size, hit.hsps.size, hit.introns.size, hit.segmentpairs.size}.should eq({2, 2, 1, 3})
      hit.align.should eq([
        {"TTGTTTCCGTCGCTGGTTATTGTCTAGAACGCAAAAATAG", "||||||||||||||||||||||||||||||||||||||||", "TTGTTTCCGTCGCTGGTTATTGTCTAGAACGCAAAAATAG"},
        {"         ", "<<<...<<<", "CTG...TAC"},
        {"TCTACACATCACTAGCGTGGGTGGGCGGAAAGAGCAGCTCGCCACT CAAGCTAA", "|||||||||||||||| |||||||||||||-|||||||||||||||-||||||||",
         "TCTACACATCACTAGCCTGGGTGGGCGGAA GAGCAGCTCGCCACTTCAAGCTAA"},
      ])
    end

    it "reads an exon (TestSim4ReportSegmentPair_exon)" do
      exon = hit.exons[1]
      {exon.align_len, exon.direction, exon.hit_from, exon.hit_to, exon.query_from, exon.query_to, exon.percent_identity}
        .should eq({55, "", 404, 457, 41, 94, 94.0})
      exon.hseq.should eq("TCTACACATCACTAGCCTGGGTGGGCGGAA GAGCAGCTCGCCACTTCAAGCTAA")
      exon.qseq.should eq("TCTACACATCACTAGCGTGGGTGGGCGGAAAGAGCAGCTCGCCACT CAAGCTAA")
      exon.midline.should eq("|||||||||||||||| |||||||||||||-|||||||||||||||-||||||||")
      exon.seq1.should eq(Bio::Sim4::Segment.new(41, 94, exon.qseq))
      exon.hit_span.should eq(Bio::Span.new(403, 457))
      hit.exons[0].direction.should eq("<-")
    end

    it "reads an intron, nil where the side has no residues (TestSim4ReportSegmentPair_intron)" do
      intron = hit.introns.first
      {intron.align_len, intron.direction, intron.hit_from, intron.hit_to, intron.percent_identity}
        .should eq({9, nil, 185, 403, nil})
      {intron.hseq, intron.midline, intron.qseq}.should eq({"CTG...TAC", "<<<...<<<", "         "})
      {intron.query_from, intron.query_to, intron.seq1.from}.should eq({nil, nil, nil})
    end
  end

  describe "test_report.rb (simple2-A4.sim4)" do
    hit = sim4("simple2-A4.sim4").hits.first

    it "joins an intron mark split across rows (TestSim4ReportHit2)" do
      hit.query_len.should eq(96)
      hit.align[1].should eq({"         ", "<<<...<<<", "CTG...TAC"})
      hit.align[0][0].should eq("AGTTGTTTCCGTCGCTGGTTATTGTCTAGAACGCAAAAATAG")
      {hit.exons[1].query_from, hit.exons[1].query_to}.should eq({43, 96})
      {hit.introns[0].hit_from, hit.introns[0].hit_to}.should eq({185, 403})
    end
  end

  describe "test_report.rb (complement-A4.sim4)" do
    report = sim4("complement-A4.sim4")
    hit = report.hits.first

    it "reads a complement hit with three exons and a gap (TestSim4ReportHit4)" do
      {report.query_id, report.query_len, report.seq1.filename}.should eq({"mrna4c", 284, "sample41-1c.fst"})
      {hit.complement?, hit.exons.size, hit.introns.size, hit.segmentpairs.size}.should eq({true, 3, 2, 5})
      hit.align[3].should eq({"", "", ""})
      hit.align[0][0].should eq("TTTTAGCCGGCACGAGATTG AGCGTATGATCACGCGCGCGGCCTCCT CAGAGTGATGCATGATACAACTT AT ")
    end

    it "reads the exon after an intron (TestSim4ReportSegmentPair4_exon)" do
      exon = hit.exons[1]
      {exon.align_len, exon.direction, exon.hit_from, exon.hit_to, exon.query_from, exon.query_to, exon.percent_identity}
        .should eq({70, "==", 563, 630, 73, 142, 95.0})
      exon.hseq.should eq("ATATGTACTTAGC GGCAACCGAGATTTACTTTCGAAGGACTGTGATGAACCCGCG CCCTTTGAGCGCT")
    end

    it "reads the intron and the gap between blocks (TestSim4ReportSegmentPair4_intron, _intron1)" do
      intron, gap = hit.introns
      {intron.hit_from, intron.hit_to, intron.hseq, intron.midline}.should eq({425, 562, "GTT...GAT", ">>>...>>>"})
      {gap.align_len, gap.query_from, gap.query_to, gap.hit_from, gap.hit_to, gap.qseq, gap.hseq}
        .should eq({0, 143, 212, 631, 699, "", ""})
    end

    it "converts complement cDNA positions to forward spans" do
      hit.query_span(hit.exons[0]).should eq(Bio::Span.new(212, 284, strand: Bio::Strand::Reverse))
      hit.query_span(hit.introns[0]).should be_nil
    end
  end

  describe "SeqDesc (TestSim4ReportSeqDesc)" do
    it "takes the identifier from the > line" do
      desc = Bio::Sim4::SeqDesc.parse("seq1 = c_NC_000011.5_101050001-101075000.fst, 25000 bp",
        ">ref|NC_000011.5|NC_000011:c101075000-101050001 Homo sapiens chromosome 11, complete sequence").not_nil!
      desc.entry_id.should eq("ref|NC_000011.5|NC_000011:c101075000-101050001")
      desc.definition.should eq("ref|NC_000011.5|NC_000011:c101075000-101050001 Homo sapiens chromosome 11, complete sequence")
      {desc.len, desc.filename}.should eq({25000, "c_NC_000011.5_101050001-101075000.fst"})
      Bio::Sim4::SeqDesc.parse("seq1 = a.fst, 9 bp").should eq(Bio::Sim4::SeqDesc.new("a.fst", "a.fst", 9, "a.fst"))
      Bio::Sim4::SeqDesc.parse("seq1 = a.fst").should be_nil
    end
  end

  describe "boundaries" do
    exons_only = "seq1 = m.fa, 50 bp\nseq2 = g.fa (g), 300 bp\n\n1-20  (11-30)   100% ->\n21-50  (101-130)   97%\n\n" \
                 "seq1 = m.fa, 50 bp\nseq2 = h.fa (h), 80 bp\n\n"

    it "reads exon lists without alignments (A=0) and hits without exons" do
      report = Bio::Sim4::Report.new(exons_only)
      {report.hits.size, report.all_hits.size}.should eq({1, 2})
      hit = report.hits.first
      {hit.exons.map(&.hit_from).to_a, hit.introns.size, hit.align}.should eq({[11, 101], 0, [] of {String, String, String}})
      hit.exons[0].qseq.should eq("")
      report.all_hits[1].seq2.entry_id.should eq("h")
    end

    it "raises with the line for malformed reports" do
      expect_raises(Bio::ParseError, /Empty sim4 report/) { Bio::Sim4::Report.new("") }
      expect_raises(Bio::ParseError, /Expected the seq1 = and seq2 = lines.*line 1/) { Bio::Sim4::Report.new("hello\n") }
      expect_raises(Bio::ParseError, /Invalid seq2 line/) { Bio::Sim4::Report.new(exons_only.sub("g.fa (g), 300 bp", "g.fa")) }
      expect_raises(Bio::ParseError, /Invalid exon line.*line 5/) { Bio::Sim4::Report.new(exons_only.sub("21-50  (101-130)", "21-50  101-130")) }
      text = File.read(fixture_path("sim4", "bioruby", "simple-A4.sim4"))
      expect_raises(Bio::ParseError, /The alignment has 3 segments; 1 exons need 1/) { Bio::Sim4::Report.new(text.sub("41-94  (404-457)   94%\n", "")) }
      expect_raises(Bio::ParseError, /Exon 2 aligns 54 and 54 residues, not 55 and 54/) { Bio::Sim4::Report.new(text.sub("41-94  (404-457)", "40-94  (404-457)")) }
      expect_raises(Bio::ParseError, /Expected an alignment block/) { Bio::Sim4::Report.new(text.sub("    100 \n", "    100 \nextra\n")) }
    end
  end
end

describe Bio::Sim4::Runner do
  it "builds the command and checks options" do
    Bio::Sim4::Runner.new("genome.fa", options: ["A=4", "W=12"]).command("mrna.fa").should eq(["sim4", "mrna.fa", "genome.fa", "A=4", "W=12"])
    expect_raises(ArgumentError, /Invalid sim4 option "-A"/) { Bio::Sim4::Runner.new("g.fa", options: ["-A"]) }
    expect_raises(ArgumentError, /Invalid file name "-x"/) { Bio::Sim4::Runner.new("-x") }
  end

  it "runs sim4 on a file or a sequence and parses its report" do
    with_tempdir do |dir|
      args = File.join(dir, "args")
      runner = Bio::Sim4::Runner.new("genome.fa", options: ["A=4"], executable: command_script("fake_report.sh"),
        env: {"FAKE_REPORT" => fixture_path("sim4", "bioruby", "simple-A4.sim4"), "FAKE_ARGS" => args})
      runner.query_by_filename("mrna.fa").hits.first.exons.size.should eq(2)
      File.read(args).split('\0').tap(&.pop).should eq(["mrna.fa", "genome.fa", "A=4"])
      runner.query(Bio::Sequence.new("ACGT", entry_id: "m")).query_id.should eq("mrna1")
      File.read(args).split('\0')[0].should end_with("/seq1.fa")
    end
  end
end
