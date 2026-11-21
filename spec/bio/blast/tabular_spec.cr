require "../../spec_helper"

private def tabular(text : String, **options) : Array(Bio::Blast::Report)
  Bio::Blast::TabularReader.new(IO::Memory.new(text), **options).to_a
end

private def tabular_fixture(name : String) : Array(Bio::Blast::Report)
  Bio::Blast::TabularReader.open(fixture_path("blast", name), &.to_a)
end

private def tabular_error(text : String, **options) : Bio::ParseError
  expect_raises(Bio::ParseError) { tabular(text, **options) }
end

private ROW = "q1\ts1\t95.00\t100\t5\t0\t1\t100\t201\t300\t1e-50\t180\n"

describe Bio::Blast::TabularReader do
  describe "-outfmt 6" do
    it "groups rows into one report per query and one hit per subject" do
      reports = tabular_fixture("blastn.tsv")
      reports.map(&.query_id).should eq(["qchr1", "qmix1"])
      reports.map(&.format).uniq!.should eq([Bio::Blast::Format::Tabular])
      mixed = reports[1]
      mixed.hits.size.should eq(1)
      mixed.hits[0].hit_id.should eq("plsInv2")
      mixed.hits[0].hsps.map(&.num).to_a.should eq([1, 2])
    end

    it "reads the twelve default columns" do
      hsp = tabular_fixture("blastn.tsv")[1].hits[0].hsps[1]
      hsp.percent_identity.should eq(95.785)
      hsp.align_len.should eq(261)
      hsp.mismatch_count.should eq(11)
      hsp.gap_opens.should eq(0)
      {hsp.query_from, hsp.query_to, hsp.hit_from, hsp.hit_to}.should eq({360, 620, 781, 521})
      hsp.evalue.should eq(1.21e-121)
      hsp.bit_score.should eq(422.0)
    end

    it "gives the fields the columns lack as nil" do
      report = tabular_fixture("blastn.tsv")[0]
      {report.query_def, report.query_len, report.program, report.version, report.db}.should eq({nil, nil, nil, nil, nil})
      report.parameters.empty?.should be_true
      report.statistics.empty?.should be_true
      hsp = report.hits[0].hsps[0]
      {hsp.score, hsp.identity, hsp.positive, hsp.gaps, hsp.qseq, hsp.hseq, hsp.midline}.should eq({nil, nil, nil, nil, nil, nil, nil})
      {hsp.query_frame, hsp.hit_frame}.should eq({nil, nil})
      report.hits[0].len.should be_nil
    end

    it "converts reverse-strand coordinates to reverse spans" do
      hsps = tabular_fixture("blastn.tsv")[1].hits[0].hsps
      hsps[0].hit_span.should eq(Bio::Span.new(98, 400))
      hsps[1].hit_span.should eq(Bio::Span.new(520, 781, strand: Bio::Strand::Reverse))
      hsps[1].query_span.should eq(Bio::Span.new(359, 620))
    end

    it "reads translated coordinates in alignment order" do
      hsp = tabular_fixture("blastx.tsv")[0].hits[0].hsps[0]
      {hsp.query_from, hsp.query_to}.should eq({331, 20})
      hsp.query_span.should eq(Bio::Span.new(19, 331, strand: Bio::Strand::Reverse))
    end

    it "reads named columns" do
      fields = %w[qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen
        sstrand qframe sframe score nident positive gaps stitle qseq sseq]
      reports = Bio::Blast::TabularReader.open(fixture_path("blast", "blastn.fields.tsv"), fields: fields, &.to_a)
      hit = reports[1].hits[0]
      reports[1].query_len.should eq(640)
      hit.len.should eq(860)
      hit.accession.should eq("plsInv2")
      hit.definition.should eq("plsInv2 invented plasmid with a forward and a reverse-complement segment")
      minus = hit.hsps[1]
      {minus.score, minus.identity, minus.positive, minus.gaps}.should eq({228, 250, 250, 0})
      {minus.query_frame, minus.hit_frame}.should eq({1, -1})
    end

    it "returns no reports for empty input" do
      tabular("").should be_empty
      tabular("\n\n").should be_empty
    end

    it "accepts CRLF line endings" do
      tabular(ROW.gsub("\n", "\r\n"))[0].hits[0].hsps[0].bit_score.should eq(180.0)
    end

    it "starts a new hit when the subject changes, even back to an earlier one" do
      rows = ROW + ROW.sub("s1", "s2") + ROW
      tabular(rows)[0].hits.map(&.hit_id).to_a.should eq(["s1", "s2", "s1"])
    end
  end

  describe "-outfmt 7" do
    it "keeps queries without hits and reads the comments" do
      reports = tabular_fixture("blastn.commented.tsv")
      reports.map(&.query_id).should eq(["qchr1", "qmix1", "qorphan2"])
      orphan = reports[2]
      orphan.hits.should be_empty
      orphan.query_def.should eq("qorphan2 invented read without homologs")
      orphan.program.should eq("BLASTN")
      orphan.version.should eq("BLASTN 2.16.0+")
      orphan.db.should eq("nucleotides")
    end

    it "reads the columns its Fields comment names" do
      reports = tabular_fixture("blastp.fields.commented.tsv")
      kinase = reports[0]
      kinase.query_len.should eq(295)
      best = kinase.hits[0]
      best.hit_id.should eq("INV001")
      best.len.should eq(300)
      best.definition.should eq("Invented kinase 1 with a deliberately long description that BLAST must wrap over several lines in its text report OS=Inventia nominata")
      hsp = best.hsps[0]
      {hsp.score, hsp.identity, hsp.positive, hsp.gaps, hsp.query_frame, hsp.hit_frame}.should eq({1449, 277, 279, 11, 1, 1})
      reports[2].hits[0].hsps.size.should eq(2)
    end

    it "makes PSI-BLAST iterations of one query one report" do
      reports = tabular_fixture("psiblast.commented.tsv")
      reports.map(&.query_def.try(&.split.first)).should eq(["qkin1", "qorphan1", "qrep1"])
      kinase = reports[0]
      kinase.iterations.map(&.num).to_a.should eq([1, 2])
      kinase.iterations.map(&.converged?).to_a.should eq([false, true])
      kinase.iterations[0].hits[0].bit_score.should eq(562.0)
      kinase.hits[0].bit_score.should eq(523.0)
      reports[1].iterations.size.should eq(1)
    end

    it "reads legacy -m 9 labels" do
      text = <<-TSV
        # BLASTP 2.2.10 [Oct-19-2004]
        # Query: q1 test
        # Database: db.fa
        # Fields: Query id, Subject id, % identity, alignment length, mismatches, gap openings, q. start, q. end, s. start, s. end, e-value, bit score
        #{ROW}
        TSV
      report = tabular(text)[0]
      report.version.should eq("BLASTP 2.2.10 [Oct-19-2004]")
      report.hits[0].hsps[0].gap_opens.should eq(0)
    end

    it "ignores unknown comments and unknown columns" do
      text = "# BLASTN 2.16.0+\n# RID: X\n# Fields: query id, subject id, q. start, q. end, s. start, s. end, evalue, bit score, BTOP\n" \
             "# 1 hits found\nq1\ts1\t1\t10\t1\t10\t1e-3\t20\t10\n# BLAST processed 1 queries\n"
      tabular(text)[0].hits[0].hsps[0].bit_score.should eq(20.0)
    end
  end

  describe "errors" do
    it "rejects a row with the wrong number of columns" do
      error = tabular_error(ROW + "q2\ts1\t1\n")
      error.message.should eq("Expected 12 tab-separated columns, found 3 (format BLAST tabular, line 2, byte #{ROW.bytesize}, entry q1)")
      error.line_number.should eq(2)
      error.byte_offset.should eq(ROW.bytesize)
    end

    it "rejects invalid numbers" do
      tabular_error(ROW.sub("1e-50", "tiny")).message.to_s.should start_with(%(Invalid evalue "tiny"))
      tabular_error(ROW.sub("\t201\t", "\t2x1\t")).message.to_s.should start_with(%(Invalid sstart "2x1"))
      tabular_error(ROW.sub("95.00", "")).message.to_s.should start_with(%(Invalid pident ""))
    end

    it "rejects a block whose row count differs from its hits-found line" do
      text = "# BLASTN 2.16.0+\n# Query: q1\n# 2 hits found\n#{ROW}"
      error = tabular_error(text)
      error.message.should eq("Block says 2 hits found, but has 1 rows (format BLAST tabular, line 1, byte 0, entry q1)")
      truncated = "# BLASTN 2.16.0+\n# Query: q1\n# 2 hits found\n#{ROW}# BLASTN 2.16.0+\n# Query: q2\n# 0 hits found\n"
      tabular_error(truncated).message.to_s.should start_with("Block says 2 hits found")
    end

    it "rejects a row of another query inside a block" do
      text = "# BLASTN 2.16.0+\n# Query: q1\n# 2 hits found\n#{ROW}#{ROW.sub("q1", "q2")}"
      tabular_error(text).message.to_s.should start_with("Row for query q2 in the block of query q1")
    end

    it "rejects Fields comments without the required columns" do
      tabular_error("# Fields: query id, subject id, evalue\n").message.to_s.should start_with("Missing required columns: qstart, qend, sstart, send, bitscore")
      tabular_error("# Fields: subject id, q. start, q. end, s. start, s. end, evalue, bit score\n")
        .message.to_s.should start_with("No query identifier column")
      expect_raises(ArgumentError, "No subject identifier column") do
        Bio::Blast::TabularReader.new(IO::Memory.new(""), fields: %w[qseqid qstart qend sstart send evalue bitscore])
      end
    end

    it "rejects invalid frames and strands" do
      fields = %w[qseqid sseqid qstart qend sstart send evalue bitscore frames sstrand]
      row = "q1\ts1\t1\t10\t1\t10\t1e-3\t20\t%s\t%s\n"
      tabular(row % {"1/-1", "minus"}, fields: fields)[0].hits[0].hsps[0].hit_frame.should eq(-1)
      tabular_error(row % {"1", "plus"}, fields: fields).message.to_s.should start_with(%(Invalid frames "1"))
      tabular_error(row % {"1/1", "up"}, fields: fields).message.to_s.should start_with(%(Invalid subject strand "up"))
    end

    it "caps the line length" do
      error = expect_raises(Bio::ParseError) { tabular(ROW + "x" * 200, max_line_size: 100) }
      error.message.to_s.should start_with("Line longer than 100 bytes")
      expect_raises(ArgumentError) { tabular(ROW, max_line_size: 0) }
    end
  end
end
