require "../../spec_helper"

private def text_reports(text : String) : Array(Bio::Blast::Report)
  Bio::Blast::TextReader.new(IO::Memory.new(text)).to_a
end

private def text_fixture(name : String) : Array(Bio::Blast::Report)
  Bio::Blast::TextReader.open(fixture_path("blast", name), &.to_a)
end

private def text_error(text : String) : Bio::ParseError
  expect_raises(Bio::ParseError) { text_reports(text) }
end

private def blastp_text : String
  File.read(fixture_path("blast", "blastp.txt"))
end

# A minimal BLAST+ report around *body*, which follows the query.
private def minimal(body : String) : String
  "BLASTP 2.16.0+\n\n\nDatabase: db.fa\n           2 sequences; 30 total letters\n\n\n\nQuery= q1 test\n\nLength=10\n#{body}"
end

private HSP = <<-TEXT
  >s1 subject one
  Length=12

   Score = 20.0 bits (45),  Expect = 1e-05
   Identities = 9/10 (90%), Positives = 9/10 (90%), Gaps = 0/10 (0%)

  Query  1    MKVLAAGIVA  10
              MKVLAAGIV
  Sbjct  3    MKVLAAGIVG  12


  TEXT

describe Bio::Blast::TextReader do
  describe "BLAST+ blastp" do
    it "reads one report per query with the header of the run" do
      reports = text_fixture("blastp.txt")
      reports.map(&.query_def).should eq([
        "qkin1 invented kinase variant with an insertion and a deletion",
        "qorphan1 invented protein without homologs",
        "qrep1 invented repeat motif",
      ])
      reports.map(&.query_len).should eq([295, 90, 90])
      reports.each do |report|
        report.format.should eq(Bio::Blast::Format::Text)
        report.program.should eq("BLASTP")
        report.version.should eq("BLASTP 2.16.0+")
        report.db.should eq("proteins.fa")
        report.query_id.should be_nil
        report.reference.should eq("Stephen F. Altschul, Thomas L. Madden, Alejandro A. Schaffer, Jinghui Zhang, " \
                                   "Zheng Zhang, Webb Miller, and David J. Lipman (1997), \"Gapped BLAST and PSI-BLAST: " \
                                   "a new generation of protein database search programs\", Nucleic Acids Res. 25:3389-3402.")
        report.statistics.db_num.should eq(4)
        report.statistics.db_len.should eq(1030)
      end
    end

    it "reads hits with wrapped definitions and their HSPs" do
      kinase = text_fixture("blastp.txt")[0]
      kinase.hits.map(&.hit_id).to_a.should eq(["INV001", "INV002"])
      best = kinase.hits[0]
      best.definition.should eq("INV001 Invented kinase 1 with a deliberately long description that BLAST must wrap over several lines in its text report OS=Inventia nominata")
      best.len.should eq(300)
      best.hsps.size.should eq(1)
      hsp = best.hsps[0]
      {hsp.num, hsp.bit_score, hsp.score, hsp.evalue}.should eq({1, 562.0, 1449, 0.0})
      {hsp.identity, hsp.positive, hsp.gaps, hsp.align_len}.should eq({277, 279, 11, 302})
      {hsp.query_from, hsp.query_to, hsp.hit_from, hsp.hit_to}.should eq({1, 294, 1, 299})
      {hsp.query_frame, hsp.hit_frame}.should eq({nil, nil})
      hsp.query_span.should eq(Bio::Span.new(0, 294))
      hsp.percent_identity.should_not(be_nil).should be_close(91.72, 0.01)
    end

    it "joins alignment rows, keeping gaps and the midline's columns" do
      hsp = text_fixture("blastp.txt")[0].hits[0].hsps[0]
      qseq = hsp.qseq.should_not be_nil
      hseq = hsp.hseq.should_not be_nil
      midline = hsp.midline.should_not be_nil
      {qseq.size, hseq.size, midline.size}.should eq({302, 302, 302})
      qseq.should start_with("MLCRIFKDHLHQEWRAPNIILRCHDVLPSRRCANDSDMWTYDMTNCDELHKGDKAHEATQADTYQECQ")
      hseq[120, 6].should eq("---HFQ")
      midline[120, 6].should eq("   HFQ")
      qseq[203, 8].should eq("--------")
      qseq.delete('-').size.should eq(294)
      hseq.delete('-').size.should eq(299)
      midline.should end_with("TC")
    end

    it "keeps several HSPs of a hit in order" do
      repeat = text_fixture("blastp.txt")[2].hits[0]
      repeat.hsps.map { |hsp| {hsp.num, hsp.hit_from, hsp.hit_to, hsp.evalue} }.to_a
        .should eq([{1, 31, 101, 3e-45}, {2, 151, 219, 4e-35}])
    end

    it "reads a query without hits" do
      orphan = text_fixture("blastp.txt")[1]
      orphan.hits.should be_empty
      orphan.message.should eq("No hits found")
      orphan.iterations.size.should eq(1)
    end

    it "reads Karlin-Altschul statistics per query" do
      stats = text_fixture("blastp.txt")[0].statistics
      {stats.kappa, stats.lambda, stats.entropy}.should eq({0.041, 0.267, 0.14})
      {stats.ungapped_kappa, stats.ungapped_lambda, stats.ungapped_entropy}.should eq({0.139, 0.328, 0.501})
      stats.eff_space.should eq(231400)
      stats.hsp_len.should be_nil
    end

    it "gives the parameters printed after the last query to the last report only" do
      reports = text_fixture("blastp.txt")
      reports[0].parameters.empty?.should be_true
      last = reports[2]
      {last.matrix, last.gap_open, last.gap_extend}.should eq({"BLOSUM62", 11.0, 1.0})
    end
  end

  describe "BLAST+ blastn and blastx" do
    it "reads strands and reverse-strand coordinates" do
      hsps = text_fixture("blastn.txt")[1].hits[0].hsps
      {hsps[0].query_frame, hsps[0].hit_frame}.should eq({1, 1})
      {hsps[1].query_frame, hsps[1].hit_frame}.should eq({1, -1})
      {hsps[1].hit_from, hsps[1].hit_to}.should eq({781, 521})
      hsps[1].hit_span.should eq(Bio::Span.new(520, 781, strand: Bio::Strand::Reverse))
      hsps[1].positive.should be_nil
      hsps[1].midline.should_not(be_nil).count('|').should eq(250)
    end

    it "reads the BLASTN matrix scores and fractional gap costs" do
      last = text_fixture("blastn.txt").last
      {last.matrix, last.sc_match, last.sc_mismatch}.should eq({"blastn matrix 1 -2", 1, -2})
      {last.gap_open, last.gap_extend}.should eq({0.0, 2.5})
    end

    it "reads a gapped nucleotide alignment" do
      hsp = text_fixture("blastn.txt")[0].hits[0].hsps[0]
      {hsp.identity, hsp.gaps, hsp.align_len}.should eq({667, 17, 705})
      hsp.qseq.should_not(be_nil).delete('-').size.should eq(693)
      hsp.hseq.should_not(be_nil).delete('-').size.should eq(700)
    end

    it "gives a blastx frame to the query" do
      reports = text_fixture("blastx.txt")
      reverse = reports[0].hits[0].hsps[0]
      {reverse.query_frame, reverse.hit_frame}.should eq({-2, nil})
      {reverse.query_from, reverse.query_to}.should eq({331, 20})
      reverse.query_span.should eq(Bio::Span.new(19, 331, strand: Bio::Strand::Reverse))
      reports[1].hits[0].hsps[0].query_frame.should eq(2)
    end

    it "gives a single tblastn frame to the hit" do
      text = "TBLASTN 2.16.0+\n\n\nQuery= q1\n\nLength=4\n\n>s1\nLength=30\n\n" \
             " Score = 10.0 bits (20),  Expect = 0.5\n Identities = 4/4 (100%), Positives = 4/4 (100%), Gaps = 0/4 (0%)\n" \
             " Frame = -3\n\nQuery  1   MKVL  4\n           MKVL\nSbjct  12  MKVL  1\n\n"
      hsp = text_reports(text)[0].hits[0].hsps[0]
      {hsp.query_frame, hsp.hit_frame, hsp.hit_from, hsp.hit_to}.should eq({nil, -3, 12, 1})
    end
  end

  describe "PSI-BLAST" do
    it "makes each round an iteration of its query's report" do
      reports = text_fixture("psiblast.txt")
      reports.size.should eq(3)
      kinase = reports[0]
      kinase.iterations.map(&.num).to_a.should eq([1, 2])
      kinase.iterations.map(&.converged?).to_a.should eq([false, true])
      kinase.iterations[0].hits[0].bit_score.should eq(562.0)
      kinase.hits[0].bit_score.should eq(523.0)
      kinase.hits.map(&.hit_id).to_a.should eq(["INV001", "INV002"])
      reports[1].iterations.size.should eq(1)
      reports[2].iterations.map(&.num).to_a.should eq([1, 2])
    end
  end

  describe "summaries without alignments" do
    it "keeps listed hits whose alignments are not shown" do
      text = minimal("                                                                      Score     E\n" \
                     "Sequences producing significant alignments:                          (Bits)  Value\n\n" \
                     "s1 subject one                                                         20.0    1e-05\n" \
                     "s2 subject two, truncated...                                           12.5    e-110\n\n\n" + HSP)
      hits = text_reports(text)[0].hits
      hits.map(&.hit_id).to_a.should eq(["s1", "s2"])
      hits[0].hsps.size.should eq(1)
      hits[0].definition.should eq("s1 subject one")
      hits[1].hsps.should be_empty
      {hits[1].definition, hits[1].bit_score, hits[1].evalue, hits[1].len}.should eq({"s2 subject two, truncated...", 12.5, 1e-110, nil})
    end

    it "pads a midline shorter than its rows" do
      hsp = text_reports(minimal(HSP))[0].hits[0].hsps[0]
      hsp.midline.should eq("MKVLAAGIV ")
      {hsp.hit_from, hsp.hit_to}.should eq({3, 12})
      text_reports(minimal(HSP))[0].statistics.db_num.should eq(2)
    end
  end

  describe "errors" do
    it "rejects text before the program line" do
      error = text_error("<html>\n" + blastp_text)
      error.message.should eq(%(Expected a BLAST program line, such as "BLASTP 2.16.0+" (format BLAST text, line 1, byte 0)))
    end

    it "rejects a hit before Query=" do
      text_error("BLASTP 2.16.0+\n\n#{HSP}").message.to_s.should start_with("Hit before Query=")
    end

    it "rejects a query without a length" do
      text_error("BLASTP 2.16.0+\n\nQuery= q1\n\n>s1\n").message.to_s.should start_with("Query definition without a length")
      text_error("BLASTP 2.16.0+\n\nQuery= q1\n").message.to_s.should start_with("Input ends before the query length")
    end

    it "rejects a hit without a length" do
      error = text_error(minimal(">s1 subject\n\n Score = 20.0 bits (45),  Expect = 1e-05\n"))
      error.message.to_s.should start_with("Hit definition without a length")
      error.entry_id.should eq("q1 test")
      text_error(minimal(">s1 subject\n")).message.to_s.should start_with("Input ends before the hit length")
    end

    it "rejects malformed Score, Identities, Strand, and Frame lines" do
      text_error(minimal(HSP.sub("20.0 bits (45)", "20.0 bits"))).message.to_s.should start_with("Invalid Score line")
      text_error(minimal(HSP.sub("1e-05", "soon"))).message.to_s.should start_with(%(Invalid E-value "soon"))
      text_error(minimal(HSP.sub("9/10 (90%), P", "nine (90%), P"))).message.to_s.should start_with("Invalid Identities line")
      text_error(minimal(HSP.sub(" Identities", " Strand=Up/Down\n Identities"))).message.to_s.should start_with("Invalid Strand line")
      text_error(minimal(HSP.sub(" Identities", " Frame = 7\n Identities"))).message.to_s.should start_with("Invalid Frame line")
    end

    it "rejects malformed and unpaired alignment rows" do
      text_error(minimal(HSP.sub("Query  1    MKVLAAGIVA  10", "Query  1    MKVLAAGIVA"))).message.to_s.should start_with("Invalid Query row")
      text_error(minimal(HSP.sub("Sbjct  3", "Sbjct  x"))).message.to_s.should start_with("Invalid Sbjct row")
      text_error(minimal(HSP.sub("Sbjct  3    MKVLAAGIVG  12", ""))).message.to_s.should start_with("Expected a Sbjct row")
      text_error(minimal(HSP.sub("MKVLAAGIVG", "MKVLAAGIV"))).message.to_s.should start_with("Sbjct row has 9 columns, Query row 10")
    end

    it "rejects an HSP without alignment rows" do
      body = HSP.lines(chomp: false).first(5).join
      text_error(minimal(body)).message.to_s.should start_with("HSP without alignment rows")
    end

    it "rejects a summary line without a score and E-value" do
      text = minimal("Sequences producing significant alignments:                          (Bits)  Value\n\ns1  20.0\n\n")
      text_error(text).message.to_s.should start_with("Summary line without a score and E-value")
      text = minimal("Sequences producing significant alignments:                          (Bits)  Value\n\ns1 subject one  high  low\n\n")
      text_error(text).message.to_s.should start_with("Invalid score or E-value in summary line")
    end

    it "rejects input that ends inside an alignment" do
      cut = blastp_text.index!("Query  61   ADTYQ")
      error = text_error(blastp_text[0, blastp_text.index!('\n', cut) + 1])
      error.message.to_s.should start_with("Input ends inside an alignment")
      error.entry_id.should eq("qkin1 invented kinase variant with an insertion and a deletion")
    end

    it "rejects invalid Lambda, K, H values" do
      text_error(minimal("\nLambda      K        H\n   0.3    x    0.5\n")).message.to_s.should start_with("Invalid Lambda, K, H values")
    end

    it "reports the line and byte of the offending line" do
      text = minimal(HSP.sub("Sbjct  3", "Sbjct  x"))
      error = text_error(text)
      line = text.lines.index!(&.starts_with?("Sbjct  x"))
      error.line_number.should eq(line + 1)
      error.byte_offset.should eq(text.lines(chomp: false).first(line).sum(&.bytesize))
    end
  end
end
