require "../../spec_helper"

# RPS-BLAST and bl2seq cases are restated on BioRuby's reports in
# spec/fixtures/blast/bioruby (misc.rpsblast, *.bl2seq); WU-BLAST cases on
# the original spec/fixtures/blast/wublastp.txt (see LICENSES/provenance.md).

private def bioruby_blast(name : String) : String
  File.read(fixture_path("blast", "bioruby", name))
end

private TARGET_DEF_7TM = "gnl|CDD|84429 pfam00001, 7tm_1, 7 transmembrane receptor (rhodopsin family). This" \
                         " family contains, amongst other G-protein-coupled receptors (GCPRs), members of the opsin" \
                         " family, which have been considered to be typical members of the rhodopsin superfamily." \
                         " They share several motifs, mainly the seven transmembrane helices, GCPRs of the rhodopsin" \
                         " superfamily. All opsins bind a chromophore, such as 11-cis-retinal. The function of most" \
                         " opsins other than the photoisomerases is split into two steps: light absorption and" \
                         " G-protein activation. Photoisomerases, on the other hand, are not coupled to G-proteins -" \
                         " they are thought to generate and supply the chromophore that is used by visual opsins.."

describe Bio::Blast::RPSBlast do
  describe "test_rpsblast.rb" do
    reports = Bio::Blast::RPSBlast.reports(bioruby_blast("misc.rpsblast"))
    hits = reports.first.hits

    it "splits the report by query (TestRPSBlastSplitter, test_query_def, test_query_len)" do
      reports.map(&.query_def).should eq(["TestSequence mixture of globin and rhodopsin (computationally randomly concatenated)",
                                          "randomseq3",
                                          "gi|6013469|gb|AAD49229.2|AF159462_1 EHEC factor for adherence [Escherichia coli]"])
      reports.map(&.query_len).should eq([495, 1087, 3223])
      reports.map(&.hits.size).should eq([3, 0, 2])
      reports.map(&.iterations.size).should eq([1, 1, 1])
      reports[1].message.should eq("No hits found")
    end

    it "carries the program and database to every query (test_program, test_version*, test_db)" do
      reports.map(&.program).uniq.should eq(["RPS-BLAST"])
      {reports[0].version, reports[0].version_number, reports[0].version_date}.should eq({"RPS-BLAST 2.2.18 [Mar-02-2008]", "2.2.18", "Mar-02-2008"})
      reports.map(&.db).uniq.should eq(["Pfam.v.22.0"])
      reports.map(&.db_num).should eq([9318, 9318, 9318])
      {reports[2].matrix, reports[2].expect, reports[0].matrix}.should eq({"BLOSUM62", 0.02, nil})
    end

    it "reads the hits (TestRPSBlastReportHit)" do
      hits.map(&.hsps.size).to_a.should eq([1, 2, 1])
      hits.map(&.len).to_a.should eq([110, 258, 336])
      hits.map(&.target_len).to_a.should eq([110, 258, 336])
      hits[0].target_def.should eq("gnl|CDD|84466 pfam00042, Globin, Globin..")
      hits[1].definition.should eq(TARGET_DEF_7TM)
      hits.map(&.evalue).to_a.should eq([2.0e-25, 2.0e-19, 0.003])
      hits.map(&.bit_score).to_a.should eq([110.0, 90.8, 37.1])
      hits.map(&.identity).to_a.should eq([50, 37, 32])
      hits.map(&.overlap).to_a.should eq([110, 162, 145])
      hits.map(&.lap_at).to_a.should eq([{148, 252, 1, 110}, {299, 453, 100, 258}, {336, 473, 192, 336}])
      hits[0].query_seq.should eq("EKQLITGLWGKV--NVAECGAEALARLLIVYPWTQRFFASFGNLSSPTAILGNPMVRAHGKKVLTSFGDAVKNLDN---IKNTFSQLSELHCDKLHVDPENFRLLGDILI")
      hits[0].target_seq.should eq("QKALVKASWGKVKGNAPEIGAEILARLFTAYPDTKAYFPKFGDLSTAEALKSSPKFKAHGKKVLAALGEAVKHLDDDGNLKAALKKLGARHAKRGHVDPANFKLFGEALL")
      hits[0].midline.should eq("+K L+   WGKV  N  E GAE LARL   YP T+ +F  FG+LS+  A+  +P  +AHGKKVL + G+AVK+LD+   +K    +L   H  + HVDP NF+L G+ L+")
    end

    it "reads the HSPs (TestRPSBlastHSP)" do
      hsps = hits[1].hsps
      hsps.map(&.bit_score).to_a.should eq([90.8, 73.4])
      hsps.map(&.score).to_a.should eq([225, 180])
      hsps.map(&.evalue).to_a.should eq([2.0e-19, 3.0e-14])
      hsps.map(&.identity).to_a.should eq([37, 32])
      hsps.map(&.gaps).to_a.should eq([10, nil])
      hsps.map(&.positive).to_a.should eq([76, 47])
      hsps.map(&.align_len).to_a.should eq([162, 86])
      hsps.map { |hsp| {hsp.query_from, hsp.query_to, hsp.hit_from, hsp.hit_to} }.to_a.should eq([{299, 453, 100, 258}, {55, 140, 2, 87}])
      hsps[1].qseq.should eq("NFLTLYVTVQHKKLRTPLNYILLNLAVADLFMVLGGFTSTLYTSLHGYFVFGPTGCNLEGFFATLGGEIALWSLVVLAIERYVVVC")
      hsps[1].hseq.should eq("NLLVILVILRTKRLRTPTNIFLLNLAVADLLFLLTLPPWALYYLVGGDWPFGDALCKLVGALFVVNGYASILLLTAISIDRYLAIV")
      hsps[1].midline.should eq("N L + V ++ K+LRTP N  LLNLAVADL  +L      LY  + G + FG   C L G    + G  ++  L  ++I+RY+ + ")
      hsps.map { |hsp| hsp.percent_identity.not_nil!.to_i }.to_a.should eq([22, 37])
    end

    it "rejects reports of other programs" do
      error = expect_raises(Bio::ParseError, /Not an RPS-BLAST report: "BLASTP 2.2.10/) do
        Bio::Blast::RPSBlast.reports(bioruby_blast("b0002.faa.m0"))
      end
      error.format.should eq("BLAST text")
      Bio::Blast::RPSBlast.open(fixture_path("blast", "bioruby", "misc.rpsblast")).size.should eq(3)
    end
  end
end

describe Bio::Blast::Bl2seq do
  describe "bl2seq/test_report.rb" do
    empty = Bio::Blast::Bl2seq.reports(bioruby_blast("cd8a_p53_e-5blastp.bl2seq")).first
    blastp = Bio::Blast::Bl2seq.open(fixture_path("blast", "bioruby", "cd8a_cd8b_blastp.bl2seq")).first

    it "reads reports without a program line (test_new, test_undefed_methods)" do
      {blastp.program, blastp.version, blastp.reference, blastp.db}.should eq({nil, nil, nil, nil})
      {empty.message, empty.iterations.first.converged?}.should eq({nil, false})
      blastp.query_def.should eq("CD8A_HUMAN P01732 T-cell surface glycoprotein CD8 alpha chain precursor (T-lymphocyte differentiation antigen T8/Leu-2).")
      blastp.query_len.should eq(235)
    end

    it "reads the footer's database statistics (test_db_num, test_db_len)" do
      {empty.db_num, blastp.db_num}.should eq({0, 0})
      {empty.db_len, blastp.db_len}.should eq({393, 210})
      {blastp.expect, empty.expect, blastp.matrix, blastp.gap_open, blastp.gap_extend}.should eq({10.0, 1.0e-5, "BLOSUM62", 11.0, 1.0})
      {blastp.eff_space, blastp.hsp_len, blastp.kappa, blastp.statistics.ungapped_kappa}.should eq({40044.0, 22, 0.041, 0.137})
    end

    it "reads the hit (test_empty_hits, test_hits)" do
      empty.hits.should be_empty
      blastp.hits.size.should eq(1)
      hit = blastp.hits.first
      {hit.hit_id, hit.len, hit.bit_score, hit.evalue}.should eq({"CD8B_HUMAN", 210, 29.6, 5.0e-5})
      hsp = hit.hsps.first
      {hsp.identity, hsp.positive, hsp.gaps, hsp.align_len, hsp.query_from, hsp.query_to, hsp.hit_from, hsp.hit_to}
        .should eq({21, 37, 3, 90, 39, 125, 37, 126})
    end

    it "names the program when given, and reads concatenated reports" do
      text = bioruby_blast("cd8a_cd8b_blastp.bl2seq") + bioruby_blast("cd8a_p53_e-5blastp.bl2seq")
      reports = Bio::Blast::Bl2seq.reports(text, program: "BLASTP")
      reports.map(&.hits.size).should eq([1, 0])
      reports.map(&.program).should eq(["BLASTP", "BLASTP"])
    end

    it "still requires a program line in the ordinary text reader" do
      expect_raises(Bio::ParseError, /Expected a BLAST program line/) do
        Bio::Blast.reports(bioruby_blast("cd8a_cd8b_blastp.bl2seq"), format: :text)
      end
    end
  end
end

describe Bio::Blast::WUBlastReader do
  reports = Bio::Blast.reports(File.read(fixture_path("blast", "wublastp.txt")))
  report = reports.first

  it "is detected from the WashU program line" do
    Bio::Blast.detect("BLASTP 2.0MP-WashU [04-May-2006]\n".to_slice).should eq(Bio::Blast::Format::WUBlast)
    Bio::Blast.detect("BLASTP 2.16.0+\n".to_slice).should eq(Bio::Blast::Format::Text)
    Bio::Blast.open(fixture_path("blast", "wublastp.txt")) { |reader| reader.should be_a(Bio::Blast::WUBlastReader) }
    reports.map(&.format).uniq.should eq([Bio::Blast::Format::WUBlast])
  end

  it "reads the header of each run" do
    reports.map(&.query_def).should eq(["q1 invented query protein", "q2 invented query without hits"])
    {report.program, report.version_number, report.version_date, report.query_len}.should eq({"BLASTP", "2.0MP-WashU", "04-May-2006", 60})
    {report.reference, report.db}.should eq({"Gish, W. (1996-2006) http://blast.wustl.edu", "invented.fa"})
  end

  it "reads raw scores, bit scores, E-values, and P-values" do
    hit = report.hits[0]
    {hit.hit_id, hit.definition, hit.len}.should eq({"h1", "h1 first invented hit", 62})
    hsp = hit.hsps.first
    {hsp.score, hsp.bit_score, hsp.evalue, hsp.pvalue, hsp.sum_n}.should eq({300, 110.2, 1.2e-30, 1.2e-30, nil})
    {hsp.identity, hsp.positive, hsp.gaps, hsp.align_len}.should eq({58, 59, nil, 60})
    {hsp.query_span, hsp.hit_span}.should eq({Bio::Span.new(0, 60), Bio::Span.new(2, 62)})
    hsp.midline.should eq("MKVLAAGIV+LLLAAGCSSHHHHHHWDEKQRSTNPLLGVY AKMTEELRQAFDGKPVSLW")
  end

  it "reads Sum P(N) HSP sets and wrapped definitions" do
    hit = report.hits[1]
    hit.definition.should eq("h2 second invented hit with a definition long enough to wrap onto a second line")
    hit.hsps.map { |hsp| {hsp.score, hsp.pvalue, hsp.sum_n} }.to_a.should eq([{95, 3.4e-10, 2}, {80, 3.4e-10, 2}])
    hit.hsps.map(&.query_span.to_range).to_a.should eq([0...25, 29...60])
  end

  it "reads the parameters and statistics" do
    {report.expect, report.matrix, report.gap_open, report.gap_extend}.should eq({10.0, "BLOSUM62", nil, nil})
    {report.lambda, report.kappa, report.entropy}.should eq({0.244, 0.03, 0.18})
    s = report.statistics
    {s.ungapped_lambda, s.ungapped_kappa, s.ungapped_entropy, s.db_num, s.db_len}.should eq({0.316, 0.132, 0.37, 3, 262})
  end

  it "reads *** NONE *** as no hits" do
    {reports[1].hits.size, reports[1].message, reports[1].db_len}.should eq({0, "No hits found", 262})
  end

  it "reads summary rows without alignments, strand groups, and frames" do
    text = File.read(fixture_path("blast", "wublastp.txt")).split("\nBLASTP 2.0MP")[0]
    text = text.sub(/\n>h2 .*?(?=\n\nParameters:)/m, "")
    report = Bio::Blast.reports(text).first
    hit = report.hits[1]
    {hit.hit_id, hit.definition, hit.bit_score, hit.evalue, hit.hsps.size}.should eq({"h2", "h2 second invented hit with a definition long en", nil, nil, 0})
    blastn = text.sub("BLASTP 2.0MP", "BLASTN 2.0MP").sub(" Score = 300", "  Minus Strand HSPs:\n\n Score = 300")
      .sub("Positives = 59/60 (98%)", "Positives = 59/60 (98%), Strand = + / -")
    hsp = Bio::Blast.reports(blastn).first.hits[0].hsps[0]
    {hsp.query_frame, hsp.hit_frame}.should eq({1, -1})
    blastx = text.sub(" Positives = 59/60 (98%)", " Positives = 59/60 (98%), Frame = -2")
    Bio::Blast.reports(blastx).first.hits[0].hsps[0].query_frame.should eq(-2)
  end

  it "raises for malformed WU-BLAST lines" do
    text = File.read(fixture_path("blast", "wublastp.txt"))
    error = expect_raises(Bio::ParseError, /Invalid WU-BLAST Score line/) { Bio::Blast.reports(text.sub("Score = 300 (110.2 bits)", "Score = 110.2 bits (300)")) }
    error.format.should eq("WU-BLAST text")
    expect_raises(Bio::ParseError, /Invalid score or P-value in summary line/) { Bio::Blast.reports(text.sub("300  1.2e-30   1", "300  x   1")) }
    expect_raises(Bio::ParseError, /Invalid Strand/) { Bio::Blast.reports(text.sub("Positives = 59/60 (98%)", "Positives = 59/60 (98%), Strand = up")) }
  end

  it "has no runner: WU-BLAST is discontinued" do
    expect_raises(ArgumentError, /WU-BLAST is discontinued/) { Bio::Blast::Runner.new("blastp", db: "nr", format: :wu_blast) }
  end
end
