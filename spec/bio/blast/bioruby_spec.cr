require "../../spec_helper"
require "../../../src/bio-crystal/bio/blast/xml"

# Cases of BioRuby's test/unit/bio/appl/blast/test_report.rb and
# test/unit/bio/appl/test_blast.rb, restated on the BioRuby reports imported
# into spec/fixtures/blast/bioruby (see LICENSES/coverage.md#blast).

private def bioruby_report(name : String) : Bio::Blast::Report
  bioruby_reports(name).first
end

private def bioruby_reports(name : String) : Array(Bio::Blast::Report)
  Bio::Blast.open(fixture_path("blast", "bioruby", name), &.to_a)
end

private B0002_DEF = "eco:b0002 thrA, Hs, thrD, thrA2, thrA1; bifunctional: aspartokinase I (N-terminal); " \
                    "homoserine dehydrogenase I (C-terminal) [EC:2.7.2.4 1.1.1.3]; K00003 homoserine dehydrogenase; " \
                    "K00928 aspartate kinase (A)"

private B0002_SEQ = "MRVLKFGGTSVANAERFLRVADILESNARQGQVATVLSAPAKITNHLVAMIEKTISGQDALPNISDAERIFAELLTGLAAAQPGFPLAQLKTFVDQEFA" \
                    "QIKHVLHGISLLGQCPDSINAALICRGEKMSIAIMAGVLEARGHNVTVIDPVEKLLAVGHYLESTVDIAESTRRIAASRIPADHMVLMAGFTAGNEKGEL" \
                    "VVLGRNGSDYSAAVLAACLRADCCEIWTDVDGVYTCDPRQVPDARLLKSMSYQEAMELSYFGAKVLHPRTITPIAQFQIPCLIKNTGNPQAPGTLIGASRD" \
                    "EDELPVKGISNLNNMAMFSVSGPGMKGMVGMAARVFAAMSRARISVVLITQSSSEYSISFCVPQSDCVRAERAMQEEFYLELKEGLLEPLAVTERLAIISV" \
                    "VGDGMRTLRGISAKFFAALARANINIVAIAQGSSERSISVVVNNDDATTGVRVTHQMLFNTDQVIEVFVIGVGGVGGALLEQLKRQQSWLKNKHIDLRVCG" \
                    "VANSKALLTNVHGLNLENWQEELAQAKEPFNLGRLIRLVKEYHLLNPVIVDCTSSQAVADQYADFLREGFHVVTPNKKANTSSMDYYHQLRYAAEKSRRKFL" \
                    "YDTNVGAGLPVIENLQNLLNAGDELMKFSGILSGSLSYIFGKLDEGMSFSEATTLAREMGYTEPDPRDDLSGMDVARKLLILARETGRELELADIEIEPVLP" \
                    "AEFNAEGDVAAFMANLSQLDDLFAARVAKARDEGKVLRYVGNIDEDGVCRVKIAEVDGNDPLFKVKNGENALAFYSHYYQPLPLVLRGYGAGNDVTAAGVFA" \
                    "DLLRTLSWKLGV"

# The text report masks 14 low-complexity query residues (BLAST's SEG filter).
private B0002_MASKED = B0002_SEQ.sub("VIEVFVIGVGGVGG", "X" * 14)

describe "BioRuby test_report.rb" do
  describe "XML (TestBlastReport, TestBlastReportREXML)" do
    report = bioruby_report("b0002.faa.m7")

    it "reads the report header and parameters" do
      {report.program, report.version, report.db}.should eq({"blastp", "blastp 2.2.10 [Oct-19-2004]", "b0002.faa"})
      report.reference.should eq(%(~Reference: Altschul, Stephen F., Thomas L. Madden, Alejandro A. Schaffer, ~Jinghui Zhang, ) +
                                 %(Zheng Zhang, Webb Miller, and David J. Lipman (1997), ~"Gapped BLAST and PSI-BLAST: a new ) +
                                 %(generation of protein database search~programs",  Nucleic Acids Res. 25:3389-3402.))
      {report.query_id, report.query_def, report.query_len}.should eq({"lcl|QUERY", B0002_DEF, 820})
      {report.matrix, report.expect, report.gap_open, report.gap_extend, report.filter}.should eq({"BLOSUM62", 10.0, 11.0, 1.0, "S"})
      {report.inclusion, report.sc_match, report.sc_mismatch, report.pattern, report.entrez_query}.should eq({nil, nil, nil, nil, nil})
      report.message.should be_nil
    end

    it "reads the statistics (test_statistics, test_db_num, ...)" do
      {report.db_num, report.db_len, report.hsp_len, report.eff_space}.should eq({1, 820, 42, 605284.0})
      {report.kappa, report.lambda, report.entropy}.should eq({0.041, 0.267, 0.14})
      iteration = report.iterations.first
      {iteration.num, iteration.message, iteration.statistics}.should eq({1, nil, report.statistics})
    end

    it "reads the hit (TestBlastReportHit)" do
      hit = report.hits.first
      {hit.num, hit.hit_id, hit.len, hit.target_len, hit.accession}.should eq({1, "gnl|BL_ORD_ID|0", 820, 820, "0"})
      {hit.evalue, hit.bit_score, hit.identity, hit.overlap}.should eq({0.0, 1567.75, 820, 820})
      {hit.query_seq, hit.target_seq, hit.midline}.should eq({B0002_SEQ, B0002_SEQ, B0002_SEQ})
      hit.lap_at.should eq({1, 820, 1, 820})
    end

    it "reads the HSP (TestBlastReportHsp)" do
      hsp = report.hits.first.hsps.first
      {hsp.num, hsp.bit_score, hsp.score, hsp.evalue}.should eq({1, 1567.75, 4058, 0.0})
      {hsp.identity, hsp.positive, hsp.align_len, hsp.gaps}.should eq({820, 820, 820, nil})
      {hsp.query_frame, hsp.hit_frame, hsp.query_from, hsp.query_to, hsp.hit_from, hsp.hit_to}.should eq({1, 1, 1, 820, 1, 820})
      {hsp.qseq, hsp.hseq, hsp.midline}.should eq({B0002_SEQ, B0002_SEQ, B0002_SEQ})
      {hsp.density, hsp.pattern_from, hsp.pattern_to, hsp.mismatch_count}.should eq({nil, nil, nil, nil})
      hsp.percent_identity.should eq(100.0)
    end
  end

  describe "text (TestBlastReportDefault)" do
    report = bioruby_report("b0002.faa.m0")

    it "reads the report header" do
      {report.program, report.version, report.db}.should eq({"BLASTP", "BLASTP 2.2.10 [Oct-19-2004]", "b0002.faa"})
      # BioRuby keeps the "Reference: " label.
      report.reference.should eq(%(Altschul, Stephen F., Thomas L. Madden, Alejandro A. Schaffer, Jinghui Zhang, Zheng Zhang, ) +
                                 %(Webb Miller, and David J. Lipman (1997), "Gapped BLAST and PSI-BLAST: a new generation of ) +
                                 %(protein database search programs", Nucleic Acids Res. 25:3389-3402.))
      {report.query_def, report.query_len}.should eq({B0002_DEF, 820})
      {report.matrix, report.expect, report.gap_open, report.gap_extend}.should eq({"BLOSUM62", 10.0, 11.0, 1.0})
      {report.db_num, report.db_len, report.eff_space, report.hsp_len}.should eq({1, 820, 605284.0, 42})
    end

    it "gives the gapped Karlin-Altschul values, and the ungapped ones apart" do
      # BioRuby's kappa, lambda, entropy here are the ungapped values.
      {report.kappa, report.lambda, report.entropy}.should eq({0.041, 0.267, 0.14})
      stats = report.statistics
      {stats.ungapped_kappa, stats.ungapped_lambda, stats.ungapped_entropy}.should eq({0.134, 0.319, 0.383})
    end

    it "reads the hit and HSP with the masked residues as printed" do
      hit = report.hits.first
      {hit.len, hit.target_len, hit.bit_score, hit.evalue, hit.identity}.should eq({820, 820, 1567.0, 0.0, 806})
      hit.target_id.should eq("eco:b0002")
      hit.query_seq.should eq(B0002_MASKED)
      hit.target_seq.should eq(B0002_SEQ)
      hit.midline.should eq(B0002_MASKED.gsub('X', ' '))
      hit.lap_at.should eq({1, 820, 1, 820})
      hsp = hit.hsps.first
      {hsp.score, hsp.identity, hsp.positive, hsp.align_len}.should eq({4058, 806, 806, 820})
      {hsp.query_frame, hsp.hit_frame}.should eq({nil, nil})
    end
  end

  describe "tabular (TestBlastReportTabular)" do
    report = bioruby_report("b0002.faa.m8")

    it "has no header, parameters, or statistics" do
      {report.program, report.version, report.reference, report.db, report.query_len}.should eq({nil, nil, nil, nil, nil})
      report.parameters.empty?.should be_true
      report.statistics.empty?.should be_true
      report.query_id.should eq("eco:b0002")
      # BioRuby repeats the identifier as the definition; there is none.
      report.query_def.should be_nil
      report.iterations.first.num.should eq(1)
    end

    it "reads the hit and HSP columns" do
      hit = report.hits.first
      {hit.hit_id, hit.len, hit.bit_score, hit.evalue, hit.query_seq}.should eq({"eco:b0002", nil, 1567.0, 0.0, nil})
      hit.lap_at.should eq({1, 820, 1, 820})
      hsp = hit.hsps.first
      {hsp.num, hsp.bit_score, hsp.align_len, hsp.percent_identity, hsp.mismatch_count, hsp.gap_opens}.should eq({1, 1567.0, 820, 100.0, 0, 0})
      {hsp.score, hsp.identity, hsp.positive, hsp.qseq, hsp.query_frame, hsp.density}.should eq({nil, nil, nil, nil, nil, nil})
    end
  end

  describe "several queries in one XML document (TestBlastReportMulti)" do
    reports = bioruby_reports("blastp-multi.m7")

    it "makes one report per query, with empty reports for the left-out iterations" do
      reports.size.should eq(5)
      reports.map(&.iterations.size).should eq([1, 1, 1, 1, 1])
      reports.map(&.query_id).should eq(["lcl|1_0", "lcl|2_0", "lcl|3_0", nil, "lcl|5_0"])
      reports.map(&.query_def).should eq([
        "gi|1790845|gb|AAC77338.1| predicted DNA-binding transcriptional regulator [Escherichia coli str. K-12 substr. MG1655]",
        "gi|1790846|gb|AAC77339.1| lipoate-protein ligase A [Escherichia coli str. K-12",
        "gi|1790847|gb|AAC77340.1| conserved protein [Escherichia coli str. K-12 substr. MG1655]",
        nil,
        "gi|1790849|gb|AAC77341.1| 3-phosphoserine phosphatase [Escherichia coli str. K-12 substr. MG1655]",
      ])
      reports.map(&.query_len).should eq([443, 346, 214, nil, 322])
      reports.map(&.hits.size).should eq([0, 1, 1, 0, 2])
      reports.map(&.db_num).should eq([nil, 5361, 5361, nil, 5361])
      reports.map(&.eff_space).should eq([nil, 0.0, 0.0, nil, 0.0])
      reports.map(&.iterations.first.num).should eq([1, 2, 3, 4, 5])
    end

    it "gives every report the document header" do
      reports.each do |report|
        {report.program, report.version, report.db}.should eq({"blastp", "blastp 2.2.18 [Mar-02-2008]", "BA000007.faa"})
        {report.matrix, report.expect, report.gap_open, report.gap_extend, report.filter}.should eq({"BLOSUM62", 0.001, 11.0, 1.0, "F"})
        report.message.should be_nil
      end
    end

    it "reads the second hit of the fifth query (TestBlastReportHitMulti, TestBlastReportHspMulti)" do
      iteration = reports[4].iterations[0]
      {iteration.query_id, iteration.query_len, iteration.num}.should eq({"lcl|5_0", 322, 5})
      {iteration.statistics.kappa, iteration.statistics.db_len}.should eq({0.041, 1_609_188})
      hit = iteration.hits[1]
      {hit.num, hit.hit_id, hit.len, hit.accession, hit.target_id}.should eq({2, "gi|13363792|dbj|BAB37741.1|", 732, "BAB37741", "BAB37741"})
      hit.definition.should eq("zinc-transporting ATPase [Escherichia coli O157:H7 str. Sakai]")
      {hit.evalue, hit.bit_score, hit.identity, hit.overlap}.should eq({0.000899657, 38.1206, 39, 123})
      hit.lap_at.should eq({190, 311, 569, 668})
      hsp = hit.hsps[0]
      {hsp.num, hsp.score, hsp.gaps, hsp.positive, hsp.align_len, hsp.query_frame, hsp.hit_frame}.should eq({1, 87, 24, 56, 123, 1, 1})
      hsp.qseq.should eq("VLKLETLGWKVAIASGGFTFFAEYLRDKLRLTAVVANELEIMDGKFTGNVIGDIVDAQYKAKTLTRLAQEYEIPLAQTVAIGDGANDLPMIKAAGLGIAYHAKPKVN-EKAEVTIRHADLMGV")
      hsp.hseq.should eq("ISELNALGVKGVILTG----------DNPRAAAAIAGELGL---EFKAGLL-----PEDKVKAVTELNQHA--PLAM---VGDGINDAPAMKAAAIGIAMGSGTDVALETADAALTHNHLRGL")
      hsp.midline.should eq("+ +L  LG K  I +G          D  R  A +A EL +   +F   ++      + K K +T L Q    PLA    +GDG ND P +KAA +GIA  +   V  E A+  + H  L G+")
    end
  end
end

describe "BioRuby test_blast.rb" do
  it "parses each report layout into one report (test_blast_reports_*)" do
    {"b0002.faa.m0" => Bio::Blast::Format::Text, "b0002.faa.m7" => Bio::Blast::Format::XML,
     "b0002.faa.m8" => Bio::Blast::Format::Tabular}.each do |name, format|
      reports = Bio::Blast.reports(File.read(fixture_path("blast", "bioruby", name)))
      reports.size.should eq(1)
      reports[0].format.should eq(format)
      count = 0
      Bio::Blast.open(fixture_path("blast", "bioruby", name), format: format) { |reader| reader.each { count += 1 } }
      count.should eq(1)
    end
  end
end
