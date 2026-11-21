require "../spec_helper"

# spec/fixtures/hmmer/bioruby holds BioRuby's two HMMER 2 reports (see
# LICENSES/provenance.md). The boundary cases use invented reports written
# inline. The runner specs run spec/support/command/fake_report.sh; no
# HMMER install is needed.

private def hmmer_fixture(name : String) : String
  File.read(fixture_path("hmmer", "bioruby", name))
end

private INVENTED = <<-TEXT
  hmmpfam - search one or more sequences against HMM database
  HMMER 2.3.2 (Oct 2003)
  Copyright (C) 1992-2003 HHMI/Washington University School of Medicine
  Freely distributed under the GNU General Public License (GPL)
  - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  HMM file:                 invented.hmm
  Sequence file:            invented.fa
  - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  Query sequence: qA
  Accession:      [none]
  Description:    invented query

  Scores for sequence family classification (score includes all domains):
  Model    Description                                    Score    E-value  N
  -------- -----------                                    -----    ------- ---
  modelX   invented model                                  30.5    1.2e-08   1
  modelY                                                    2.0       0.51   1

  Parsed for domains:
  Model    Domain  seq-f seq-t    hmm-f hmm-t      score  E-value
  -------- ------- ----- -----    ----- -----      -----  -------
  modelX     1/1       3    12 [.     1    10 []    30.5  1.2e-08
  modelY     1/1      20    24 ..     3     7 ..     2.0     0.51

  Alignments of top-scoring domains:
  modelX: domain 1 of 1, from 3 to 12: score 30.5, E = 1.2e-08
                  CS    HHHHHHEEEE
                  RF    xxxxxxxxxx
                     *->mkvlaagiva<-*

            qA     3    WWWWWWWWWW    12

  //

  Query sequence: qB
  Accession:      PB001
  Description:    [none]

  Scores for sequence family classification (score includes all domains):
  Model    Description                                    Score    E-value  N
  -------- -----------                                    -----    ------- ---

  \t[no hits above thresholds]

  Parsed for domains:
  Model    Domain  seq-f seq-t    hmm-f hmm-t      score  E-value
  -------- ------- ----- -----    ----- -----      -----  -------

  \t[no hits above thresholds]

  Alignments of top-scoring domains:

  \t[no hits above thresholds]
  //

  TEXT

describe Bio::HMMER do
  describe "test_report.rb (hmmpfam.out)" do
    reports = Bio::HMMER.reports(hmmer_fixture("hmmpfam.out"))
    report = reports.first

    it "returns one report per query (test_reports_ary, test_reports_ary_contents)" do
      reports.size.should eq(1)
      reports.first.should be_a(Bio::HMMER::Report)
    end

    it "reads the program header (test_program)" do
      report.program.should eq("hmmpfam")
      report.program_name.should eq("hmmpfam - search one or more sequences against HMM database")
      report.version.should eq("HMMER 2.3.2 (Oct 2003)")
      report.copyright.should eq("Copyright (C) 1992-2003 HHMI/Washington University School of Medicine")
      report.license.should eq("Freely distributed under the GNU General Public License (GPL)")
      report.query_is_model?.should be_false
    end

    it "reads the parameters (test_parameter)" do
      report.parameters["Sequence file"].should eq("/Users/nakao/Sites/iprscan/tmp/20050517/iprscan-20050517-16244071/chunk_1/iprscan-20050517-16244071.nocrc")
      report.parameters["HMM file"].should eq("/Users/nakao/Sites/iprscan/data/Pfam")
    end

    it "reads the query, with [none] as nil (test_query_info)" do
      {report.query_name, report.accession, report.description}.should eq({"104K_THEPA", nil, nil})
    end

    it "leaves the hmmsearch-only sections nil (test_histogram ... test_domain_top_hits)" do
      {report.histogram, report.statistical_detail, report.total_seq_searched,
       report.whole_seq_top_hits, report.domain_top_hits}.should eq({nil, nil, nil, nil, nil})
    end

    it "yields hits and HSPs (test_hits, test_hsps, test_each, test_each_hit)" do
      report.hits.size.should eq(1)
      report.hsps.size.should eq(4)
      names = [] of String
      report.each_hit { |hit| names << hit.name }
      names.should eq(["PF04385.4"])
    end

    it "reads the hit (TestHMMERReportHit)" do
      hit = report.hits.first
      {hit.name, hit.hit_id, hit.description, hit.definition}
        .should eq({"PF04385.4", "PF04385.4", "Domain of unknown function, DUF529", "Domain of unknown function, DUF529"})
      {hit.score, hit.bit_score, hit.evalue, hit.domain_count}.should eq({259.3, 259.3, 6.6e-75, 4})
      count = 0
      hit.each { count += 1 }
      count.should eq(4)
    end

    it "reads the first domain (TestHMMERReportHsp)" do
      hsp = report.hits.first.hsps.first
      {hsp.target_name, hsp.domain, hsp.domain_index, hsp.domain_count}.should eq({"PF04385.4", "1/4", 1, 4})
      {hsp.seq_from, hsp.seq_to, hsp.seq_ends, hsp.hmm_from, hsp.hmm_to, hsp.hmm_ends}.should eq({36, 111, "..", 1, 80, "[]"})
      {hsp.score, hsp.bit_score, hsp.evalue}.should eq({65.0, 65.0, 2.0e-16})
      hsp.midline.should eq("t+D+n++++    f  +v+++g+++ + ++ ++v+++++++Gn+v+We++   + +l++ ++++++++++++++++ +++")
      hsp.hmmseq.should eq("tLDlndtgstlkqfdykvalngdivvtytpkpGvkftkitdGnevvWeseddpefglivtlsfyldsnkfLvlllintak")
      hsp.flatseq.should eq("TFDINSNQTG-PAFLTAVEMAGVKYLQVQHGSNVNIHRLVEGNVVIWENA---STPLYTGAIVTNNDGPYMAYVEVLGDP")
      {hsp.csline, hsp.rfline}.should eq({nil, nil})
    end

    it "gives zero-based spans of the one-based positions" do
      hsp = report.hits.first.hsps.first
      {hsp.seq_span, hsp.hmm_span}.should eq({Bio::Span.new(35, 111), Bio::Span.new(0, 80)})
      hsp.flatseq.not_nil!.delete('-').size.should eq(hsp.seq_span.size)
    end

    it "matches each alignment to its domain, model insertions (.) included" do
      last = report.hits.first.hsps[3]
      {last.domain, last.seq_from, last.seq_to, last.score}.should eq({"4/4", 379, 456, 65.0})
      last.hmmseq.should eq("tLDlndtgstlkqfdykvalngdivvty.tpkpGvkftkitdGnevvWeseddpefglivtlsfyldsnkfLvlllintak")
      last.flatseq.should eq("ELDVN--FISDKDLYVAALTNADLNYTMvTPRPHRDVIRVSDGSEVLWYYEGL-DNFLVCAWIYVSDGVASLVHLRIKDRI")
      report.hsps.each do |hsp|
        {hsp.hmmseq.not_nil!.size, hsp.midline.not_nil!.size}.should eq({hsp.flatseq.not_nil!.size, hsp.flatseq.not_nil!.size})
      end
    end
  end

  describe "test_report.rb (hmmsearch.out)" do
    report = Bio::HMMER.reports(hmmer_fixture("hmmsearch.out")).first

    it "reads the query model" do
      {report.program, report.query_is_model?, report.query_name, report.accession, report.description}
        .should eq({"hmmsearch", true, "7tm_1", "PF00001", "7 transmembrane receptor (rhodopsin family)"})
      report.version.should eq("HMMER 2.2g (August 2001)")
      report.parameters["per-sequence Eval cutoff"].should eq("<= 10")
    end

    it "reads the histogram (test_histogram)" do
      report.histogram.should eq("score    obs    exp  (one = represents 1 sequences)\n-----    ---    ---\n  377      1      0|=")
    end

    it "reads the statistical details (test_statistical_detail)" do
      report.statistical_detail.should eq({"P(chi-square)" => 0.0, "chi-sq statistic" => 0.0, "lambda" => 0.7676, "mu" => -10.6639})
    end

    it "reads the sequence count and top-hit summaries (test_total_seq_searched, test_*_top_hits)" do
      report.total_seq_searched.should eq(1)
      report.whole_seq_top_hits.should eq(Bio::HMMER::TopHits.new(1, 1, "16K"))
      report.domain_top_hits.should eq(Bio::HMMER::TopHits.new(1, 1, "17K"))
    end

    it "joins a long alignment across blocks, with truncated sequence names" do
      hit = report.hits.first
      {hit.name, hit.description, hit.score, hit.evalue}.should eq({"sp|P08908|5H1A_HUMAN", "5-hydroxytryptamine 1A receptor", 377.1, 5.5e-130})
      hsp = hit.hsps.first
      {hsp.seq_from, hsp.seq_to, hsp.hmm_from, hsp.hmm_to}.should eq({53, 400, 1, 275})
      hsp.flatseq.not_nil!.size.should eq(378)
      hsp.flatseq.not_nil!.delete('-').size.should eq(348)
      hsp.flatseq.not_nil!.should start_with("GNACVVAAIALERSLQNVANYLIGSLAVTDLMVSVLVLPMAALYQVLN--KWT")
      hsp.flatseq.not_nil!.should end_with("--------PTLLGAIINWLGYSNSLLNPVIY")
      hsp.hmmseq.not_nil!.should end_with("stCelervlptallvtlwLayvNsclNPiIY")
      hsp.hmmseq.not_nil!.count { |char| char != '.' }.should eq(275)
    end
  end

  describe "boundaries" do
    reports = Bio::HMMER.reports(INVENTED)

    it "reads several queries, carrying the header to each" do
      reports.map(&.query_name).should eq(["qA", "qB"])
      reports.map(&.parameters["HMM file"]).should eq(["invented.hmm", "invented.hmm"])
      {reports[1].accession, reports[1].description}.should eq({"PB001", nil})
    end

    it "reads a query without hits above thresholds" do
      reports[1].hits.should be_empty
      reports[1].hsps.should be_empty
    end

    it "reads CS and RF rows and a blank match row" do
      hsp = reports[0].hits[0].hsps[0]
      {hsp.csline, hsp.rfline, hsp.hmmseq, hsp.flatseq}.should eq({"HHHHHHEEEE", "xxxxxxxxxx", "mkvlaagiva", "WWWWWWWWWW"})
      hsp.midline.should eq(" " * 10)
      {hsp.seq_ends, hsp.hmm_ends}.should eq({"[.", "[]"})
    end

    it "keeps a hit without a description and a domain without an alignment" do
      hit = reports[0].hits[1]
      {hit.name, hit.description}.should eq({"modelY", nil})
      hsp = hit.hsps.first
      {hsp.seq_from, hsp.hmm_to, hsp.hmmseq, hsp.midline, hsp.flatseq}.should eq({20, 7, nil, nil, nil})
    end

    it "rejects input that is not a HMMER 2 report" do
      expect_raises(Bio::ParseError, /Empty HMMER report/) { Bio::HMMER.reports("") }
      expect_raises(Bio::ParseError, /Expected a HMMER 2 hmmpfam or hmmsearch header.*line 1/) do
        Bio::HMMER.reports("# hmmscan :: search sequence(s) against a profile database\n# HMMER 3.3 (Nov 2019)\n")
      end
      expect_raises(Bio::ParseError, /Not a HMMER 2 report/) do
        Bio::HMMER.reports(INVENTED.sub("HMMER 2.3.2", "HMMER 3.3.2"))
      end
    end

    it "raises with the line and query for malformed tables and alignments" do
      error = expect_raises(Bio::ParseError, /Expected a domain row/) do
        Bio::HMMER.reports(INVENTED.sub("modelX     1/1       3    12 [.", "modelX     1/1       x    12 [."))
      end
      {error.format, error.line_number, error.entry_id}.should eq({"HMMER", 23, "qA"})
      expect_raises(Bio::ParseError, /Domain 2\/1 out of range/) { Bio::HMMER.reports(INVENTED.sub("modelX     1/1", "modelX     2/1")) }
      expect_raises(Bio::ParseError, /positions 12-3 out of order/) { Bio::HMMER.reports(INVENTED.sub("3    12 [.", "12    3 [.")) }
      expect_raises(Bio::ParseError, /Alignment of modelX domain 2, which the domain table does not list/) do
        Bio::HMMER.reports(INVENTED.sub("modelX: domain 1 of 1", "modelX: domain 2 of 1"))
      end
      expect_raises(Bio::ParseError, /Domain of modelZ, which the score table does not list/) do
        Bio::HMMER.reports(INVENTED.sub("modelY     1/1", "modelZ     1/1"))
      end
      expect_raises(Bio::ParseError, /does not start with \*->/) { Bio::HMMER.reports(INVENTED.sub("*->mkv", "   mkv")) }
      expect_raises(Bio::ParseError, /Unexpected line in an alignment block/) { Bio::HMMER.reports(INVENTED.sub("RF    x", "ZZ    x")) }
      expect_raises(Bio::ParseError, /Expected name, description, score, E-value, and N/) do
        Bio::HMMER.reports(INVENTED.sub("modelY                                                    2.0       0.51   1", "modelY 2.0"))
      end
      expect_raises(Bio::ParseError, /Invalid score/) { Bio::HMMER.reports(INVENTED.sub("30.5    1.2e-08   1", "x30.5    1.2e-08   1")) }
    end

    it "raises for a truncated header or top-hits summary" do
      expect_raises(Bio::ParseError, /Input ends inside the parameter block/) do
        Bio::HMMER.reports(INVENTED.lines[0, 7].join('\n'))
      end
      text = hmmer_fixture("hmmsearch.out").sub("     Total memory:         17K", "")
      expect_raises(Bio::ParseError, /Top hits report without Total memory/) { Bio::HMMER.reports(text) }
    end
  end

  describe Bio::HMMER::Runner do
    it "builds the command as an argument array" do
      Bio::HMMER::Runner.new("hmmsearch", "7tm 1.hmm", "db;rm -rf.fa", options: ["-E", "1e-5"]).command
        .should eq(["hmmsearch", "-E", "1e-5", "7tm 1.hmm", "db;rm -rf.fa"])
    end

    it "rejects unknown programs, option-like file names, and reserved options" do
      expect_raises(ArgumentError, /Unknown HMMER 2 program "hmmscan"/) { Bio::HMMER::Runner.new("hmmscan", "a", "b") }
      expect_raises(ArgumentError, /Invalid file name "-h"/) { Bio::HMMER::Runner.new("hmmpfam", "-h", "b") }
      expect_raises(ArgumentError, /Option --tblout/) { Bio::HMMER::Runner.new("hmmpfam", "a", "b", options: ["--tblout", "x"]) }
    end

    it "runs the program and parses its report" do
      with_tempdir do |dir|
        args = File.join(dir, "args")
        runner = Bio::HMMER::Runner.new("hmmpfam", "Pfam", "query.fa", options: ["-E", "0.1"],
          executable: command_script("fake_report.sh"),
          env: {"FAKE_REPORT" => fixture_path("hmmer", "bioruby", "hmmpfam.out"), "FAKE_ARGS" => args})
        runner.run.first.hits.first.name.should eq("PF04385.4")
        File.read(args).split('\0').tap(&.pop).should eq(["-E", "0.1", "Pfam", "query.fa"])
      end
    end

    it "raises CommandError for a failed run and ParseError for unparsable output" do
      runner = Bio::HMMER::Runner.new("hmmpfam", "Pfam", "q.fa", executable: command_script("fake_report.sh"),
        env: {"FAKE_STATUS" => "1", "FAKE_STDERR" => "FATAL: no such HMM"})
      expect_raises(Bio::CommandError, /no such HMM/) { runner.run }
      empty = Bio::HMMER::Runner.new("hmmpfam", "Pfam", "q.fa", executable: command_script("fake_report.sh"))
      expect_raises(Bio::ParseError, /Empty HMMER report/) { empty.run }
    end
  end
end
