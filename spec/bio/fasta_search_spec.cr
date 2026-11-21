require "../spec_helper"

# spec/fixtures/fasta_search/fasta36-m10.txt is an original report in the
# FASTA 36 -m 10 layout (see LICENSES/provenance.md). BioRuby has no test
# data for it; its test_fasta.rb checks only the factory, restated under
# Bio::Fasta::Runner. The runner specs run fake_report.sh.

describe Bio::Fasta::Report do
  reports = Bio::Fasta::Report.open(fixture_path("fasta_search", "fasta36-m10.txt"))
  report = reports.first

  it "reads one report per query" do
    reports.map(&.query_id).should eq(["q1", "q2"])
    {report.query_def, report.query_len, report.query_type}.should eq({"q1 invented query protein", 60, "aa"})
    report.preamble.should start_with("# fasta36 -q -H -m 10 query.aa invented.fa\nFASTA searches")
    reports[1].preamble.should eq(report.preamble)
  end

  it "reads the program lines" do
    {report.program_name, report.version, report.algorithm, report.matrix}.should eq({"fasta36", "36.3.8i", "FASTA", "BL50 (15:-5)"})
    report.parameters["pg_gap-pen"].should eq("-10 -2")
    report.parameters["mp_stats"].should eq("(shuffled [500]) MLE statistics: Lambda= 0.1720;  K=0.03321")
    report.list.lines.size.should eq(3)
  end

  it "reads each hit's scores" do
    hit = report.hits.first
    {hit.definition, hit.target_id, hit.target_def, hit.target_len}.should eq({"h1 first invented hit", "h1", "h1", 62})
    {hit.evalue, hit.bit_score, hit.z_score, hit.direction}.should eq({1.2e-17, 72.1, 356.2, "f"})
    {hit.sw, hit.identity, hit.similarity, hit.overlap}.should eq({300, 0.967, 0.983, 60})
    hit.score["fa_initn"].should eq("300")
  end

  it "reads both sequence blocks, their coordinates, and the consensus line" do
    hit = report.hits[1]
    {hit.query_id, hit.query_len, hit.query.moltype, hit.query.offset, hit.query.display_start}.should eq({"q1", 60, "p", 1, 1})
    hit.lap_at.should eq({1, 25, 11, 37})
    {hit.query.span, hit.target.span}.should eq({Bio::Span.new(0, 25), Bio::Span.new(10, 37)})
    {hit.query_seq, hit.target_seq}.should eq({"MKVLAAGIVALLLAAG--CSSHHHHHH", "MKVIAAGLVALLLSAGPPCSSHHHHHH"})
    hit.consensus.should eq(":::.:::.:::::.::  :::::::::")
    {hit.query_seq.delete('-').size, hit.target_seq.size}.should eq({hit.query.span.size, hit.target.span.size})
  end

  it "selects hits by E-value and overlap (threshold, lap_over)" do
    report.threshold.map(&.target_id).should eq(["h1", "h2"])
    report.threshold(1e-3).map(&.target_id).should eq(["h1"])
    report.lap_over(30).map(&.target_id).should eq(["h1"])
  end

  it "reads a query without hits and the log after the last" do
    {reports[1].hits.size, reports[1].list}.should eq({0, "!! No sequences with E() < 10"})
    reports[1].log.should start_with("72 residues in 2 query")
    report.log.should eq("")
  end

  describe "boundaries" do
    hit_text = ">>>q, 4 nt vs lib library\n; pg_name: fasta36\n>>s1 subject\n; fa_frame: r\n; fa_expect: 0.5\n" \
               ">q ..\n; sq_len: 4\n; al_start: 1\n; al_stop: 4\nACGT\n>s1 ..\n; sq_len: 10\n; sq_offset: 1\n; al_start: 8\n; al_stop: 5\nACGT\n>>><<<\n"

    it "reads a reverse-complement match and a report without a list" do
      report = Bio::Fasta::Report.parse("  1>>>q - 4 nt\n" + hit_text).first
      hit = report.hits.first
      {report.query_type, report.list, hit.direction, hit.evalue, hit.bit_score, hit.sw}.should eq({"nt", "", "r", 0.5, nil, nil})
      hit.target.span.should eq(Bio::Span.new(4, 8, strand: Bio::Strand::Reverse))
    end

    it "raises with the line for malformed reports" do
      expect_raises(Bio::ParseError, /No query line/) { Bio::Fasta::Report.parse(hit_text) }
      expect_raises(Bio::ParseError, /Query without its >>> block/) { Bio::Fasta::Report.parse("  1>>>q - 4 nt\n") }
      error = expect_raises(Bio::ParseError, /Sequence block without al_stop/) do
        Bio::Fasta::Report.parse("  1>>>q - 4 nt\n" + hit_text.sub("; al_stop: 4\n", ""))
      end
      {error.format, error.line_number, error.entry_id}.should eq({"FASTA -m 10", 7, "q"})
      expect_raises(Bio::ParseError, /Invalid sq_len "four"/) { Bio::Fasta::Report.parse("  1>>>q - 4 nt\n" + hit_text.sub("sq_len: 4", "sq_len: four")) }
      expect_raises(Bio::ParseError, /Hit without its library sequence block/) do
        Bio::Fasta::Report.parse("  1>>>q - 4 nt\n" + hit_text.sub(/>s1 \.\.\n.*\n>>><<</m, ">>><<<"))
      end
      expect_raises(Bio::ParseError, /Expected a >> hit/) { Bio::Fasta::Report.parse("  1>>>q - 4 nt\n" + hit_text.sub(">>s1", "s1")) }
    end
  end
end

describe Bio::Fasta::Runner do
  it "builds the command (test_fasta.rb test_new, test_option, test_options)" do
    runner = Bio::Fasta::Runner.new("ssearch36", "nr.fa", options: ["-E", "10"])
    {runner.program, runner.library, runner.options}.should eq({"ssearch36", "nr.fa", ["-E", "10"]})
    runner.command("q.fa").should eq(["ssearch36", "-q", "-H", "-m", "10", "-E", "10", "q.fa", "nr.fa"])
  end

  it "rejects bad programs, file names, and reserved options" do
    expect_raises(ArgumentError, /Invalid program name/) { Bio::Fasta::Runner.new("fasta; rm", "db") }
    expect_raises(ArgumentError, /Invalid file name "-db"/) { Bio::Fasta::Runner.new("fasta36", "-db") }
    expect_raises(ArgumentError, /Option -m is set/) { Bio::Fasta::Runner.new("fasta36", "db", options: ["-m", "8"]) }
  end

  it "runs the program on a sequence and parses the report" do
    with_tempdir do |dir|
      args = File.join(dir, "args")
      runner = Bio::Fasta::Runner.new("fasta36", "invented.fa", executable: command_script("fake_report.sh"),
        env: {"FAKE_REPORT" => fixture_path("fasta_search", "fasta36-m10.txt"), "FAKE_ARGS" => args})
      reports = runner.query(Bio::Sequence.new("MKVLAAG", entry_id: "q1"))
      reports.first.hits.size.should eq(2)
      recorded = File.read(args).split('\0').tap(&.pop)
      recorded[-1].should eq("invented.fa")
      recorded[-2].should end_with("/query.fa")
      File.exists?(recorded[-2]).should be_false
      runner.query_by_filename("q.fa").size.should eq(2)
    end
  end

  it "raises CommandError when the program fails" do
    runner = Bio::Fasta::Runner.new("fasta36", "db", executable: command_script("fake_report.sh"),
      env: {"FAKE_STATUS" => "2", "FAKE_STDERR" => "cannot open library"})
    expect_raises(Bio::CommandError, /cannot open library/) { runner.query_by_filename("q.fa") }
  end
end
