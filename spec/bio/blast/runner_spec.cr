require "../../spec_helper"
require "../../../src/bio-crystal/bio/blast/xml"

# The runner runs spec/support/command/fake_blast.sh, which prints a recorded
# report; no BLAST+ program is needed. A real search is the last example,
# tagged `blast` and skipped unless BLAST+ is installed.

private def fake_runner(format : Bio::Blast::Format = :tabular, report : String? = nil, status = 0,
                        stderr : String? = nil, args : String? = nil, stdin : String? = nil, sleep : Int32? = nil, **options)
  env = {} of String => String?
  env["FAKE_BLAST_REPORT"] = report && fixture_path("blast", report)
  env["FAKE_BLAST_STATUS"] = status.to_s
  env["FAKE_BLAST_STDERR"] = stderr
  env["FAKE_BLAST_ARGS"] = args
  env["FAKE_BLAST_STDIN"] = stdin
  env["FAKE_BLAST_SLEEP"] = sleep.try(&.to_s)
  Bio::Blast::Runner.new("blastp", **options, db: "proteins", format: format,
    executable: command_script("fake_blast.sh"), env: env)
end

private def recorded_args(path : String) : Array(String)
  File.read(path).split('\0').tap(&.pop)
end

describe Bio::Blast::Runner do
  describe "arguments" do
    it "builds the command as an argument array" do
      runner = Bio::Blast::Runner.new("blastn", db: "my db", options: ["-evalue", "1e-5", "-task", "megablast"], format: :text)
      runner.command.should eq(["blastn", "-db", "my db", "-evalue", "1e-5", "-task", "megablast", "-outfmt", "0", "-query", "-"])
      Bio::Blast::Runner.new("blastp", subject: "pair.fa", format: :xml).command
        .should eq(["blastp", "-subject", "pair.fa", "-outfmt", "5", "-query", "-"])
    end

    it "asks for the tabular fields as one -outfmt argument" do
      runner = Bio::Blast::Runner.new("tblastn", db: "nt", fields: %w[qseqid sseqid qstart qend sstart send evalue bitscore])
      runner.outfmt.should eq("7 qseqid sseqid qstart qend sstart send evalue bitscore")
      runner.command[-3].should eq(runner.outfmt)
      Bio::Blast::Runner.new("blastp", db: "nr").outfmt.should eq("7 #{Bio::Blast::Runner::DEFAULT_FIELDS.join(' ')}")
    end

    it "passes options with shell metacharacters as literal arguments" do
      with_tempdir do |dir|
        args = File.join(dir, "args")
        options = ["-entrez_query", "human[orgn] AND $(touch #{dir}/pwned)", "-evalue", "1e-5; rm -rf /"]
        fake_runner(report: "blastp.commented.tsv", args: args, options: options).query("MKV")
        recorded_args(args).should eq(["-db", "proteins"] + options + ["-outfmt", Bio::Blast::Runner.new("blastp", db: "x").outfmt, "-query", "-"])
        File.exists?(File.join(dir, "pwned")).should be_false
      end
    end

    it "uses the executable it is given and the program on PATH otherwise" do
      Bio::Blast::Runner.new("blastx", db: "nr").executable.should eq("blastx")
      Bio::Blast::Runner.new("blastx", db: "nr", executable: "/opt/blast/bin/blastx").command.first.should eq("/opt/blast/bin/blastx")
    end

    it "rejects unknown programs, missing or doubled targets, and reserved options" do
      expect_raises(ArgumentError, "Unknown BLAST+ program \"blastall\"") { Bio::Blast::Runner.new("blastall", db: "nr") }
      expect_raises(ArgumentError, "Give exactly one of db: and subject:") { Bio::Blast::Runner.new("blastp") }
      expect_raises(ArgumentError, "Give exactly one of db: and subject:") { Bio::Blast::Runner.new("blastp", db: "a", subject: "b") }
      expect_raises(ArgumentError, "Invalid database or subject \"-remote\"") { Bio::Blast::Runner.new("blastp", db: "-remote") }
      expect_raises(ArgumentError, "Invalid database or subject \"\"") { Bio::Blast::Runner.new("blastp", subject: "") }
      Bio::Blast::Runner::RESERVED_OPTIONS.each do |option|
        expect_raises(ArgumentError, "Option #{option} is set by the runner") do
          Bio::Blast::Runner.new("blastp", db: "nr", options: [option, "x"])
        end
      end
      expect_raises(ArgumentError, "Invalid tabular fields") { Bio::Blast::Runner.new("blastp", db: "nr", fields: [] of String) }
      expect_raises(ArgumentError, "Invalid tabular fields") { Bio::Blast::Runner.new("blastp", db: "nr", fields: ["qseqid sseqid"]) }
    end
  end

  describe "queries" do
    it "sends FASTA text, sequences, and IOs on standard input" do
      with_tempdir do |dir|
        stdin = File.join(dir, "stdin")
        runner = fake_runner(report: "blastp.commented.tsv", stdin: stdin)
        runner.query(">q1\nMKV\n")
        File.read(stdin).should eq(">q1\nMKV\n")
        runner.query(IO::Memory.new("MKVL"))
        File.read(stdin).should eq("MKVL")
        runner.query(Bio::Sequence.new("MKV", entry_id: "q1"))
        File.read(stdin).should eq(Bio::Sequence.new("MKV", entry_id: "q1").output(:fasta))
        runner.query([Bio::Sequence.new("MKV", entry_id: "a"), Bio::Sequence.new("LLL", entry_id: "b")])
        File.read(stdin).should eq(">a\nMKV\n>b\nLLL\n")
      end
    end

    it "parses the report in the format it asked for" do
      fake_runner(report: "blastp.commented.tsv").query("MKV").map(&.query_id).should eq(["qkin1", "qorphan1", "qrep1"])
      text = fake_runner(:text, report: "blastp.txt").query("MKV")
      text.map(&.format).uniq!.should eq([Bio::Blast::Format::Text])
      text[2].hits[0].hsps.size.should eq(2)
      xml = fake_runner(:xml, report: "blastp.xml").query("MKV")
      xml.map(&.query_id).should eq(["Query_1", "Query_2", "Query_3"])
    end

    it "yields reports as they are parsed" do
      seen = [] of String?
      fake_runner(report: "psiblast.commented.tsv").each_report("MKV") { |report| seen << report.query_def }
      seen.size.should eq(3)
    end

    it "kills the program and re-raises when the block raises" do
      expect_raises(Exception, "stop") do
        fake_runner(report: "blastp.commented.tsv").each_report("MKV") { raise "stop" }
      end
    end
  end

  describe "failures" do
    it "raises Bio::CommandError with BLAST's message for a failed run" do
      runner = fake_runner(status: 2, stderr: "BLAST Database error: No alias or index file found for protein database [proteins]")
      error = expect_raises(Bio::CommandError) { runner.query("MKV") }
      error.exit_status.should eq(2)
      error.stderr.to_s.should contain("No alias or index file found")
      error.command.first.should eq(command_script("fake_blast.sh"))
    end

    it "prefers the failed exit over a parse error of what the program wrote" do
      runner = fake_runner(:text, report: "blastp.tsv", status: 1, stderr: "Error: truncated")
      error = expect_raises(Bio::CommandError) { runner.query("MKV") }
      error.stderr.to_s.should contain("truncated")
    end

    it "raises Bio::ParseError for output it cannot parse after a successful run" do
      error = expect_raises(Bio::ParseError) { fake_runner(:text, report: "blastp.tsv").query("MKV") }
      error.format.should eq("BLAST text")
    end

    it "raises Bio::CommandError for a missing program" do
      runner = Bio::Blast::Runner.new("blastp", db: "x", executable: "/nonexistent/blastp")
      expect_raises(Bio::CommandError, "Could not start program") { runner.query("MKV") }
    end

    it "raises Bio::CommandError#timed_out? when the run takes too long" do
      runner = fake_runner(sleep: 10, timeout: 50.milliseconds)
      error = expect_raises(Bio::CommandError) { runner.query("MKV") }
      error.timed_out?.should be_true
    end
  end

  it "searches with a local BLAST+ when it is installed", tags: "blast" do
    pending!("BLAST+ is not installed (blastp not on PATH)") unless Process.find_executable("blastp")
    runner = Bio::Blast::Runner.new("blastp", subject: fixture_path("blast", "proteins.fa"), options: ["-evalue", "1e-3"])
    reports = runner.query(File.read(fixture_path("blast", "protein_queries.fa")))
    reports.map(&.hits.size).should eq([2, 0, 1])
    reports[0].hits[0].hsps[0].qseq.should_not be_nil
  end
end
