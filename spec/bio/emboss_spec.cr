require "../spec_helper"

# Fixtures in spec/fixtures/emboss are EMBOSS 6.6.0 output on invented
# sequences (see its generate.sh). The runner specs run
# spec/support/command/fake_report.sh, which prints a recorded output; no
# EMBOSS program is needed. BioRuby has no EMBOSS tests.

private def emboss_fixture(name : String) : String
  File.read(fixture_path("emboss", name))
end

private def first_record(name : String) : Bio::Sequence
  Bio::Fasta::Reader.new(IO::Memory.new(emboss_fixture(name))).first.to_biosequence
end

private def fake_env(report : String?, args : String? = nil, stdin : String? = nil, status = 0,
                     stderr : String? = nil) : Hash(String, String?)
  {"FAKE_REPORT" => report.try { |name| fixture_path("emboss", name) }, "FAKE_ARGS" => args, "FAKE_STDIN" => stdin,
   "FAKE_STATUS" => status.to_s, "FAKE_STDERR" => stderr}
end

private def recorded_args(path : String) : Array(String)
  File.read(path).split('\0').tap(&.pop)
end

describe Bio::EMBOSS::PairwiseReport do
  describe "a needle report of two protein alignments" do
    report = Bio::EMBOSS::PairwiseReport.new(emboss_fixture("needle.txt"))
    first, second = report.alignments

    it "reads the report header" do
      {report.program, report.align_format, report.alignments.size}.should eq({"needle", "srspair", 2})
      report.command_line.should eq(%w[needle -asequence protein.fa -bsequence proteins.fa -gapopen 10 -gapextend 0.5 -auto -stdout])
      (report.rundate.should_not be_nil).should match(/\A\w{3} +\d+ \w{3} \d{4} \d\d:\d\d:\d\d\z/)
    end

    it "reads each alignment's statistics" do
      {first.name1, first.name2, first.matrix, first.gap_penalty, first.extend_penalty}
        .should eq({"protA", "protB1", "EBLOSUM62", 10.0, 0.5})
      {first.length, first.identity, first.similarity, first.gaps, first.score}.should eq({131, 96, 101, 15, 470.5})
      {second.name2, second.length, second.identity, second.score}.should eq({"protB2", 160, 59, 133.0})
    end

    it "joins the aligned lines column for column" do
      first.seq1.should start_with("MQ----ACACVTDIPCGIVVIDYVMQEV--FDMKYWRYDLEDPRVMDLYC")
      first.seq2.should start_with("MQKNRFACACVTDIPCGIVVIFYVQAETPPYDMKYWRYDLEQPRVMDL-C")
      first.markup.should start_with("||    |||||||||||||||.||..|.  :||||||||||.|||||| |")
      {first.seq1.size, first.seq2.size, first.markup.size}.should eq({131, 131, 131})
      first.markup.count('|').should eq(first.identity)
      first.markup.count(&.in?('|', ':')).should eq(first.similarity)
      {first.seq1.count('-') + first.seq2.count('-')}.should eq({first.gaps})
    end

    it "reads one-based positions and gives zero-based spans" do
      {first.start1, first.end1, first.start2, first.end2}.should eq({1, 120, 1, 127})
      {first.span1, first.span2}.should eq({Bio::Span.new(0, 120), Bio::Span.new(0, 127)})
      {second.end1, second.end2}.should eq({120, 149})
      first.seq1.delete('-').should eq(first_record("protein.fa").seq)
    end

    it "converts an alignment to a Bio::Alignment" do
      alignment = first.to_alignment
      {alignment.names, alignment.length, alignment.aligned?}.should eq({["protA", "protB1"], 131, true})
    end
  end

  it "reads the pair format" do
    report = Bio::EMBOSS::PairwiseReport.new(emboss_fixture("needle.pair.txt"))
    report.align_format.should eq("pair")
    report.alignments.map { |a| {a.name2, a.identity, a.end2} }.should eq([{"dnaB1", 132, 179}, {"dnaB2", 113, 161}])
  end

  it "reads lines of gaps only, which repeat the previous position" do
    alignment = Bio::EMBOSS::PairwiseReport.new(emboss_fixture("needle.endgaps.txt")).alignments.first
    {alignment.start1, alignment.end1, alignment.start2, alignment.end2}.should eq({1, 30, 1, 150})
    alignment.seq1.should eq("-" * 120 + first_record("dna.fa").seq[-30..])
    alignment.span1.should eq(Bio::Span.new(0, 30))
  end

  it "reads local alignments from water" do
    report = Bio::EMBOSS::PairwiseReport.new(emboss_fixture("water.txt"))
    report.program.should eq("water")
    first = report.alignments.first
    {first.start1, first.end1, first.start2, first.end2, first.score}.should eq({1, 148, 1, 174, 476.0})
    full = first_record("dna.fa").seq
    first.seq1.delete('-').should eq(full[first.span1.to_range])
  end

  describe "malformed reports" do
    it "raises without an alignment" do
      error = expect_raises(Bio::ParseError, "No alignment") { Bio::EMBOSS::PairwiseReport.new("# Program: needle\n") }
      error.format.should eq("EMBOSS pair")
    end

    it "raises for positions that do not match the residues, with the line" do
      text = emboss_fixture("needle.txt")
      error = expect_raises(Bio::ParseError, "protA line ends at 45, not 44") do
        Bio::EMBOSS::PairwiseReport.new(text.sub("MQ----ACACVTDIPCGIVVIDYVMQEV--FDMKYWRYDLEDPRVMDLYC     44", "MQ----ACACVTDIPCGIVVIDYVMQEV--FDMKYWRYDLEDPRVMDLYC     45"))
      end
      error.line_number.should eq(33)
      expect_raises(Bio::ParseError, "protB1 continues at 51, not 50") do
        Bio::EMBOSS::PairwiseReport.new(text.sub("protB1            50 ALFP", "protB1            51 ALFP"))
      end
      expect_raises(Bio::ParseError, "should repeat position 120") do
        Bio::EMBOSS::PairwiseReport.new(text.sub("protA            120 ----------    120", "protA            121 ----------    121"))
      end
    end

    it "raises for malformed lines and missing names" do
      text = emboss_fixture("needle.txt")
      expect_raises(Bio::ParseError, "Expected name, start, residues, and end") { Bio::EMBOSS::PairwiseReport.new(text.sub("protB1             1 MQKNRF", "protB1               MQKNRF")) }
      expect_raises(Bio::ParseError, "Sequence lines differ in length") { Bio::EMBOSS::PairwiseReport.new(text.sub("MQKNRFACACVTDIPCGIVVIFYVQAETPPYDMKYWRYDLEQPRVMDL-C     49", "MQKNRFACACVTDIPCGIVVIFYVQAETPPYDMKYWRYDLEQPRVMDLC     49")) }
      expect_raises(Bio::ParseError, "without a second sequence name") { Bio::EMBOSS::PairwiseReport.new(text.sub("# 2: protB1", "# two: protB1")) }
      expect_raises(Bio::ParseError, "Invalid number") { Bio::EMBOSS::PairwiseReport.new(text.sub("# Score: 470.5", "# Score: high")) }
    end
  end
end

describe Bio::EMBOSS do
  it "builds commands as argument arrays with -auto and -stdout" do
    Bio::EMBOSS.command("seqret", ["-sequence", "my file.fa"]).should eq(["seqret", "-sequence", "my file.fa", "-auto", "-stdout"])
    Bio::EMBOSS.command("needle", executable: "/opt/emboss/bin/needle").first.should eq("/opt/emboss/bin/needle")
  end

  it "rejects bad program names, reserved options, and addresses that look like options" do
    ["", "Needle", "needle;rm", "../needle", "-h"].each do |name|
      expect_raises(ArgumentError, "Invalid EMBOSS program name") { Bio::EMBOSS.command(name) }
    end
    Bio::EMBOSS::RESERVED_OPTIONS.each do |option|
      expect_raises(ArgumentError, "Option #{option} is set by Bio::EMBOSS.run") { Bio::EMBOSS.command("seqret", [option]) }
    end
    expect_raises(ArgumentError, "Invalid sequence address \"-help\"") { Bio::EMBOSS.seqret("-help") }
    expect_raises(ArgumentError, "Invalid frame") { Bio::EMBOSS.transeq(Bio::Sequence.new("ATG"), frame: "7") }
  end

  it "runs a program with literal arguments and returns its output" do
    with_tempdir do |dir|
      args = File.join(dir, "args")
      env = fake_env("seqret.embl", args: args)
      output = Bio::EMBOSS.run("seqret", ["-sequence", "dnas.fa; touch #{dir}/pwned", "-osformat", "embl"],
        executable: command_script("fake_report.sh"), env: env)
      output.should eq(emboss_fixture("seqret.embl"))
      recorded_args(args).should eq(["-sequence", "dnas.fa; touch #{dir}/pwned", "-osformat", "embl", "-auto", "-stdout"])
      File.exists?(File.join(dir, "pwned")).should be_false
    end
  end

  it "retrieves entries with seqret and entret" do
    with_tempdir do |dir|
      args = File.join(dir, "args")
      Bio::EMBOSS.seqret("embl:X65923", executable: command_script("fake_report.sh"), env: fake_env("dna.fa", args: args))
        .should eq(emboss_fixture("dna.fa"))
      recorded_args(args).should eq(["-sequence", "embl:X65923", "-auto", "-stdout"])
      Bio::EMBOSS.entret("embl:X65923", executable: command_script("fake_report.sh"), env: fake_env("seqret.embl", args: args))
      recorded_args(args).should eq(["-sequence", "embl:X65923", "-auto", "-stdout"])
    end
  end

  it "converts sequences with seqret through standard input" do
    with_tempdir do |dir|
      args, stdin = File.join(dir, "args"), File.join(dir, "stdin")
      sequence = first_record("dna.fa")
      Bio::EMBOSS.seqret(sequence, format: "embl", executable: command_script("fake_report.sh"),
        env: fake_env("seqret.embl", args: args, stdin: stdin))
      recorded_args(args).should eq(["-sequence", "stdin", "-osformat", "embl", "-auto", "-stdout"])
      File.read(stdin).should eq(sequence.output(:fasta))
    end
  end

  it "parses revseq output, which matches bio-crystal's reverse complement" do
    dna = first_record("dna.fa")
    reversed = Bio::EMBOSS.revseq(dna, executable: command_script("fake_report.sh"), env: fake_env("revseq.fa"))
    reversed.size.should eq(1)
    {reversed.first.entry_id, reversed.first.definition}.should eq({"dnaA", "dnaA Reversed: invented DNA"})
    reversed.first.seq.should eq(Bio::Sequence::NA.new(dna.seq).reverse_complement.to_s.upcase)
  end

  it "parses transeq output, which matches bio-crystal's six-frame translation" do
    dna = first_record("dna.fa")
    with_tempdir do |dir|
      args = File.join(dir, "args")
      frames = Bio::EMBOSS.transeq(dna, frame: "6", executable: command_script("fake_report.sh"), env: fake_env("transeq.fa", args: args))
      recorded_args(args).should eq(["-sequence", "stdin", "-frame", "6", "-table", "1", "-osformat", "fasta", "-auto", "-stdout"])
      frames.map(&.entry_id).should eq(%w[dnaA_1 dnaA_2 dnaA_3 dnaA_4 dnaA_5 dnaA_6])
      na = Bio::Sequence::NA.new(dna.seq)
      (1..3).each { |frame| frames[frame - 1].seq.rstrip('X').should eq(na.translate(frame).to_s.upcase) }
    end
  end

  it "aligns with needle and water and parses the report" do
    with_tempdir do |dir|
      args = File.join(dir, "args")
      report = Bio::EMBOSS.needle("protein.fa", "proteins.fa", executable: command_script("fake_report.sh"), env: fake_env("needle.txt", args: args))
      report.alignments.size.should eq(2)
      recorded_args(args).should eq(%w[-asequence protein.fa -bsequence proteins.fa -gapopen 10 -gapextend 0.5 -auto -stdout])
      Bio::EMBOSS.water("dna.fa", "dnas.fa", ["-gapopen", "5"], executable: command_script("fake_report.sh"),
        env: fake_env("water.txt", args: args)).program.should eq("water")
      recorded_args(args).should eq(%w[-asequence dna.fa -bsequence dnas.fa -gapopen 5 -gapextend 0.5 -auto -stdout])
    end
  end

  it "raises CommandError with EMBOSS's message, and ParseError for output that is not a report" do
    error = expect_raises(Bio::CommandError, "exit status 1") do
      Bio::EMBOSS.seqret("nofile.fa", executable: command_script("fake_report.sh"),
        env: fake_env(nil, status: 1, stderr: "Error: Unable to read sequence 'nofile.fa'"))
    end
    (error.stderr.should_not be_nil).should contain("Unable to read sequence")
    expect_raises(Bio::ParseError) { Bio::EMBOSS.needle("a", "b", executable: command_script("fake_report.sh"), env: fake_env("dna.fa")) }
  end
end
