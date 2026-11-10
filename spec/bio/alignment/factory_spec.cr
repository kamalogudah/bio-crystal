require "../../spec_helper"

# The factories run spec/support/command/fake_aligner.sh, which records its
# arguments and input file and writes a recorded alignment where each
# program would; no alignment program is needed.

private def sequences : Array(Bio::Sequence)
  [Bio::Sequence.new("MKVLAAGIVALLLAAG", entry_id: "seqA", definition: "invented protein A"),
   Bio::Sequence.new("MKVIAAGVSALLLAAG", entry_id: "seqB"),
   Bio::Sequence.new("MKVLAAGIVSALLAAG", entry_id: "seqC")]
end

private def recorded_args(path : String) : Array(String)
  File.read(path).split('\0').tap(&.pop)
end

private def fake_env(dir : String, report : String, **extra) : Hash(String, String?)
  env = {"FAKE_REPORT" => fixture_path("alignment_tools", report), "FAKE_ARGS" => File.join(dir, "args"),
         "FAKE_INPUT" => File.join(dir, "input"), "FAKE_PWD" => File.join(dir, "pwd")} of String => String?
  extra.each { |key, value| env[key.to_s] = value }
  env
end

private EXPECTED = ["MKVLAAGIV-ALLLAAG", "MKVIAAG-VSALLLAAG", "MKVLAAGIVSALL-AAG"]

describe Bio::Alignment::Factory do
  it "runs MAFFT on a FASTA file of the sequences and reads standard output" do
    with_tempdir do |dir|
      mafft = Bio::MAFFT.new(["--auto"], executable: command_script("fake_aligner.sh"),
        env: fake_env(dir, "aligned.fa", FAKE_IN: "last"))
      result = mafft.query(sequences)
      result.alignment.to_a.map(&.seq).should eq(EXPECTED)
      result.alignment.names.first.should eq("seqA invented protein A")
      result.output.should eq(File.read(fixture_path("alignment_tools", "aligned.fa")))
      args = recorded_args(File.join(dir, "args"))
      args[0].should eq("--auto")
      args.size.should eq(2)
      File.read(File.join(dir, "input")).should eq(sequences.join(&.output(:fasta)))
      Dir.exists?(File.dirname(args[1])).should be_false
      File.read(File.join(dir, "pwd")).strip.should eq(File.dirname(args[1]))
    end
  end

  it "runs ClustalW with its file options and reads the .aln it writes" do
    with_tempdir do |dir|
      clustalw = Bio::ClustalW.new(["-type=protein"], executable: command_script("fake_aligner.sh"),
        env: fake_env(dir, "tcoffee.aln", FAKE_IN_PREFIX: "-infile=", FAKE_OUT_PREFIX: "-outfile="))
      clustalw.align(sequences).to_a.map(&.seq).should eq(EXPECTED)
      args = recorded_args(File.join(dir, "args"))
      args[0].should eq("-align")
      args[1].should start_with("-infile=")
      args[2].should start_with("-outfile=")
      args[3..].should eq(["-output=clustal", args[4], "-type=protein"])
      args[4].should start_with("-newtree=")
      File.read(File.join(dir, "input")).should start_with(">seqA invented protein A\n")
    end
  end

  it "runs MUSCLE 5 and MUSCLE 3 command lines" do
    with_tempdir do |dir|
      env = fake_env(dir, "aligned.fa", FAKE_IN_OPTION: "-align", FAKE_OUT_OPTION: "-output")
      Bio::Muscle.new(executable: command_script("fake_aligner.sh"), env: env).align(sequences).size.should eq(3)
      args = recorded_args(File.join(dir, "args"))
      {args[0], args[2]}.should eq({"-align", "-output"})
      legacy = Bio::Muscle.new(["-maxiters", "2"], legacy: true, executable: command_script("fake_aligner.sh"),
        env: fake_env(dir, "aligned.fa", FAKE_IN_OPTION: "-in", FAKE_OUT_OPTION: "-out"))
      legacy.legacy?.should be_true
      legacy.align(sequences).size.should eq(3)
      args = recorded_args(File.join(dir, "args"))
      {args[0], args[1], args[3], args[5], args[6]}.should eq({"-quiet", "-in", "-out", "-maxiters", "2"})
    end
  end

  it "runs ProbCons and T-Coffee" do
    with_tempdir do |dir|
      Bio::Probcons.new(["-c", "2"], executable: command_script("fake_aligner.sh"),
        env: fake_env(dir, "aligned.fa", FAKE_IN: "last")).align(sequences).to_a.map(&.seq).should eq(EXPECTED)
      recorded_args(File.join(dir, "args"))[0, 2].should eq(["-c", "2"])
      tcoffee = Bio::Tcoffee.new(["-mode=quickaln"], executable: command_script("fake_aligner.sh"),
        env: fake_env(dir, "tcoffee.aln", FAKE_IN: "first", FAKE_OUT_PREFIX: "-outfile="))
      tcoffee.align(sequences).to_a.map(&.seq).should eq(EXPECTED)
      args = recorded_args(File.join(dir, "args"))
      args[1].should eq("-output=clustalw_aln")
      args.last.should eq("-mode=quickaln")
    end
  end

  it "aligns FASTA text and a FASTA file" do
    with_tempdir do |dir|
      mafft = Bio::MAFFT.new(executable: command_script("fake_aligner.sh"), env: fake_env(dir, "aligned.fa", FAKE_IN: "last"))
      mafft.query(">x\nMKV\n").alignment.size.should eq(3)
      File.read(File.join(dir, "input")).should eq(">x\nMKV\n")
      path = File.join(dir, "in put.fa")
      File.write(path, ">y\nMKV\n")
      mafft.query_by_filename(path).alignment.size.should eq(3)
      recorded_args(File.join(dir, "args")).should eq([path])
      expect_raises(ArgumentError, /Invalid file name "-v"/) { mafft.query_by_filename("-v") }
    end
  end

  it "rejects options each program reserves" do
    expect_raises(ArgumentError, /Option --clustalout is set by Bio::MAFFT/) { Bio::MAFFT.new(["--clustalout"]) }
    expect_raises(ArgumentError, /Option -OUTFILE=x.aln is set by Bio::ClustalW/) { Bio::ClustalW.new(["-OUTFILE=x.aln"]) }
    expect_raises(ArgumentError, /Option -out is set by Bio::Muscle/) { Bio::Muscle.new(["-out", "x"]) }
    expect_raises(ArgumentError, /Option -clustalw is set by Bio::Probcons/) { Bio::Probcons.new(["-clustalw"]) }
    expect_raises(ArgumentError, /Option -outfile=x is set by Bio::Tcoffee/) { Bio::Tcoffee.new(["-outfile=x"]) }
    Bio::ClustalW.new(["-gapopen=10"]).executable.should eq("clustalw2")
  end

  it "raises CommandError for a failed run and ParseError for missing or bad output" do
    with_tempdir do |dir|
      failing = Bio::MAFFT.new(executable: command_script("fake_aligner.sh"),
        env: fake_env(dir, "aligned.fa", FAKE_STATUS: "1", FAKE_STDERR: "mafft: bad input"))
      expect_raises(Bio::CommandError, /bad input/) { failing.align(sequences) }
      silent = Bio::ClustalW.new(executable: command_script("fake_aligner.sh"), env: {"FAKE_REPORT" => nil} of String => String?)
      expect_raises(Bio::ParseError, /wrote no alignment file/) { silent.align(sequences) }
      wrong = Bio::MAFFT.new(executable: command_script("fake_aligner.sh"), env: fake_env(dir, "tcoffee.aln"))
      expect_raises(Bio::ParseError, /Text before the first '>'/) { wrong.align(sequences) }
    end
  end

  it "keeps standard error as the log" do
    with_tempdir do |dir|
      mafft = Bio::MAFFT.new(executable: command_script("fake_aligner.sh"),
        env: fake_env(dir, "aligned.fa", FAKE_STDERR: "nthread = 0"))
      mafft.query(sequences).log.should eq("nthread = 0\n")
    end
  end
end
