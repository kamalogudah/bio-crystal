require "../../spec_helper"

# The runners run spec/support/command/fake_paml.sh, which copies a recorded
# report to the outfile its control file names; no PAML program is needed.

private def fake_env(report : String? = "codeml-m0m3.txt", **options) : Hash(String, String?)
  env = {} of String => String?
  env["FAKE_PAML_REPORT"] = report.try { |name| fixture_path("paml", name) }
  options.each { |key, value| env["FAKE_PAML_#{key.to_s.upcase}"] = value.to_s }
  env
end

private def codon_alignment : Bio::Alignment
  phylip = File.read_lines(fixture_path("paml", "codons.phy")).reject(&.blank?)[1..]
  Bio::Alignment.new(phylip.map { |line| {line.split[0], line.split[1]} })
end

describe Bio::PAML::Runner do
  it "writes the alignment, tree, and control file, and parses the outfile" do
    with_tempdir do |dir|
      control, files = File.join(dir, "control"), File.join(dir, "files")
      codeml = Bio::PAML::Codeml.new({"NSsites" => [0, 3], "seqtype" => 1},
        executable: command_script("fake_paml.sh"), env: fake_env(control: control, files: files))
      tree = Bio::Newick.parse("((((alpha,beta),gamma),delta),epsilon,zeta);")
      report = codeml.query(codon_alignment, tree)
      report.descr.should eq("M0-3")

      written = Bio::PAML::Control.parse(File.read(control))
      {written["seqfile"], written["treefile"], written["outfile"], written["NSsites"], written["seqtype"]}
        .should eq({"seqfile.txt", "treefile.txt", "outfile.txt", "0 3", "1"})
      written.keys.first(3).should eq(%w[noisy verbose runmode])
      File.read_lines(files).sort!.should eq(%w[control.ctl seqfile.txt treefile.txt])
      (codeml.result.should_not be_nil).stdout.should eq("fake PAML\n")
    end
  end

  it "writes PAML's sequential format and a tree file" do
    alignment = Bio::Alignment.new([{"seq one", "ATGAAA"}, {"two", "ATG---"}])
    Bio::PAML::Runner.sequential(alignment).should eq("  2  6\n\nseq one  ATGAAA\ntwo  ATG---\n")
    tree = Bio::Newick.parse("((a:0.1,b:0.2)95:0.3,c:0.4);", internal_labels: :support)
    Bio::PAML::Runner.tree_file(tree).should eq("  3  1\n\n((a,b),c);\n")
    marked = Bio::Newick.parse("((a,b)'#1',c);")
    Bio::PAML::Runner.tree_file(marked).should eq("  3  1\n\n((a,b)#1,c);\n")
  end

  it "rejects alignments PAML cannot read" do
    expect_raises(ArgumentError, "rows differ in length") { Bio::PAML::Runner.sequential(Bio::Alignment.new([{"a", "ATG"}, {"b", "AT"}])) }
    expect_raises(ArgumentError, "cannot be written for PAML") { Bio::PAML::Runner.sequential(Bio::Alignment.new([{"a  b", "ATG"}])) }
    expect_raises(ArgumentError, "cannot be written for PAML") { Bio::PAML::Runner.sequential(Bio::Alignment.new([{" a", "ATG"}])) }
  end

  it "keeps the other files the program writes, such as rates" do
    baseml = Bio::PAML::Baseml.new(executable: command_script("fake_paml.sh"),
      env: fake_env("baseml.txt", rates: fixture_path("paml", "baseml.rates")))
    baseml.query(codon_alignment, "  6  1\n\n((((alpha,beta),gamma),delta),epsilon,zeta);\n").kappa.should eq(3.07499)
    Bio::PAML::Rates.new((baseml.result.should_not be_nil).files["rates"]).size.should eq(390)
  end

  it "runs yn00 without a tree" do
    yn00 = Bio::PAML::Yn00.new(executable: command_script("fake_paml.sh"), env: fake_env("yn00.txt"))
    yn00.query(File.read(fixture_path("paml", "codons.phy"))).names.size.should eq(6)
    yn00.parameters["weighting"].should eq("0")
  end

  it "writes aa_rates as the aaRatefile" do
    with_tempdir do |dir|
      control = File.join(dir, "control")
      codeml = Bio::PAML::Codeml.new(executable: command_script("fake_paml.sh"), env: fake_env("aaml.txt", control: control))
      codeml.query(codon_alignment, nil, "matrix text").models.first.alpha.should eq(0.23556)
      Bio::PAML::Control.parse(File.read(control))["aaRatefile"].should eq("aaRatefile.txt")
    end
  end

  it "makes an existing relative seqfile absolute" do
    with_tempdir do |dir|
      control = File.join(dir, "control")
      Dir.cd(File.dirname(fixture_path("paml", "codons.phy"))) do
        codeml = Bio::PAML::Codeml.new({"seqfile" => "codons.phy"}, executable: command_script("fake_paml.sh"),
          env: fake_env(control: control))
        codeml.query_by_string
      end
      Bio::PAML::Control.parse(File.read(control))["seqfile"].should eq(fixture_path("paml", "codons.phy"))
    end
  end

  it "raises CommandError when the program fails or writes no outfile" do
    codeml = Bio::PAML::Codeml.new(executable: command_script("fake_paml.sh"), env: fake_env(status: 1, stderr: "Error: bad seqfile"))
    error = expect_raises(Bio::CommandError, "exit status 1") { codeml.query(codon_alignment) }
    (error.stderr.should_not be_nil).should contain("Error: bad seqfile")
    silent = Bio::PAML::Codeml.new(executable: command_script("fake_paml.sh"), env: fake_env(nil))
    expect_raises(Bio::CommandError, "codeml wrote no outfile") { silent.query(codon_alignment) }
    missing = Bio::PAML::Codeml.new(executable: "/nonexistent/codeml")
    expect_raises(Bio::CommandError) { missing.query(codon_alignment) }
  end

  it "raises ParseError for an outfile that is not a report" do
    codeml = Bio::PAML::Codeml.new(executable: command_script("fake_paml.sh"), env: fake_env("species.tree"))
    expect_raises(Bio::ParseError, "No model or TREE # section") { codeml.query(codon_alignment) }
  end

  it "leaves no temporary directory behind" do
    before = Dir.children(Dir.tempdir).count(&.starts_with?("bio-paml"))
    Bio::PAML::Codeml.new(executable: command_script("fake_paml.sh"), env: fake_env).query(codon_alignment)
    Dir.children(Dir.tempdir).count(&.starts_with?("bio-paml")).should eq(before)
  end

  it "runs a control file as it is" do
    Bio::PAML::Codeml.new(executable: command_script("argv.sh")).run("my control.ctl").should contain("my control.ctl")
    Bio::PAML::Codeml.new.command("x.ctl").should eq(["codeml", "x.ctl"])
  end
end
