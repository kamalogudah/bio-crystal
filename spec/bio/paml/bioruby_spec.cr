require "../../spec_helper"

# Cases of BioRuby's test/unit/bio/appl/paml/test_codeml.rb and
# test/unit/bio/appl/paml/codeml/test_{rates,report,report_single}.rb,
# restated on the BioRuby files imported into spec/fixtures/paml/bioruby (see
# LICENSES/coverage.md#paml).

private def bioruby_paml(name : String) : String
  File.read(fixture_path("paml", "bioruby", name))
end

describe "BioRuby test_codeml.rb" do
  describe "TestCodemlInitialize" do
    it "runs codeml by default, or the program it is given" do
      Bio::PAML::Codeml.new.executable.should eq("codeml")
      Bio::PAML::Codeml.new(executable: "echo").executable.should eq("echo")
    end

    it "sets parameters over the defaults" do
      codeml = Bio::PAML::Codeml.new({"test" => "value"})
      codeml.parameters["test"].should eq("value")
      codeml.parameters["model"].should eq("2")
    end
  end

  describe "TestCodeml" do
    it "replaces parameters" do
      codeml = Bio::PAML::Codeml.new
      codeml.parameters["verbose"] = 1
      codeml.parameters["verbose"].should eq("1")
    end

    it "loads parameters from text (load_parameters)" do
      Bio::PAML::Control.parse(" seqfile = test.aa \n verbose = 1 \n").to_h
        .should eq({"seqfile" => "test.aa", "verbose" => "1"})
    end

    it "starts from the defaults without changing them" do
      codeml = Bio::PAML::Codeml.new
      codeml.parameters.should eq(Bio::PAML::Codeml::DEFAULTS)
      codeml.parameters["only_for_test"] = "this_is_test"
      codeml.parameters.should_not eq(Bio::PAML::Codeml::DEFAULTS)
      Bio::PAML::Codeml::DEFAULTS["only_for_test"]?.should be_nil
    end

    it "dumps parameters (dump_parameters)" do
      Bio::PAML::Control.new(seqfile: "test.aa", verbose: "1").to_s.should eq("seqfile = test.aa\nverbose = 1\n")
    end
  end

  describe "TestCodemlControlGeneration" do
    it "writes a control file with the expected parameters" do
      with_tempdir do |dir|
        path = File.join(dir, "codeml.ctl")
        control = Bio::PAML::Codeml.new({"model" => 1, "fix_kappa" => 1, "aaRatefile" => File.join(dir, "wag.dat"),
                                         "seqfile" => File.join(dir, "abglobin.aa"), "outfile" => File.join(dir, "out")}).parameters
        control.write(path)
        File.size(path).should be > 0
        produced = File.read_lines(path).to_h { |line| {line.split(" = ")[0], line.split(" = ")[1]} }
        {produced["seqfile"], produced["fix_kappa"], produced["model"]}.should eq({File.join(dir, "abglobin.aa"), "1", "1"})
      end
    end
  end

  describe "TestControlFileUsage" do
    it "loads the parameters of a control file" do
      control = Bio::PAML::Control.parse(bioruby_paml("control_file.txt"))
      {control["seqfile"], control["fix_kappa"], control["model"]}.should eq({"abglobin.aa", "1", "1"})
    end
  end

  describe "TestExpectedErrorsThrown" do
    it "raises if no sequence file is given" do
      codeml = Bio::PAML::Codeml.new(Bio::PAML::Control.parse(bioruby_paml("control_file.txt")), executable: "echo")
      codeml.parameters["seqfile"] = nil
      expect_raises(ArgumentError, "No sequence file") { codeml.query_by_string }
    end
  end
end

describe "BioRuby test_rates.rb" do
  rates = Bio::PAML::Rates.new(bioruby_paml("rates"))

  it "reads the first position" do
    {rates.first.data, rates.first.rate, rates.first.freq}.should eq({"***M", 1.0, 1})
  end

  it "reads the hundred and fiftieth position" do
    {rates[150].data, rates[150].rate, rates[150].freq}.should eq({"GGGG", 0.828, 8})
  end

  it "reads the last position" do
    {rates.last.data, rates.last.rate, rates.last.freq}.should eq({"PHPP", 1.752, 1})
  end
end

describe "BioRuby codeml/test_report.rb" do
  describe "M0 and M3 (TestCodemlReportM0M3)" do
    report = Bio::PAML::Codeml::Report.new(bioruby_paml("results0-3.txt"))
    m0, m3 = report.models

    it "reads both models and the general information" do
      report.models.map(&.name).should eq(["M0", "M3"])
      {report.num_sequences, report.num_codons, report.descr}.should eq({6, 134, "M0-3"})
      report.significant.should be_true
    end

    it "keeps the raw header and footer" do
      (report.header =~ /seed/).should eq(1)
      ((report.footer.should_not be_nil) =~ /Bayes/).should eq(16)
    end

    it "reads M0 (TestCodemlModelM0M3)" do
      {m0.tree_length, m0.lnl, m0.omega, m0.kappa, m0.alpha}.should eq({1.90227, -1125.800375, 0.58589, 2.14311, nil})
      m0.tree_newick.should eq("((((PITG_23265T0: 0.000004, PITG_23253T0: 0.400074): 0.000004, PITG_23257T0: 0.952614): " \
                               "0.000004, PITG_23264T0: 0.445507): 0.000004, PITG_23267T0: 0.011814, PITG_23293T0: 0.092242);")
      m0.to_s.should contain("one-ratio")
    end

    it "reads M3" do
      m3.lnl.should eq(-1070.964046)
      m3.classes.size.should eq(3)
      {m3.classes[0].w, m3.classes[0].p}.should eq({0.00928, 0.56413})
      m3.tree_newick.should eq("((((PITG_23265T0: 0.000004, PITG_23253T0: 0.762597): 0.000004, PITG_23257T0: 2.721710): " \
                               "0.000004, PITG_23264T0: 0.924326): 0.014562, PITG_23267T0: 0.000004, PITG_23293T0: 0.237433);")
      m3.to_s.should contain("discrete")
    end

    it "reads the naive empirical Bayes sites (TestCodemlPositiveSiteM0M3)" do
      sites = report.nb_sites.should_not be_nil
      sites.size.should eq(44)
      sites[0].to_a.should eq({17, "I", 0.988, 3.293})
      codon = sites[0]
      {codon.position, codon.probability, codon.omega, codon.p, codon.w}.should eq({17, 0.988, 3.293, 0.988, 3.293})
    end

    it "draws the graphs (TestCodemlPositiveSitesM0M3)" do
      (report.nb_sites.should_not be_nil).graph[0..32].should eq("                **    *       * *")
      (report.nb_sites.should_not be_nil).graph_omega[0..32].should eq("                3*    6       6 2")
    end
  end

  describe "M7 and M8 (TestCodemlReportM7M8)" do
    report = Bio::PAML::Codeml::Report.new(bioruby_paml("results7-8.txt"))

    it "reads both models" do
      report.models.map(&.name).should eq(["M7", "M8"])
      report.significant.should be_true
    end

    it "reads the naive and Bayes empirical Bayes sites" do
      (report.nb_sites.should_not be_nil).size.should eq(10)
      sites = report.sites.should_not be_nil
      sites.size.should eq(30)
      sites[0].to_a.should eq({17, "I", 0.672, 2.847})
      sites.graph[0..32].should eq("                **    *       * *")
      sites.graph_omega[0..32].should eq("                24    3       3 2")
    end
  end
end

describe "BioRuby codeml/test_report_single.rb" do
  report = Bio::PAML::Codeml::Report.new(bioruby_paml("output.txt"))

  it "reads the single model of an old aaml report" do
    report.tree_log_likelihood.should eq(-1817.465211)
    report.tree_length.should eq(0.77902)
    report.alpha.should eq(0.58871)
    report.tree.should eq("(((rabbit: 0.082889, rat: 0.187866): 0.038008, human: 0.055050): 0.033639, " \
                          "goat-cow: 0.096992, marsupial: 0.284574);")
  end
end
