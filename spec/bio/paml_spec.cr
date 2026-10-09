require "../spec_helper"

# Reports in spec/fixtures/paml are PAML 4.10.10 output on an invented codon
# alignment (see its generate.sh); the BioRuby fixtures are in
# spec/bio/paml/bioruby_spec.cr.

private def paml_fixture(name : String) : String
  File.read(fixture_path("paml", name))
end

private def codeml(name : String) : Bio::PAML::Codeml::Report
  Bio::PAML::Codeml::Report.new(paml_fixture(name))
end

describe Bio::PAML::Control do
  it "writes options in the order they were set, one per line" do
    control = Bio::PAML::Control.new(seqfile: "codons.phy", NSsites: [0, 3], omega: 0.4, fix_alpha: true)
    control["Small_Diff"] = 0.5e-6
    control["omega"] = 1.5
    control.to_s.should eq("seqfile = codons.phy\nNSsites = 0 3\nomega = 1.5\nfix_alpha = 1\nSmall_Diff = 5.0e-7\n")
    control.keys.should eq(%w[seqfile NSsites omega fix_alpha Small_Diff])
  end

  it "builds from a hash, removes options set to nil, and merges" do
    control = Bio::PAML::Control.new({"model" => 0, "aaRatefile" => "wag.dat", "fix_kappa" => false})
    control["aaRatefile"] = nil
    control.to_h.should eq({"model" => "0", "fix_kappa" => "0"})
    control.merge!(Bio::PAML::Control.new(model: 2, clock: 1))
    control.to_s.should eq("model = 2\nfix_kappa = 0\nclock = 1\n")
    control.delete("clock").should eq("1")
    control["clock"]?.should be_nil
  end

  it "reads its own output back as the same options" do
    control = Bio::PAML::Control.new(seqfile: "/data/my-codons.phy", NSsites: [0, 1, 2, 3, 7, 8], kappa: 2, Small_Diff: 1e-6)
    Bio::PAML::Control.parse(control.to_s).should eq(control)
  end

  it "rejects values that would break the file or hide another option" do
    control = Bio::PAML::Control.new
    ["my file.phy", "a*b", "a=b", "x\nnoisy = 9", "", "tab\there", "nul\0"].each do |value|
      expect_raises(ArgumentError, "Invalid value for seqfile") { control["seqfile"] = value }
    end
    expect_raises(ArgumentError, "Invalid value for kappa") { control["kappa"] = Float64::NAN }
    expect_raises(ArgumentError, "Invalid value for kappa") { control["kappa"] = Float64::INFINITY }
    expect_raises(ArgumentError, "Empty list for NSsites") { control["NSsites"] = [] of Int32 }
    ["", "1abc", "seq file", "a=b", "seqfile*"].each do |key|
      expect_raises(ArgumentError, "Invalid option name") { control[key] = 1 }
    end
    control.empty?.should be_true
  end

  it "parses control files with comments, spacing, and repeated keys" do
    control = Bio::PAML::Control.parse(<<-CTL)
            seqfile = codons.phy   * the alignment
      * a whole-line comment

      NSsites=0   1  2
      model = 0
      model = 2 * the last one wins
      CTL
    control.to_h.should eq({"seqfile" => "codons.phy", "NSsites" => "0 1 2", "model" => "2"})
  end

  it "reads the control file generate.sh wrote for codeml" do
    control = Bio::PAML::Control.parse(paml_fixture("codeml.ctl"))
    control["outfile"].should eq("codeml-m0m3.txt")
    control["NSsites"].should eq("0 3")
    control["Small_Diff"].should eq(".5e-6")
    control.size.should eq(25)
  end

  it "raises ParseError for malformed lines" do
    error = expect_raises(Bio::ParseError, "Expected key = value") { Bio::PAML::Control.parse("seqfile = a\nnoisy 0\n") }
    {error.format, error.line_number, error.byte_offset}.should eq({"PAML control", 2, 12})
    expect_raises(Bio::ParseError, "Invalid option name \"1x\"") { Bio::PAML::Control.parse("1x = 2\n") }
    expect_raises(Bio::ParseError, "Option seqfile has no value") { Bio::PAML::Control.parse("seqfile = * none\n") }
  end
end

describe Bio::PAML::Codeml::Report do
  describe "two site models (M0 and M3)" do
    report = codeml("codeml-m0m3.txt")
    m0, m3 = report.models

    it "reads the header" do
      {report.program, report.version, report.num_sequences, report.num_sites, report.num_codons}
        .should eq({"CODONML", "4.10.10, 29 Jan 2026", 6, 130, 130})
      report.header.should start_with("CODONML (in paml version 4.10.10")
      report.descr.should eq("M0-3")
    end

    it "reads each model's likelihood, tree, and parameters" do
      {m0.number, m0.name, m0.description, m0.lnl, m0.ntime, m0.np}.should eq({0, "M0", "one-ratio", -1789.113926, 9, 11})
      {m0.tree_length, m0.kappa, m0.omega, m0.alpha}.should eq({2.847778, 2.24952, 0.53444, nil})
      {m0.tree_length_dn, m0.tree_length_ds}.should eq({0.7693, 1.4395})
      m0.tree_newick.should eq("((((alpha: 0.225458, beta: 0.391617): 0.177235, gamma: 0.649094): 0.106592, " \
                               "delta: 0.370831): 0.072699, epsilon: 0.388907, zeta: 0.465345);")
      (m0.tree.should_not be_nil).leaves.map(&.name).should eq(%w[alpha beta gamma delta epsilon zeta])
      m0.classes.should be_empty
      m0.text.should start_with("NSsites Model 0: one-ratio")

      {m3.name, m3.description, m3.lnl, m3.np, m3.kappa, m3.omega}.should eq({"M3", "discrete (3 categories)", -1681.230682, 15, 2.6269, nil})
      m3.classes.map { |rate_class| {rate_class.p, rate_class.w} }.should eq([{0.32024, 0.0}, {0.38683, 0.22731}, {0.29293, 2.88842}])
    end

    it "reads the branch table" do
      m0.branches.size.should eq(9)
      first = m0.branches.first
      {first.branch, first.t, first.n, first.s, first.omega, first.dn, first.ds, first.n_dn, first.s_ds}
        .should eq({"7..8", 0.073, 285.3, 104.7, 0.5344, 0.0196, 0.0367, 5.6, 3.8})
    end

    it "reads the naive empirical Bayes sites of M3" do
      sites = report.nb_sites.should_not be_nil
      sites.should be(m3.neb_sites)
      {sites.descr, sites.reference, sites.size, sites.length}.should eq({"Naive Empirical Bayes (NEB)", "alpha", 37, 130})
      sites[0].should eq(Bio::PAML::PositiveSite.new(5, "A", 0.664, 1.993, nil, 0))
      sites[1].to_a.should eq({11, "H", 1.0, 2.888})
      {sites[1].significance, sites[4].significance, sites[0].significance}.should eq({2, 1, 0})
      sites[1].span.should eq(Bio::Span.new(10, 11))
      report.sites.should be_nil
      m0.neb_sites.should be_nil
    end

    it "draws graphs one character per codon" do
      sites = report.nb_sites.should_not be_nil
      sites.graph.size.should eq(130)
      sites.graph[0, 33].should eq("    *     * *           **   *   ")
      sites.graph_omega[0, 33].should eq("    1     2 2           22   2   ")
      sites.graph_seq[0, 13].should eq("    A     H L")
    end

    it "tests M3 against M0" do
      (report.likelihood_ratio.should_not be_nil).should be_close(215.766488, 1e-6)
      report.significant.should be_true
    end
  end

  it "reads M1a/M2a and M7/M8 with their parameters and BEB tables" do
    m1m2 = codeml("codeml-m1m2.txt")
    m1m2.models.map(&.description).should eq(["NearlyNeutral (2 categories)", "PositiveSelection (3 categories)"])
    m1m2.significant.should be_true
    (m1m2.sites.should_not be_nil)[0].should eq(Bio::PAML::PositiveSite.new(11, "H", 0.935, 3.087, 0.774, 0))

    m7m8 = codeml("codeml-m7m8.txt")
    m7, m8 = m7m8.models
    m7.parameters.should eq({"p" => 0.01808, "q" => 0.02355})
    m8.parameters.should eq({"p0" => 0.70866, "p" => 0.59777, "q" => 3.9367, "p1" => 0.29134, "w" => 2.8928})
    m8.classes.size.should eq(11)
    m8.classes.last.should eq(Bio::PAML::RateClass.new(0.29134, 2.8928))
    {(m8.neb_sites.should_not be_nil).size, (m8.beb_sites.should_not be_nil).size}.should eq({37, 37})
    (m7m8.sites.should_not be_nil)[0].should eq(Bio::PAML::PositiveSite.new(5, "A", 0.562, 1.845, 1.206, 0))
    (m7m8.footer.should_not be_nil).should start_with("Naive Empirical Bayes (NEB) analysis")
    m7m8.descr.should eq("M7-8")
    m7m8.significant.should be_true
  end

  it "reads a single model without a heading" do
    report = codeml("codeml-m0.txt")
    report.models.size.should eq(1)
    model = report.models.first
    {model.number, model.name, model.lnl, model.omega}.should eq({nil, nil, -1789.113926, 0.53444})
    {report.descr, report.tree_log_likelihood, report.tree_length}.should eq({"No model", -1789.113926, 2.847778})
    {report.likelihood_ratio, report.significant}.should eq({nil, nil})
  end

  it "reads amino acid (aaml) reports with gamma categories" do
    report = codeml("aaml.txt")
    {report.program, report.num_sites, report.num_codons}.should eq({"AAML", 130, nil})
    model = report.models.first
    {model.lnl, model.alpha, model.kappa, model.tree_length}.should eq({-1144.936553, 0.23556, nil, 2.448575})
    model.gamma_categories.map(&.rate).should eq([0.00151, 0.05648, 0.47002, 3.47199])
    model.gamma_categories.map(&.proportion).uniq!.should eq([0.25])
  end

  it "returns nil for tests it does not support" do
    report = Bio::PAML::Codeml::Report.new(paml_fixture("codeml-m0m3.txt").gsub("NSsites Model 3", "NSsites Model 2"))
    report.likelihood_ratio.should_not be_nil
    report.significant.should be_nil
  end

  describe "malformed reports" do
    it "raises without a model" do
      error = expect_raises(Bio::ParseError, "No model or TREE # section") { Bio::PAML::Codeml::Report.new("CODONML\n\n") }
      error.format.should eq("PAML codeml")
    end

    it "raises for a model without a lnL line, with its line" do
      text = paml_fixture("codeml-m0m3.txt").sub(/^lnL\(ntime.*\n/m, "")
      error = expect_raises(Bio::ParseError, "Model has no lnL line") { Bio::PAML::Codeml::Report.new(text) }
      error.line_number.should eq(112)
    end

    it "raises for bad numbers and rows" do
      text = paml_fixture("codeml-m0m3.txt")
      expect_raises(Bio::ParseError, "Invalid kappa \"x\"") { Bio::PAML::Codeml::Report.new(text.sub("kappa (ts/tv) =  2.24952", "kappa (ts/tv) =  x")) }
      expect_raises(Bio::ParseError, "Invalid site row") { Bio::PAML::Codeml::Report.new(text.sub("    11 H      1.000**       2.888", "    11 H")) }
      expect_raises(Bio::ParseError, "Invalid branch row") { Bio::PAML::Codeml::Report.new(text.sub("   7..8      0.073", "   7..8")) }
      expect_raises(Bio::ParseError, "p: and w: rows differ in length") { Bio::PAML::Codeml::Report.new(text.sub("w:   0.00000  0.22731  2.88842", "w:   0.00000  0.22731")) }
      expect_raises(Bio::ParseError, "Missing w: row") { Bio::PAML::Codeml::Report.new(text.sub("w:   0.00000", "x:   0.00000")) }
    end

    it "raises for input that is not UTF-8" do
      expect_raises(Bio::ParseError, "not valid UTF-8") { Bio::PAML::Codeml::Report.new(String.new(Bytes[0xff, 0xfe])) }
    end
  end
end

describe Bio::PAML::Baseml::Report do
  it "reads the likelihood, tree, rate matrix, and gamma" do
    report = Bio::PAML::Baseml::Report.new(paml_fixture("baseml.txt"))
    {report.program, report.version, report.lnl, report.kappa, report.alpha}
      .should eq({"BASEML", "4.10.10, 29 Jan 2026", -1781.106694, 3.07499, 0.60281})
    report.rate_parameters.should eq([3.07499])
    report.tree_length.should eq(1.15138)
    (report.tree.should_not be_nil).should start_with("((((alpha: 0.085342, beta: 0.156559)")
    report.models.first.gamma_categories.map(&.rate).should eq([0.03669, 0.2076, 0.53845, 1.15418, 3.06308])
  end

  it "raises with the baseml format" do
    error = expect_raises(Bio::ParseError) { Bio::PAML::Baseml::Report.new("BASEML\n") }
    error.format.should eq("PAML baseml")
  end
end

describe Bio::PAML::Yn00::Report do
  report = Bio::PAML::Yn00::Report.new(paml_fixture("yn00.txt"))

  it "reads the sequence names and the Nei & Gojobori matrix" do
    report.names.should eq(%w[alpha beta gamma delta epsilon zeta])
    report.nei_gojobori.size.should eq(15)
    report.nei_gojobori.first.should eq(Bio::PAML::Yn00::NeiGojobori.new("beta", "alpha", 0.4552, 0.1564, 0.3435))
    report.nei_gojobori.last.should eq(Bio::PAML::Yn00::NeiGojobori.new("zeta", "epsilon", 0.4731, 0.208, 0.4397))
  end

  it "reads the Yang & Nielsen table" do
    report.yang_nielsen.size.should eq(15)
    report.yang_nielsen.first.should eq(Bio::PAML::Yn00::YangNielsen.new(2, 1, "beta", "alpha", 96.9, 293.1, 0.6017,
      2.1795, 0.507, 0.1616, 0.0256, 0.3187, 0.0721))
  end

  it "reads the LWL85, LWL85m, and LPB93 estimates of each pair" do
    report.li_wu_luo.size.should eq(15)
    pair = report.li_wu_luo.first
    {pair.seq1, pair.seq2, pair.name1, pair.name2}.should eq({2, 1, "beta", "alpha"})
    pair.lwl85.should eq(Bio::PAML::Yn00::Estimate.new(0.3642, 0.155, 0.4255, 81.8, 308.2))
    pair.lwl85m.should eq(Bio::PAML::Yn00::Estimate.new(0.3429, 0.1576, 0.4595, 86.9, 303.1, 0.391))
    pair.lpb93.should eq(Bio::PAML::Yn00::Estimate.new(0.3436, 0.1653, 0.4811))
  end

  it "keeps nan and -1 as yn00 writes them" do
    text = paml_fixture("yn00.txt").sub("0.4552 (0.1564 0.3435)", "-1.0000 (0.1564 nan)")
    pair = Bio::PAML::Yn00::Report.new(text).nei_gojobori.first
    pair.omega.should eq(-1.0)
    pair.ds.nan?.should be_true
  end

  it "raises for missing tables and malformed rows" do
    expect_raises(Bio::ParseError, "No Nei & Gojobori matrix") { Bio::PAML::Yn00::Report.new("YN00\n") }
    text = paml_fixture("yn00.txt")
    expect_raises(Bio::ParseError, "Invalid Nei & Gojobori row") { Bio::PAML::Yn00::Report.new(text.sub("0.4552 (0.1564 0.3435)", "")) }
    expect_raises(Bio::ParseError, "Invalid Yang & Nielsen row") { Bio::PAML::Yn00::Report.new(text.sub("0.0256  0.3187", "0.0256")) }
    expect_raises(Bio::ParseError, "No sequence 9") { Bio::PAML::Yn00::Report.new(text.sub("   2    1    96.9", "   9    1    96.9")) }
    error = expect_raises(Bio::ParseError, "Expected dS, dN, and w") { Bio::PAML::Yn00::Report.new(text.sub("LPB93:  dS =  0.3436", "LPB93:  dx =  0.3436")) }
    error.format.should eq("PAML yn00")
  end
end

describe Bio::PAML::Rates do
  it "reads the aaml rates file" do
    rates = Bio::PAML::Rates.new(paml_fixture("aaml.rates"))
    {rates.program, rates.size, rates.lnl}.should eq({"AAML", 130, -1144.936553})
    rates.first.should eq(Bio::PAML::Rates::Site.new(1, 2, "AAAAAA", 0.088, 1))
    rates.last.should eq(Bio::PAML::Rates::Site.new(130, 1, "RRKQRQ", 1.998, 4))
    rates[10].span.should eq(Bio::Span.new(10, 11))
    rates.categories.map(&.rate).should eq([0.00151, 0.05648, 0.47002, 3.47199])
    (rates.tree_newick.should_not be_nil).should start_with("((((alpha: 0.086105")
    rates.max_by(&.rate).position.should eq(rates.sites.max_by(&.rate).position)
  end

  it "reads the baseml rates file, one row per nucleotide site" do
    rates = Bio::PAML::Rates.new(paml_fixture("baseml.rates"))
    {rates.program, rates.size, rates.categories.size}.should eq({"BASEML", 390, 5})
    rates.first.should eq(Bio::PAML::Rates::Site.new(1, 48, "GGGGGG", 0.36, 1))
  end

  it "raises for a file without a site table or with a short row" do
    expect_raises(Bio::ParseError, "No site table") { Bio::PAML::Rates.new("Estimated rates for sites from AAML.\n") }
    text = paml_fixture("aaml.rates").sub("      1     2  AAAAAA    0.088     1", "      1     2  AAAAAA    0.088")
    error = expect_raises(Bio::ParseError, "Expected 5 fields in a site row, not 4") { Bio::PAML::Rates.new(text) }
    {error.format, error.line_number}.should eq({"PAML rates", 11})
    expect_raises(Bio::ParseError, "Expected a freq: row") { Bio::PAML::Rates.new(paml_fixture("aaml.rates").sub("freq:", "frq:")) }
  end
end
