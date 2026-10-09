require "../spec_helper"

# Fixtures in spec/fixtures/meme are MEME suite 5.5.9 output on invented
# sequences with planted motifs (see its generate.sh and planted.tsv); the
# BioRuby hit list is in spec/fixtures/meme/bioruby.

private def meme_fixture(*parts : String) : String
  File.read(fixture_path("meme", *parts))
end

# The planted sites: sequence, motif, strand, and one-based start and end.
private def planted : Array({String, String, String, Int32, Int32})
  meme_fixture("planted.tsv").lines[1..].map do |line|
    fields = line.split('\t')
    {fields[0], fields[1], fields[2], fields[3].to_i, fields[4].to_i}
  end
end

private def fake_mast(report : String?, args : String? = nil, status = 0, stderr : String? = nil) : Bio::Meme::Mast
  env = {"FAKE_REPORT" => report.try { |name| fixture_path("meme", name) }, "FAKE_ARGS" => args,
         "FAKE_STATUS" => status.to_s, "FAKE_STDERR" => stderr}
  Bio::Meme::Mast.new("meme.txt", "sequences.fa", executable: command_script("fake_report.sh"), env: env)
end

describe Bio::Meme::MotifFile do
  describe "a DNA MEME report" do
    file = Bio::Meme::MotifFile.new(meme_fixture("dna.meme.txt"))
    m1, m2 = file.motifs

    it "reads the version, alphabet, strands, and background" do
      {file.version, file.alphabet, file.strands}.should eq({"5.5.9", "ACGT", ["+", "-"]})
      file.background.should eq({'A' => 0.259, 'C' => 0.241, 'G' => 0.241, 'T' => 0.259})
    end

    it "reads each motif's statistics and matrix" do
      file.motifs.size.should eq(2)
      {m1.id, m1.alt_id, m1.width, m1.nsites, m1.llr, m1.evalue}.should eq({"TGACGTCATCGA", "MEME-1", 12, 12.0, 186.0, 4.0e-32})
      m1.probabilities.size.should eq(12)
      m1.probabilities[0].should eq([0.083333, 0.0, 0.0, 0.916667])
      m1.probabilities.each(&.sum.should(be_close(1.0, 1e-5)))
      m1.consensus("ACGT").should eq("TGACGTCATCGA")
      {m2.id, m2.width, m2.nsites, m2.evalue, m2.regular_expression}.should eq({"GGGGATYTCCYRCA", 14, 6.0, 28.0, "GGGGAT[TC]TCC[CT][AG]CA"})
    end

    it "reads the sites with MEME's coordinates" do
      m1.sites.size.should eq(12)
      m1.sites.first.should eq(Bio::Meme::Site.new("seq12", Bio::Strand::Forward, 73, 5.91e-8, "TTTTTCATTG", "TGACGTCATCGA", "TTGGAGCA"))
      m1.sites.find! { |site| site.sequence_name == "seq04" }.left_flank.should eq("AATA")
      m1.sites.first.span.should eq(Bio::Span.new(72, 84))
    end

    it "places sites on either strand where the motifs were planted" do
      sequences = Bio::Fasta::Reader.new(IO::Memory.new(meme_fixture("sequences.fa"))).to_h { |record| {record.entry_id, record.seq} }
      planted.select { |row| row[1] == "m1" }.each do |(name, _, strand, start, stop)|
        site = m1.sites.find! { |candidate| candidate.sequence_name == name }
        {site.strand.to_s, site.start, site.stop}.should eq({strand == "+" ? "Forward" : "Reverse", start, stop})
        text = sequences[name][site.span.to_range]
        text = Bio::Sequence::NA.new(text).reverse_complement.to_s.upcase if site.strand.reverse?
        text.should eq(site.site)
      end
    end
  end

  it "reads a protein report, whose sites have no strand" do
    file = Bio::Meme::MotifFile.new(meme_fixture("protein.meme.txt"))
    {file.alphabet, file.strands, file.background.size}.should eq({"ACDEFGHIKLMNPQRSTVWY", nil, 20})
    motif = file.motifs.first
    {motif.id, motif.width, motif.probabilities[0].size, motif.sites.size}.should eq({"WKHGCDPMRL", 10, 20, 8})
    motif.sites.first.strand.should eq(Bio::Strand::Unstranded)
    motif.sites.first.span.should eq(Bio::Span.new(11, 21, strand: :unstranded))
  end

  it "reads MEME's minimal motif format" do
    file = Bio::Meme::MotifFile.new(meme_fixture("dna.motifs.txt"))
    report = Bio::Meme::MotifFile.new(meme_fixture("dna.meme.txt"))
    file.motifs.map(&.alt_id).should eq(["MEME-2", "MEME-1"])
    file.motifs.each do |motif|
      same = report.motifs.find! { |candidate| candidate.id == motif.id }
      {motif.probabilities, motif.nsites, motif.evalue}.should eq({same.probabilities, same.nsites, same.evalue})
      {motif.llr, motif.sites}.should eq({nil, [] of Bio::Meme::Site})
    end
  end

  it "reads a site at the start of a sequence, with no left flank" do
    text = meme_fixture("dna.meme.txt").sub("seq04                        +      5  2.92e-07       AATA TGACGTCATGGA AAAGCACTCC",
      "seq04                        +      1  2.92e-07            TGACGTCATGGA AAAGCACTCC")
    site = Bio::Meme::MotifFile.new(text).motifs.first.sites.find! { |candidate| candidate.sequence_name == "seq04" }
    {site.start, site.left_flank, site.site, site.right_flank}.should eq({1, "", "TGACGTCATGGA", "AAAGCACTCC"})
  end

  it "reads MEME 4 motif headings without an alternative name" do
    text = "MEME version 4.11.2\n\nALPHABET= ACGT\n\nMOTIF  1\twidth =   2   sites =   3   llr = 9   E-value = 1.5e-003\n" \
           "letter-probability matrix: alength= 4 w= 2 nsites= 3 E= 1.5e-003\n 1 0 0 0\n 0 0 0 1\n"
    motif = Bio::Meme::MotifFile.new(text).motifs.first
    {motif.id, motif.alt_id, motif.width, motif.llr, motif.evalue}.should eq({"1", nil, 2, 9.0, 1.5e-3})
  end

  describe "malformed input" do
    it "raises for a motif without a matrix, with its line" do
      error = expect_raises(Bio::ParseError, "Motif X has no letter-probability matrix") do
        Bio::Meme::MotifFile.new("MEME version 5\n\nMOTIF X\n\nMOTIF Y\nletter-probability matrix: alength= 1 w= 1\n 1\n")
      end
      {error.format, error.line_number, error.entry_id}.should eq({"MEME", 3, "X"})
    end

    it "raises for short rows, too few rows, and bad numbers" do
      text = meme_fixture("dna.motifs.txt")
      expect_raises(Bio::ParseError, "Matrix row has 3 values, expected 4") { Bio::Meme::MotifFile.new(text.sub(" 0.000000  0.166667  0.833333  0.000000\n", " 0.000000  0.166667  0.833333\n")) }
      expect_raises(Bio::ParseError, "Invalid probability \"x\"") { Bio::Meme::MotifFile.new(text.sub(" 0.083333  0.000000", " x  0.000000")) }
      expect_raises(Bio::ParseError, "fewer than 12 rows") { Bio::Meme::MotifFile.new(text.sub(/ 1\.000000  0\.000000  0\.000000  0\.000000\n\z/, "")) }
      expect_raises(Bio::ParseError, "Probability matrix outside a motif") { Bio::Meme::MotifFile.new("letter-probability matrix: alength= 4 w= 1\n") }
    end

    it "raises for a malformed site row" do
      text = meme_fixture("dna.meme.txt")
      expect_raises(Bio::ParseError, "Invalid start") { Bio::Meme::MotifFile.new(text.sub("seq12                        +     73", "seq12                        +     7x")) }
      expect_raises(Bio::ParseError, "is not 12 wide") { Bio::Meme::MotifFile.new(text.sub("TTTTTCATTG TGACGTCATCGA TTGGAGCA", "TTTTTCATTG TGACGTCATCG TTGGAGCA")) }
      expect_raises(Bio::ParseError, "Invalid strand") { Bio::Meme::MotifFile.new(text.sub("seq12                        +", "seq12                        *")) }
    end
  end
end

describe Bio::Meme::Mast::Report do
  it "reads a MAST 5 hit list on both strands" do
    report = Bio::Meme::Mast::Report.new(meme_fixture("dna.mast.txt"))
    report.size.should eq(18)
    report.hits.first.should eq(Bio::Meme::Mast::Hit.new("seq01", Bio::Strand::Forward, 1, 17, 28, 5.55e-8,
      "TGACGTCATCGA", "MEME-1", 2337.2))
    report.command_line.should eq("mast -hit_list -nostatus dna/meme.txt sequences.fa")
    hit = report.find! { |candidate| candidate.sequence_name == "seq02" && candidate.motif == 1 }
    {hit.strand, hit.start_pos, hit.end_pos, hit.length, hit.span}.should eq({Bio::Strand::Reverse, 65, 76, 12, Bio::Span.new(64, 76, strand: :reverse)})
  end

  it "finds the planted motif 1 sites" do
    hits = Bio::Meme::Mast::Report.new(meme_fixture("dna.mast.txt")).select(&.motif.== 1)
    planted.select { |row| row[1] == "m1" }.each do |(name, _, strand, start, stop)|
      hit = hits.find! { |candidate| candidate.sequence_name == name }
      {hit.strand, hit.start_pos, hit.end_pos}.should eq({strand == "+" ? Bio::Strand::Forward : Bio::Strand::Reverse, start, stop})
    end
  end

  it "reads one-strand and protein hit lists" do
    Bio::Meme::Mast::Report.new(meme_fixture("dna.norc.mast.txt")).map(&.strand).uniq!.should eq([Bio::Strand::Forward])
    protein = Bio::Meme::Mast::Report.new(meme_fixture("protein.mast.txt"))
    protein.map(&.strand).uniq!.should eq([Bio::Strand::Unstranded])
    protein.hits.first.should eq(Bio::Meme::Mast::Hit.new("prot1", Bio::Strand::Unstranded, 1, 55, 64, 2.93e-14,
      "WKHGCDPMRL", "MEME-1", 3550.68))
  end

  it "reads hit lists without a column comment by their field count" do
    report = Bio::Meme::Mast::Report.new("seqA +1 M1 MEME-1 3 10 12.5 1e-4\n")
    report.hits.first.should eq(Bio::Meme::Mast::Hit.new("seqA", Bio::Strand::Forward, 1, 3, 10, 1e-4, "M1", "MEME-1", 12.5))
    legacy = Bio::Meme::Mast::Report.new("seqB -2 7 12 2e-3\n")
    legacy.hits.first.should eq(Bio::Meme::Mast::Hit.new("seqB", Bio::Strand::Reverse, 2, 7, 12, 2e-3))
    bioruby = Bio::Meme::Mast::Report.new("seqC + 3 1 4 5e-2\n")
    bioruby.hits.first.should eq(Bio::Meme::Mast::Hit.new("seqC", Bio::Strand::Forward, 3, 1, 4, 5e-2))
  end

  it "raises for wrong field counts and bad numbers, with the line" do
    error = expect_raises(Bio::ParseError, "Expected 8 fields, found 7") do
      Bio::Meme::Mast::Report.new(meme_fixture("dna.mast.txt").sub("seq01 +1 TGACGTCATCGA MEME-1 17 28  2337.20 5.55e-08", "seq01 +1 TGACGTCATCGA MEME-1 17 28 5.55e-08"))
    end
    {error.format, error.line_number}.should eq({"MAST", 3})
    expect_raises(Bio::ParseError, "Invalid hit start") { Bio::Meme::Mast::Report.new("s 1 x 4 1e-3\n") }
    expect_raises(Bio::ParseError, "Hit ends before it starts") { Bio::Meme::Mast::Report.new("s 1 9 4 1e-3\n") }
    expect_raises(Bio::ParseError, "Expected 5, 6, or 8 fields") { Bio::Meme::Mast::Report.new("s 1 9\n") }
  end
end

describe Bio::Meme::Mast do
  it "builds the command as an argument array" do
    mast = Bio::Meme::Mast.new("my motifs.txt", "db.fa", options: ["-ev", "10", "-norc"])
    mast.command.should eq(["mast", "-hit_list", "-nostatus", "-ev", "10", "-norc", "my motifs.txt", "db.fa"])
    Bio::Meme::Mast.new("m", "d", executable: "/opt/meme/bin/mast").command.first.should eq("/opt/meme/bin/mast")
  end

  it "rejects file names that look like options and reserved options" do
    expect_raises(ArgumentError, "Invalid file name \"-oc\"") { Bio::Meme::Mast.new("-oc", "db.fa") }
    expect_raises(ArgumentError, "Invalid file name \"\"") { Bio::Meme::Mast.new("m.txt", "") }
    Bio::Meme::Mast::RESERVED_OPTIONS.each do |option|
      expect_raises(ArgumentError, "Option #{option} is set by the runner") { Bio::Meme::Mast.new("m", "d", options: [option]) }
    end
  end

  it "runs MAST and parses its hit list" do
    with_tempdir do |dir|
      args = File.join(dir, "args")
      report = fake_mast("dna.mast.txt", args: args).run
      report.size.should eq(18)
      File.read(args).split('\0').tap(&.pop).should eq(["-hit_list", "-nostatus", "meme.txt", "sequences.fa"])
    end
  end

  it "raises CommandError on failure and ParseError for bad output" do
    error = expect_raises(Bio::CommandError, "exit status 1") { fake_mast(nil, status: 1, stderr: "FATAL: can't open file").run }
    (error.stderr.should_not be_nil).should contain("can't open file")
    expect_raises(Bio::ParseError) { fake_mast("dna.meme.txt").run }
  end
end

describe "BioRuby meme tests" do
  describe "test_motif.rb (Mast::Hit, BioRuby's Bio::Meme::Motif)" do
    hit = Bio::Meme::Mast::Hit.new("P12345", Bio::Strand::Forward, 1, 10, 30, 1.0e-100)

    it "keeps the attributes" do
      {hit.sequence_name, hit.strand, hit.motif, hit.start_pos, hit.end_pos, hit.pvalue}
        .should eq({"P12345", Bio::Strand::Forward, 1, 10, 30, 1.0e-100})
    end

    it "counts both ends in its length (BioRuby gives 20)" do
      hit.length.should eq(21)
    end
  end

  describe "mast/test_report.rb" do
    it "reads hits from the MAST 4 hit list" do
      report = Bio::Meme::Mast::Report.new(meme_fixture("bioruby", "mast.out"))
      report.motifs.first.should be_a(Bio::Meme::Mast::Hit)
      report.size.should eq(11)
      report.motifs.first.should eq(Bio::Meme::Mast::Hit.new("gi|33357914|pdb|1P85|M", Bio::Strand::Unstranded, 6, 54, 74, 3.7e-5))
      count = 0
      report.each_motif { count += 1 }
      count.should eq(11)
    end

    it "raises for bad data" do
      expect_raises(Bio::ParseError) { Bio::Meme::Mast::Report.new("#heres\n2 bad data lines\n") }
    end
  end

  describe "test_mast.rb" do
    it "always asks for the hit list on standard output" do
      command = Bio::Meme::Mast.new("meme.out", "db").command
      command.should contain("-hit_list")
      command.should contain("-nostatus")
      command.last(2).should eq(["meme.out", "db"])
    end

    it "takes extra options and rejects invalid ones" do
      Bio::Meme::Mast.new("meme.out", "db", options: ["-dna"]).options.should eq(["-dna"])
      expect_raises(ArgumentError) { Bio::Meme::Mast.new("meme.out", "db", options: ["-text"]) }
    end
  end
end
