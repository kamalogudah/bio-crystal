require "../spec_helper"

describe Bio::PredictionReports do
  it "reads InterProScan v5 TSV matches with one-based inclusive coordinates" do
    text = "seq1\tmd5\t20\tPfam\tPF00001\tdomain\t3\t12\t42.5\tT\t2026-01-01\tIPR000001\tdescription\tGO:0000001\tpathway\n"
    result = Bio::PredictionReports::InterProScan.tsv(text)
    match = result.findings.first
    match.name.should eq("PF00001")
    match.interval.should eq(Bio::PredictionReports::Interval.new(3, 12))
    match.interval.not_nil!.span.size.should eq(10)
    match.score.should eq(42.5)
  end

  it "keeps well-formed empty results empty" do
    Bio::PredictionReports::InterProScan.tsv("").findings.should be_empty
    Bio::PredictionReports::InterProScan.xml("<protein-matches/>").findings.should be_empty
    Bio::PredictionReports::Genscan.parse("GENSCAN 1.0\n").findings.should be_empty
  end

  it "rejects malformed TSV rows and XML" do
    expect_raises(Bio::ParseError) { Bio::PredictionReports::InterProScan.tsv("only-one-column") }
    expect_raises(Bio::ParseError) { Bio::PredictionReports::InterProScan.xml("<protein-matches>") }
  end
end
