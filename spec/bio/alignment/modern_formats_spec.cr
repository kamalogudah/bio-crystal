require "../../spec_helper"

describe Bio::Alignment::StockholmFormat do
  it "reads interleaved rows and retains annotations on write" do
    input = "# STOCKHOLM 1.0\n#=GF ID demo\na AC-\nb ACG\n#=GC RF xxx\na TT\nb TT\n//\n"
    report = Bio::Alignment::StockholmFormat.new(input)
    report.alignment.to_a.map(&.seq).should eq(["AC-TT", "ACGTT"])
    report.gf.should eq([{ "ID", "demo" }])
    report.gc.should eq([{ "RF", "xxx" }])
    Bio::Alignment::StockholmFormat.new(report.to_s).alignment.should eq(report.alignment)
  end

  it "rejects missing terminators and malformed rows" do
    expect_raises(Bio::ParseError, /Missing \/\//) { Bio::Alignment::StockholmFormat.new("# STOCKHOLM 1.0\na AC\n") }
    expect_raises(Bio::ParseError, /Expected sequence identifier/) { Bio::Alignment::StockholmFormat.new("# STOCKHOLM 1.0\na\n//\n") }
  end
end

describe Bio::Alignment::A2MFormat do
  it "separates lowercase insertions while preserving original A2M on write" do
    report = Bio::Alignment::A2MFormat.new(">a\nACgT-\n>b\nAC.T\n")
    report.alignment.to_a.map(&.seq).should eq(["ACT-", "AC.T"])
    report.insertions["a"].should eq("g")
    Bio::Alignment::A2MFormat.new(report.to_s).alignment.should eq(report.alignment)
  end
end

describe Bio::Alignment::NexusFormat do
  it "reads a DATA matrix and writes a parseable matrix" do
    input = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=4;\nFORMAT DATATYPE=DNA GAP=- MISSING=?;\nMATRIX\na AC-G\nb ACTG\n;\nEND;\n"
    report = Bio::Alignment::NexusFormat.new(input)
    report.alignment.to_a.map(&.seq).should eq(["AC-G", "ACTG"])
    report.datatype.should eq("DNA")
    Bio::Alignment::NexusFormat.new(report.to_s).alignment.should eq(report.alignment)
  end

  it "checks declared dimensions" do
    input = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=3 NCHAR=2;\nMATRIX\na AC\nb AC\n;\nEND;\n"
    expect_raises(Bio::ParseError, /NTAX does not match/) { Bio::Alignment::NexusFormat.new(input) }
  end
end
