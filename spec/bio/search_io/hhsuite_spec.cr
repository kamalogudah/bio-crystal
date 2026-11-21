require "../../spec_helper"

# An original HHR file of invented sequences, written to the layout of
# hhsearch 3.3 (see LICENSES/provenance.md); no upstream fixture is imported.

private alias SIO = Bio::SearchIO

private def hhr : String
  File.read(fixture_path("search_io", "hhsuite", "query.hhr"))
end

describe Bio::SearchIO::HHsuite do
  result = SIO::HHsuite.parse(hhr).first

  it "reads the query header" do
    {result.format, result.id, result.description, result.seq_len, result.program}.should eq(
      {SIO::Format::Hhr, "toyq", "invented query protein", 40, "hhsearch"})
    result.attributes["no_of_seqs"].should eq("3 out of 3")
    result.attributes["searched_hmms"].should eq("2")
    result.attributes["command"].should eq("/usr/local/bin/hhsearch -i toyq.a3m -d toydb")
    result.hits.map(&.id).to_a.should eq(%w[TOY001.1 TOY002.3])
  end

  it "reads a hit's name, template length, and scores" do
    hit = result.hits.first
    {hit.description, hit.seq_len, hit.evalue, hit.attributes["num"]}.should eq(
      {"TOY001.1 ; Toy domain ; An invented toy domain", 30, 1.2e-20, 1})
    hsp = hit.hsps.first
    {hsp.score, hsp.evalue, hsp.pvalue, hsp.bitscore}.should eq({60.1, 1.2e-20, 3.4e-25, nil})
    {hsp.attributes["probability"], hsp.attributes["ss"], hsp.attributes["similarity"],
     hsp.attributes["sum_probs"], hsp.attributes["template_neff"]}.should eq({99.8, 2.5, 1.56, 28.5, 1.5})
  end

  it "reads the aligned ranges and rows" do
    hsp = result.hits.first.hsps.first
    hsp.query_span.to_range.should eq(2...32)
    hsp.hit_span.not_nil!.to_range.should eq(0...30)
    {hsp.query_seq, hsp.hit_seq}.should eq({"ACDEFGHIKLMNPQRSTVWYACDEFGHIKL", "ACDEFGHIKLMNAQRSTVWYACDSFGHIKM"})
    hsp.midline.should eq("||||||||||||+||||||||||.|||||.")
    {hsp.align_len, hsp.percent_identity, hsp.identity_count, hsp.gap_count}.should eq({30, 80.0, 24, 0})
  end

  it "counts gap columns, and reads a short second hit" do
    hsp = result.hits[1].hsps.first
    hsp.query_span.to_range.should eq(19...29)
    hsp.hit_span.not_nil!.to_range.should eq(4...15)
    {hsp.query_seq, hsp.hit_seq, hsp.midline}.should eq({"ACDEF-GHIKL", "ACEQFAAHVKL", "||..|  ||.|"})
    {hsp.gap_count, hsp.align_len, hsp.percent_identity, hsp.evalue, hsp.pvalue}.should eq({1, 10, 30.0, 1.5, 0.012})
  end

  it "reads a file without hits" do
    empty = SIO::HHsuite.parse("Query         q1 something\nMatch_columns 10\n\n No Hit    Prob\n").first
    {empty.id, empty.seq_len, empty.empty?}.should eq({"q1", 10, true})
  end

  it "rejects a missing Query line, a hit without alignment rows, and bad numbers" do
    expect_raises(Bio::ParseError, "No Query line") { SIO::HHsuite.parse("Match_columns 10\n") }
    expect_raises(Bio::ParseError, "without its name line") { SIO::HHsuite.parse("Query q\n\nNo 1\n") }
    expect_raises(Bio::ParseError, "without alignment rows") do
      SIO::HHsuite.parse("Query q\n\nNo 1\n>h desc\nProbab=1.0  E-value=1  Score=1  Aligned_cols=1\n")
    end
    expect_raises(Bio::ParseError, %(Invalid E-value "x")) { SIO::HHsuite.parse(hhr.sub("E-value=1.2e-20", "E-value=x")) }
    expect_raises(Bio::ParseError, "without Probab") { SIO::HHsuite.parse(hhr.sub("Probab=99.80", "Prob=99.80")) }
  end
end
