require "../../spec_helper"

# BioRuby's test_aaindex.rb cases on original AAindex entries, then
# boundary cases.

private def aaindex1 : Array(Bio::AAindex1)
  Bio::FlatFile.open(Bio::AAindex1, fixture_path("aaindex", "aaindex1"), &.to_a)
end

private def aaindex2 : Array(Bio::AAindex2)
  Bio::FlatFile.open(Bio::AAindex2, fixture_path("aaindex", "aaindex2"), &.to_a)
end

private PROPENSITY = {'A' => 1.29, 'R' => 0.96, 'N' => 0.90, 'D' => 1.04, 'C' => 1.11, 'Q' => 1.27, 'E' => 1.44,
                      'G' => 0.56, 'H' => 1.22, 'I' => 0.97, 'L' => 1.30, 'K' => 1.23, 'M' => 1.47, 'F' => 1.07,
                      'P' => 0.52, 'S' => 0.82, 'T' => 0.82, 'W' => 0.99, 'Y' => 0.72, 'V' => 0.91}

describe Bio::AAindex do
  it "has BioRuby's constants (TestAAindexConstant)" do
    {Bio::AAindex::TERMINATOR, Bio::AAindex::TAG_SIZE}.should eq({"//", 2})
  end

  it "chooses the class from the I or M field (TestAAindex)" do
    Bio::AAindex.auto(File.read(fixture_path("aaindex", "aaindex1"))).should be_a(Bio::AAindex1)
    Bio::AAindex.auto(File.read(fixture_path("aaindex", "aaindex2"))).should be_a(Bio::AAindex2)
    expect_raises(Bio::ParseError, /Neither an I/) { Bio::AAindex.auto("H X\nD y\n//\n") }
  end

  describe Bio::AAindex1 do
    entry = aaindex1.first

    it "reads the text fields" do
      {entry.entry_id, entry.definition}.should eq({"DEMO000101", "Invented demo propensity (Doe, 2026)"})
      entry.dblinks.should eq(["LIT:9999999", "PMID:99900007"])
      {entry.author, entry.title}.should eq({"Doe, J. and Roe, R.", "A demonstration of amino acid propensities"})
      {entry.journal, entry.comment}.should eq({"Demo J. 1, 1-10 (2026)", nil})
    end

    it "reads correlation coefficients" do
      entry.correlation_coefficient.should eq({"DEMO000102" => 0.912, "OTHR990101" => -0.875,
                                               "OTHR990102" => 0.801, "OTHR990103" => 0.777})
    end

    it "reads the index" do
      entry.index.should eq(PROPENSITY.transform_values(&.as(Float64?)))
      entry.index_strings['L'].should eq("1.30")
      entry.index_integers['A'].should eq(129)
      entry.index_integers['L'].should eq(130)
      zscores = entry.zscores
      zscores.values.compact.sum.should be_close(0.0, 1e-9)
      (zscores.values.compact.sum { |score| score * score } / 20).should be_close(1.0, 1e-9)
    end

    it "gives nil for NA, and reads the comment" do
      volume = aaindex1[1]
      volume.comment.should eq("Cysteine was not measured.")
      volume.dblinks.should be_empty
      {volume.index['C'], volume.index['W'], volume.index_integers['A']}.should eq({nil, 228.0, 88})
      volume.zscores['C'].should be_nil
    end

    it "raises with the line and accession when there are not 20 values" do
      text = "H BAD000001\nD short\nI    A/L     R/K\n    1.0     2.0\n//\n"
      error = expect_raises(Bio::ParseError, /Expected 20 index values, found 2/) { Bio::AAindex1.new(text).index }
      {error.format, error.line_number, error.entry_id}.should eq({"AAindex1", 3_i64, "BAD000001"})
      error = expect_raises(Bio::ParseError, /"x" is not a number/) do
        Bio::AAindex1.new(text.sub("    1.0     2.0", "    " + ("x " * 20).rstrip)).index
      end
      error.entry_id.should eq("BAD000001")
    end
  end

  describe Bio::AAindex2 do
    entry = aaindex2.first

    it "reads the text fields" do
      {entry.entry_id, entry.definition}.should eq({"DEMO000201", "Invented demo substitution matrix (Doe, 2026)"})
      {entry.dblinks, entry.author, entry.title}.should eq({["PMID:99900008"], "Doe, J.", "Demonstration substitution scores"})
      {entry.journal, entry.comment}.should eq({"Demo J. 3, 5-9 (2026)", nil})
    end

    it "reads the labels and the symmetric matrix" do
      entry.rows.should eq("ARNDCQEGHILKMFPSTWYV".chars)
      entry.cols.should eq(entry.rows)
      matrix = entry.matrix
      {matrix.size, matrix.map(&.size).uniq!}.should eq({20, [20]})
      {matrix[2][2], matrix[1][2], matrix[2][1], matrix[3][0]}.should eq({6.0, 1.0, 1.0, 5.0})
      {entry['A', 'R'], entry['R', 'A'], entry.matrix('A', 'R'), entry.matrix('R', 'A')}.should eq({2.0, 2.0, 2.0, 2.0})
      matrix.each_with_index { |row, i| row.each_with_index { |value, j| value.should eq(matrix[j][i]) } }
    end

    it "reads a full matrix with a gap column and NA" do
      contacts = aaindex2[1]
      {contacts.rows, contacts.cols}.should eq({['A', 'C', 'D'], ['A', 'C', 'D', '-']})
      contacts.matrix.should eq([[-1.5, -0.2, 0.3, nil], [-0.2, -2.1, nil, 0.4], [0.3, 0.1, -0.9, 0.5]])
      {contacts['A', '-'], contacts['D', '-']}.should eq({nil, 0.5})
      expect_raises(KeyError, /No row 'W'/) { contacts['W', 'A'] }
    end

    it "raises with the line on a malformed matrix" do
      text = "H BAD000002\nM rows = AC, cols = AC\n  1.0 2.0\n  2.0 3.0 4.0\n//\n"
      error = expect_raises(Bio::ParseError, /Matrix row 2 has 3 values, expected 2/) { Bio::AAindex2.new(text).matrix }
      {error.format, error.line_number, error.entry_id}.should eq({"AAindex2", 4_i64, "BAD000002"})
      expect_raises(Bio::ParseError, /Expected 2 matrix rows, found 1/) do
        Bio::AAindex2.new("H B\nM rows = AC, cols = AC\n  1.0\n//\n").matrix
      end
      expect_raises(Bio::ParseError, /Expected "M rows = \.\.\., cols = \.\.\."/) do
        Bio::AAindex2.new("H B\nM something else\n//\n").rows
      end
    end
  end

  describe "flat files" do
    it "reads every entry with its position, and detects each kind" do
      aaindex1.map(&.line_number).should eq([1_i64, 14_i64])
      aaindex2.map(&.entry_id).should eq(["DEMO000201", "DEMO000202"])
      detector = Bio::FormatDetector.default
      detector.detect(File.read(fixture_path("aaindex", "aaindex1")).to_slice).should eq("AAindex1")
      detector.detect(File.read(fixture_path("aaindex", "aaindex2")).to_slice).should eq("AAindex2")
      fixture_io("aaindex", "aaindex2") { |io| Bio::FlatFile.auto(io, &.to_a) }.size.should eq(2)
    end

    it "is not detected without an H line first" do
      Bio::AAindex1.detect?("D x\nI    A/L     R/K\n".to_slice).should be_false
      Bio::AAindex2.detect?("H DEMO000101\nI    A/L     R/K\n".to_slice).should be_false
    end
  end
end
