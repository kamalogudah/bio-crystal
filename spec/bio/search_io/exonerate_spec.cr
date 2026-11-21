require "../../spec_helper"

# Original Exonerate-layout reports of invented sequences (see
# LICENSES/provenance.md); no upstream fixture is imported.

private alias SIO = Bio::SearchIO

private def exonerate(name : String) : Array(SIO::QueryResult)
  SIO::Exonerate.parse(File.read(fixture_path("search_io", "exonerate", name)))
end

# `"query range / hit range, query and hit strand"` of each fragment.
private def ranges(hsp : SIO::HSP) : Array(String)
  hsp.fragments.map do |fragment|
    hit = fragment.hit_span.not_nil!
    "#{fragment.query_span.to_range}/#{hit.to_range} #{fragment.query_span.strand.symbol}#{hit.strand.symbol}"
  end.to_a
end

describe Bio::SearchIO::Exonerate do
  results = exonerate("p2g.out")

  it "makes one result per query and one hit per target" do
    results.map(&.id).should eq(["protA", "estB"])
    first = results.first
    {first.format, first.description, first.program, first.attributes["model"]}.should eq(
      {SIO::Format::Exonerate, "invented protein", "exonerate", "protein2genome:local"})
    first.hits.map(&.id).to_a.should eq(%w[chrX chrY])
    first.hits.map(&.description).to_a.should eq(["invented chromosome", "invented chromosome on the other strand"])
    first.seq_len.should be_nil
  end

  it "splits a vulgar alignment into fragments at introns and gaps" do
    hsp = results.first["chrX"].hsps.first
    hsp.score.should eq(305.0)
    hsp.evalue.should be_nil
    hsp.attributes["vulgar"].should eq("M 13 39 5 0 2 I 0 100 3 0 2 M 26 78 G 1 0")
    ranges(hsp).should eq(["0...13/1000...1039 ++", "13...39/1143...1221 ++"])
    # The query range of the whole alignment includes the trailing gap, and the hit range spans the intron.
    hsp.query_span.to_range.should eq(0...39)
    hsp.hit_span.not_nil!.to_range.should eq(1000...1221)
  end

  it "reads a range that runs downwards as the reverse strand" do
    hsp = results.first["chrY"].hsps.first
    {hsp.attributes["target_strand"], hsp.attributes["query_strand"]}.should eq({"-", "."})
    ranges(hsp).should eq(["5...15/870...900 +-", "15...30/800...860 +-"])
  end

  it "reads an ungapped alignment as one fragment" do
    hsp = results[1].hits.first.hsps.first
    hsp.fragments.size.should eq(1)
    hsp.query_span.to_range.should eq(0...20)
    hsp.hit_span.not_nil!.to_range.should eq(5...25)
  end

  describe "bare vulgar and cigar lines" do
    cigar = exonerate("cigar.out")

    it "prefers the vulgar line when the cigar line repeats it" do
      cigar.map(&.id).should eq(%w[est1 est2])
      hsp = cigar[0].hits.first.hsps.first
      hsp.attributes.has_key?("vulgar").should be_true
      hsp.attributes.has_key?("cigar").should be_false
      hsp.fragments.size.should eq(2)
      hsp.query_span.to_range.should eq(0...45)
      hsp.hit_span.not_nil!.to_range.should eq(100...155)
      cigar[0].description.should be_nil
    end

    it "reads a cigar line: I and D are gaps, M is a fragment" do
      text = "cigar: e 0 50 + g 100 155 + 90 M 20 D 10 M 25 I 5\n"
      hsp = SIO::Exonerate.parse(text).first.hits.first.hsps.first
      hsp.attributes["cigar"].should eq("M 20 D 10 M 25 I 5")
      hsp.fragments.map { |fragment| {fragment.query_span.to_range, fragment.hit_span.not_nil!.to_range} }.to_a.should eq(
        [{0_i64...20_i64, 100_i64...120_i64}, {20_i64...45_i64, 130_i64...155_i64}])
    end

    it "reads a cigar line on the reverse strands" do
      hsp = cigar[1].hits.first.hsps.first
      {hsp.fragments.first.query_span.strand, hsp.fragments.first.hit_span.not_nil!.strand}.should eq(
        {Bio::Strand::Reverse, Bio::Strand::Reverse})
      hsp.hit_span.not_nil!.to_range.should eq(470...500)
    end
  end

  it "makes one fragment from a header alone (--showvulgar no)" do
    text = <<-OUT
      C4 Alignment:
      ------------
               Query: q1 a query
              Target: t1 a target
               Model: affine:local
           Raw score: 42
         Query range: 3 -> 30
        Target range: 90 -> 60
      -- completed exonerate analysis
      OUT
    result = SIO::Exonerate.parse(text).first
    result.description.should eq("a query")
    hsp = result["t1"].hsps.first
    hsp.score.should eq(42.0)
    hsp.attributes["blocks"].should be_false
    ranges(hsp).should eq(["3...30/60...90 +-"])
  end

  it "groups only consecutive alignments of one query" do
    text = <<-OUT
      vulgar: a 0 5 + t 0 5 + 5 M 5 5
      vulgar: b 0 5 + t 0 5 + 5 M 5 5
      vulgar: a 0 5 + u 0 5 + 5 M 5 5
      OUT
    SIO::Exonerate.parse(text).map(&.id).should eq(%w[a b a])
  end

  it "yields results to a block and reads from an IO" do
    ids = [] of String?
    SIO::Exonerate.parse(IO::Memory.new("vulgar: a 0 5 + t 0 5 + 5 M 5 5\n")) { |result| ids << result.id }
    ids.should eq(["a"])
  end

  it "is empty without alignments" do
    SIO::Exonerate.parse("Command line: [exonerate]\n-- completed exonerate analysis\n").should be_empty
  end

  describe "malformed lines" do
    it "rejects a short line, a bad number, an unknown operation, and operations that miss the end" do
      expect_raises(Bio::ParseError, "vulgar: line has 6 fields; expected at least 10") { SIO::Exonerate.parse("vulgar: a 0 5 + t\n") }
      expect_raises(Bio::ParseError, %(Invalid query start "x")) { SIO::Exonerate.parse("vulgar: a x 5 + t 0 5 + 5 M 5 5\n") }
      expect_raises(Bio::ParseError, %(Invalid score "high")) { SIO::Exonerate.parse("vulgar: a 0 5 + t 0 5 + high M 5 5\n") }
      expect_raises(Bio::ParseError, %(Unknown vulgar operation "Z")) { SIO::Exonerate.parse("vulgar: a 0 5 + t 0 5 + 5 Z 5 5\n") }
      expect_raises(Bio::ParseError, %(Unknown cigar operation "X")) { SIO::Exonerate.parse("cigar: a 0 5 + t 0 5 + 5 X 5\n") }
      expect_raises(Bio::ParseError, "not a multiple of three") { SIO::Exonerate.parse("vulgar: a 0 5 + t 0 5 + 5 M 5\n") }
      expect_raises(Bio::ParseError, "Operations end at 4/4, not at the stated 5/5") { SIO::Exonerate.parse("vulgar: a 0 5 + t 0 5 + 5 M 4 4\n") }
      expect_raises(Bio::ParseError, %(Invalid query length "n")) { SIO::Exonerate.parse("vulgar: a 0 5 + t 0 5 + 5 M n 5\n") }
    end

    it "names the query in the error" do
      error = expect_raises(Bio::ParseError) do
        SIO::Exonerate.parse("C4 Alignment:\n   Query: qq desc\n  Target: t\nvulgar: qq 0 5 + t 0 5 + 5 M 4 4\n")
      end
      error.entry_id.should eq("qq")
      error.line_number.should eq(4)
    end

    it "rejects a header without its ranges" do
      expect_raises(Bio::ParseError, "without Query range") { SIO::Exonerate.parse("C4 Alignment:\n   Query: q\n  Target: t\n") }
      expect_raises(Bio::ParseError, "Invalid Query range") do
        SIO::Exonerate.parse("C4 Alignment:\n   Query: q\n  Target: t\n Query range: a -> b\nTarget range: 1 -> 2\n")
      end
    end
  end
end
