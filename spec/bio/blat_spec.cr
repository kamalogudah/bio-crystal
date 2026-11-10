require "../spec_helper"

# spec/fixtures/blat holds original PSL files built to the UCSC PSL
# specification (see LICENSES/provenance.md). Scores, identities, and block
# coordinates were compared with BioRuby 2.0.6's Bio::Blat::Report on the
# same files. BioRuby has no BLAT tests.

private def psl(name : String) : Bio::Blat::Report
  Bio::Blat::Report.open(fixture_path("blat", name))
end

describe Bio::Blat::Report do
  report = psl("mrna.psl")

  it "reads the psLayout header" do
    report.psl_version.should eq("3")
    report.columns.not_nil!.first(4).should eq(["match", "mismatch", "rep. match", "N's"])
    report.columns.not_nil!.last(3).should eq(["blockSizes", "qStarts", "tStarts"])
    report.columns.not_nil!.size.should eq(21)
  end

  it "reads every column of a forward hit" do
    hit = report.hits[0]
    {hit.matches, hit.mismatches, hit.rep_matches, hit.n_count, hit.strand}.should eq({98, 2, 0, 0, "+"})
    {hit.query.name, hit.query.size, hit.query.start, hit.query.end, hit.query.gap_count, hit.query.gap_bases}
      .should eq({"mrna1", 100, 0, 100, 0, 0})
    {hit.target.name, hit.target.size, hit.target.start, hit.target.end, hit.target.gap_count, hit.target.gap_bases}
      .should eq({"genome1", 500, 100, 360, 1, 160})
    {hit.block_count, hit.block_sizes, hit.query.starts, hit.target.starts}.should eq({2, [40, 60], [0, 40], [100, 300]})
    {hit.query_span, hit.target_span}.should eq({Bio::Span.new(0, 100), Bio::Span.new(100, 360)})
    hit.blocks.map { |block| {block.query_span.to_range, block.target_span.to_range} }.to_a
      .should eq([{0...40, 100...140}, {40...100, 300...360}])
    {hit.query.seqs, hit.blocks[0].qseq}.should eq({nil, nil})
  end

  it "converts minus-strand block starts to forward spans" do
    hit = report.hits[1]
    {hit.strand, hit.query_strand, hit.target_strand}.should eq({"-", Bio::Strand::Reverse, Bio::Strand::Forward})
    hit.query.starts.should eq([10, 50])
    hit.query_span.should eq(Bio::Span.new(0, 90, strand: Bio::Strand::Reverse))
    hit.blocks.map(&.query_span).to_a.should eq([Bio::Span.new(50, 90, strand: Bio::Strand::Reverse),
                                                 Bio::Span.new(0, 50, strand: Bio::Strand::Reverse)])
    hit.blocks.map(&.target_span.to_range).to_a.should eq([50...90, 110...160])
  end

  it "scores and rates hits as UCSC (and BioRuby) do" do
    report.hits.map(&.score).to_a.should eq([95, 79, 53])
    report.hits.map(&.milli_bad).to_a.should eq([20, 55, 107])
    report.hits.map(&.percent_identity.round(1)).to_a.should eq([98.0, 94.5, 89.3])
    report.hits[2].milli_bad(mrna: false).should eq(report.hits[2].milli_bad)
  end

  it "groups hits by query" do
    report.queries.keys.should eq(["mrna1", "mrna2"])
    report.queries["mrna1"].map(&.target.name).should eq(["genome1", "genome2"])
  end

  it "reads headerless (-noHead) output the same" do
    plain = psl("mrna-nohead.psl")
    {plain.psl_version, plain.columns}.should eq({nil, nil})
    plain.hits.map(&.score).should eq(report.hits.map(&.score))
  end

  it "reads translated pslx hits, protein blocks spanning three bases each" do
    prot = psl("protein.pslx")
    hit = prot.hits[0]
    {hit.strand, hit.query_unit, hit.target_unit, hit.protein?}.should eq({"++", 1, 3, true})
    hit.blocks.map { |block| {block.query_span.to_range, block.target_span.to_range} }.to_a
      .should eq([{0...20, 30...90}, {20...40, 200...260}])
    {hit.blocks[0].qseq, hit.blocks[0].tseq}.should eq({"mkvlaagivalllaagcssh", "mkvlaagivalllaagcssh"})
    {hit.score, hit.percent_identity}.should eq({113, 97.5})
    minus = prot.hits[1]
    {minus.target_strand, minus.target_span}.should eq({Bio::Strand::Reverse, Bio::Span.new(100, 160, strand: Bio::Strand::Reverse)})
    minus.blocks[0].target_span.should eq(Bio::Span.new(100, 160, strand: Bio::Strand::Reverse))
    {minus.score, minus.percent_identity}.should eq({48, 90.0})
  end

  describe "boundaries" do
    row = "10\t0\t0\t0\t0\t0\t0\t0\t+\tq\t10\t0\t10\tt\t20\t5\t15\t1\t10,\t0,\t5,"

    it "reads empty input and a single row" do
      Bio::Blat::Report.new("").hits.should be_empty
      Bio::Blat::Report.new(row + "\n").hits[0].target_span.should eq(Bio::Span.new(5, 15))
    end

    it "raises with the line for malformed rows" do
      error = expect_raises(Bio::ParseError, /PSL row has 20 columns/) { Bio::Blat::Report.new("\n" + row.rpartition('\t')[0]) }
      {error.format, error.line_number}.should eq({"PSL", 2})
      expect_raises(Bio::ParseError, /Invalid mismatch count "x"/) { Bio::Blat::Report.new(row.sub("10\t0\t0\t0", "10\tx\t0\t0")) }
      expect_raises(Bio::ParseError, /Invalid strand "\*"/) { Bio::Blat::Report.new(row.sub("\t+\t", "\t*\t")) }
      expect_raises(Bio::ParseError, /blockCount is 2/) { Bio::Blat::Report.new(row.sub("\t1\t10,", "\t2\t10,")) }
      expect_raises(Bio::ParseError, /Query region 0-11 outside 0-10/) { Bio::Blat::Report.new(row.sub("q\t10\t0\t10", "q\t10\t0\t11")) }
      expect_raises(Bio::ParseError, /neither the block sizes' sum/) { Bio::Blat::Report.new(row.sub("t\t20\t5\t15", "t\t20\t5\t17")) }
      expect_raises(Bio::ParseError, /Target block 6-16 outside the aligned region 5-15/) { Bio::Blat::Report.new(row.sub("0,\t5,", "0,\t6,")) }
      expect_raises(Bio::ParseError, /Invalid target start "-1"/) { Bio::Blat::Report.new(row.sub("0,\t5,", "0,\t-1,")) }
      expect_raises(Bio::ParseError, /Expected a psLayout header/) { Bio::Blat::Report.new("match\tmismatch\n") }
      expect_raises(Bio::ParseError, /without its dashed line/) { Bio::Blat::Report.new("psLayout version 3\n\nmatch\n") }
    end
  end
end
