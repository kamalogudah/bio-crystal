require "../../spec_helper"

private def span(first : Int, last : Int, strand = Bio::Strand::Forward)
  Bio::Span.from_one_based(first, last, strand: strand)
end

private def fragment(q : Bio::Span, h : Bio::Span? = nil, query_seq : String? = nil, hit_seq : String? = nil,
                     midline : String? = nil, identity_count : Int32? = nil, gap_count : Int32? = nil,
                     align_len : Int32? = nil, query_frame : Int32? = nil)
  Bio::SearchIO::Fragment.new(query_span: q, hit_span: h, query_seq: query_seq, hit_seq: hit_seq, midline: midline,
    identity_count: identity_count, gap_count: gap_count, align_len: align_len, query_frame: query_frame)
end

describe Bio::SearchIO::HSP do
  it "needs a fragment" do
    expect_raises(ArgumentError, "at least one fragment") { Bio::SearchIO::HSP.new(fragments: [] of Bio::SearchIO::Fragment) }
  end

  it "covers its fragments with one span, with the first fragment's strand" do
    hsp = Bio::SearchIO::HSP.new(fragments: [
      fragment(span(11, 20, Bio::Strand::Reverse), span(101, 110)),
      fragment(span(31, 40, Bio::Strand::Reverse), span(201, 210)),
    ])
    hsp.query_span.to_range.should eq(10...40)
    hsp.query_span.strand.should eq(Bio::Strand::Reverse)
    hsp.hit_span.not_nil!.to_range.should eq(100...210)
    hsp.fragments.size.should eq(2)
  end

  it "has no hit span when a fragment has none" do
    hsp = Bio::SearchIO::HSP.new(fragments: [fragment(span(1, 5), span(1, 5)), fragment(span(9, 12))])
    hsp.hit_span.should be_nil
    hsp.query_span.to_range.should eq(0...12)
  end

  it "sums the counts of its fragments unless the layout gave its own" do
    fragments = [fragment(span(1, 5), identity_count: 4, gap_count: 0, align_len: 5),
                 fragment(span(11, 15), identity_count: 3, gap_count: 1, align_len: 6)]
    hsp = Bio::SearchIO::HSP.new(fragments: fragments)
    {hsp.identity_count, hsp.gap_count, hsp.align_len}.should eq({7, 1, 11})
    hsp.percent_identity.not_nil!.should be_close(100.0 * 7 / 11, 1e-9)
    hsp.positive_count.should be_nil

    own = Bio::SearchIO::HSP.new(fragments: fragments, identity_count: 9, align_len: 10, percent_identity: 88.5)
    {own.identity_count, own.align_len, own.percent_identity}.should eq({9, 10, 88.5})
  end

  it "has no percent identity without an alignment length, or with a zero one" do
    Bio::SearchIO::HSP.new(fragments: [fragment(span(1, 5), identity_count: 5)]).percent_identity.should be_nil
    Bio::SearchIO::HSP.new(fragments: [fragment(span(1, 5), identity_count: 0, align_len: 0)]).percent_identity.should be_nil
  end

  it "joins the aligned rows of its fragments only when every fragment has them" do
    a = fragment(span(1, 3), query_seq: "ACG", hit_seq: "AC-", midline: "|| ")
    b = fragment(span(5, 6), query_seq: "TT", hit_seq: "TT", midline: "||")
    hsp = Bio::SearchIO::HSP.new(fragments: [a, b])
    {hsp.query_seq, hsp.hit_seq, hsp.midline}.should eq({"ACGTT", "AC-TT", "|| ||"})
    Bio::SearchIO::HSP.new(fragments: [a, fragment(span(5, 6))]).query_seq.should be_nil
  end

  it "keeps its fragments read-only" do
    hsp = Bio::SearchIO::HSP.new(fragments: [fragment(span(1, 3))])
    expect_raises(Exception) { hsp.fragments[0] = fragment(span(1, 2)) }
  end
end

describe Bio::SearchIO::Fragment do
  it "flips the strands of a reverse-complement match that marks the query" do
    psl = fragment(span(11, 70, Bio::Strand::Reverse), span(341, 400), query_frame: -1)
    psl.opposite_strands?.should be_true
    flipped = psl.query_forward
    flipped.query_span.strand.should eq(Bio::Strand::Forward)
    flipped.hit_span.not_nil!.strand.should eq(Bio::Strand::Reverse)
    flipped.query_span.to_range.should eq(10...70)
    flipped.hit_span.not_nil!.to_range.should eq(340...400)
    flipped.query_frame.should eq(-1)
  end

  it "leaves a forward query alone" do
    blast = fragment(span(11, 70), span(341, 400, Bio::Strand::Reverse))
    blast.query_forward.should be(blast)
    fragment(span(1, 5), span(1, 5)).opposite_strands?.should be_false
    fragment(span(1, 5)).opposite_strands?.should be_false
  end
end

describe Bio::SearchIO::Hit do
  it "takes its scores from the best HSP unless it has its own" do
    hsp = Bio::SearchIO::HSP.new(fragments: [fragment(span(1, 5))], bitscore: 50.0, evalue: 1e-9)
    Bio::SearchIO::Hit.new(id: "h", hsps: [hsp]).evalue.should eq(1e-9)
    own = Bio::SearchIO::Hit.new(id: "h", hsps: [hsp], bitscore: 99.0, evalue: 0.5)
    {own.bitscore, own.evalue}.should eq({99.0, 0.5})
    summary = Bio::SearchIO::Hit.new(id: "h", bitscore: 12.0, evalue: 3.0)
    {summary.bitscore, summary.evalue, summary.best_hsp}.should eq({12.0, 3.0, nil})
    Bio::SearchIO::Hit.new(id: "h").evalue.should be_nil
  end

  it "lists the fragments of all HSPs" do
    one = Bio::SearchIO::HSP.new(fragments: [fragment(span(1, 5)), fragment(span(7, 9))])
    two = Bio::SearchIO::HSP.new(fragments: [fragment(span(20, 25))])
    Bio::SearchIO::Hit.new(id: "h", hsps: [one, two]).fragments.size.should eq(3)
  end
end

describe Bio::SearchIO::QueryResult do
  hits = [Bio::SearchIO::Hit.new(id: "a", evalue: 1e-5), Bio::SearchIO::Hit.new(id: "b", evalue: 0.5),
          Bio::SearchIO::Hit.new(id: "c")]
  result = Bio::SearchIO::QueryResult.new(format: Bio::SearchIO::Format::BlastTabular, hits: hits, id: "q")

  it "is a collection of hits looked up by id or position" do
    result.size.should eq(3)
    result.empty?.should be_false
    result["b"].evalue.should eq(0.5)
    result["z"]?.should be_nil
    result[0].id.should eq("a")
    result.map(&.id).should eq(%w[a b c])
    expect_raises(KeyError, %(No hit "z")) { result["z"] }
  end

  it "filters by E-value and skips hits without one" do
    result.hits_below(1.0).map(&.id).should eq(%w[a b])
    result.hits_below(1e-9).should be_empty
  end

  it "defaults to an empty result" do
    empty = Bio::SearchIO::QueryResult.new(format: Bio::SearchIO::Format::Hhr)
    empty.empty?.should be_true
    empty.hsps.should be_empty
    {empty.iteration, empty.id, empty.message}.should eq({1, nil, nil})
  end
end

describe Bio::SearchIO::Format do
  it "names every layout for errors, and marks the XML ones" do
    Bio::SearchIO::Format.values.each { |format| format.error_name.should_not be_empty }
    Bio::SearchIO::Format.values.select(&.xml?).should eq([Bio::SearchIO::Format::BlastXML,
                                                           Bio::SearchIO::Format::BlastXML2,
                                                           Bio::SearchIO::Format::InterProScanXML])
  end
end
