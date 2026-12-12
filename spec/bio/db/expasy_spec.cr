require "../../spec_helper"
require "../../../src/bio/db/expasy/rest"

private class StubExPASyTransport < Bio::ExPASy::REST::Transport
  record Request, method : Symbol, url : String, body : String?, time : Time::Span
  private record Reply, status : Int32, body : String, headers : HTTP::Headers, error : String?

  getter requests = [] of Request
  @replies = Deque(Reply).new

  def initialize(@clock : Bio::NCBI::Clock = FakeClock.new)
  end

  def reply(body : String, status : Int32 = 200, headers : HTTP::Headers = HTTP::Headers.new) : self
    @replies << Reply.new(status, body, headers, nil)
    self
  end

  def fail(message : String = "Connection reset") : self
    @replies << Reply.new(0, "", HTTP::Headers.new, message)
    self
  end

  def get(url : String) : HTTP::Client::Response
    @requests << Request.new(:get, url, nil, @clock.now)
    dispatch(url)
  end

  def post(url : String, form : String) : HTTP::Client::Response
    @requests << Request.new(:post, url, form, @clock.now)
    dispatch(url)
  end

  private def dispatch(url : String) : HTTP::Client::Response
    r = @replies.shift? || raise "Unexpected request: #{url}"
    raise Bio::ExPASy::REST::Transport::Error.new(r.error) if r.error
    HTTP::Client::Response.new(HTTP::Status.new(r.status), r.body, r.headers)
  end
end

describe Bio::ExPASy::Enzyme do
  it "parses the recorded CC BY 4.0 ExPASy ENZYME 1.1.1.27 entry" do
    entry = Bio::ExPASy::Enzyme.parse(File.read(fixture_path("expasy", "enzyme_1.1.1.27.txt")))
    entry.id.should eq("1.1.1.27")
    entry.description.should eq("L-lactate dehydrogenase.")
    entry.transferred?.should be_false
    entry.deleted?.should be_false
    entry.catalytic_activity.should eq(["(S)-lactate + NAD(+) = pyruvate + NADH + H(+)."])
    entry.alternative_names.should eq(["L-lactic acid dehydrogenase.", "L-lactic dehydrogenase."])
    entry.comments.size.should eq(2)
    entry.swissprot_refs.size.should be > 50
    entry.swissprot_refs.first.accession.should eq("Q81RW4")
    entry.swissprot_refs.first.entry_name.should eq("LDH1_BACAN")
  end

  it "parses PR (PROSITE) and CF (cofactor) lines in ENZYME records" do
    raw = "ID   1.1.1.1\nDE   Alcohol dehydrogenase.\nCF   Zn(2+).\nPR   PROSITE; PDOC00058;\nDR   P00325, ADH1B_HUMAN;\n//\n"
    entry = Bio::ExPASy::Enzyme.parse(raw)
    entry.cofactors.should eq(["Zn(2+)."])
    entry.prosite_refs.should eq(["PDOC00058"])
  end

  it "parses transferred and multi-entry ENZYME records and skips CC headers" do
    transferred = Bio::ExPASy::Enzyme.parse(File.read(fixture_path("expasy", "enzyme_1.1.1.32_transferred.txt")))
    transferred.id.should eq("1.1.1.32")
    transferred.transferred?.should be_true
    transferred.transferred_to.should eq(["1.1.1.1"])

    multi = "CC   Copyright header\n//\n" +
            File.read(fixture_path("expasy", "enzyme_1.1.1.32_transferred.txt")) +
            "ID   1.1.1.999\nDE   Deleted entry.\n//\n"
    entries = Bio::ExPASy::Enzyme.parse_all(multi)
    entries.size.should eq(2)
    entries[0].id.should eq("1.1.1.32")
    entries[1].deleted?.should be_true
  end

  it "raises ParseError on malformed ENZYME records" do
    expect_raises(Bio::ParseError, /Missing ID/) { Bio::ExPASy::Enzyme.parse("DE   orphan.\n//\n") }
    expect_raises(Bio::ParseError, /Invalid EC/) { Bio::ExPASy::Enzyme.parse("ID   bad.ec\nDE   x.\n//\n") }
    expect_raises(Bio::ParseError, /Unknown ENZYME line code/) { Bio::ExPASy::Enzyme.parse("ID   1.1.1.1\nZZ   bad\n//\n") }
    expect_raises(Bio::ParseError, /Malformed ENZYME DR/) { Bio::ExPASy::Enzyme.parse("ID   1.1.1.1\nDR   NO_COMMA;\n//\n") }
  end
end

describe Bio::ExPASy::Prosite do
  it "exposes Bio::PROSITE with ProRule PR cross-references" do
    raw = <<-PROSITE
    ID   DEMO_SITE; PATTERN.
    AC   PS99001;
    DE   Synthetic site.
    PA   N-{P}-[ST]-{P}.
    PR   PRU99001;
    DO   PDOC99001;
    //
    PROSITE
    entry = Bio::ExPASy::Prosite.new(raw)
    entry.ac.should eq("PS99001")
    entry.prorule_xref.should eq(["PRU99001"])
    entry.pdoc_xref.should eq("PDOC99001")
  end
end

describe Bio::ExPASy::Prodoc do
  it "parses multi-entry PRODOC files with cross-refs and bibliographic references" do
    docs = Bio::ExPASy::Prodoc.parse_all(File.read(fixture_path("expasy", "prodoc_demo.doc")))
    docs.size.should eq(2)

    first = docs[0]
    first.accession.should eq("PDOC99001")
    first.prosite_refs.map(&.accession).should eq(["PS99001", "PS99002"])
    first.prosite_refs[0].name.should eq("DEMO_SITE")
    first.text.should contain("Consensus pattern")
    first.references.size.should eq(2)
    first.references[0].number.should eq(1)
    first.references[0].authors.should contain("Author A.B.")
    first.references[0].title.should eq("Synthetic documentation entry for testing.")
    first.references[0].pubmed.should eq("99000001")
    first.references[0].doi.should eq("10.1000/demo.2026.001")

    docs[1].accession.should eq("PDOC99002")
    docs[1].references.should be_empty
  end

  it "raises ParseError on malformed PRODOC entries" do
    expect_raises(Bio::ParseError, /Missing \{PDOC/) { Bio::ExPASy::Prodoc.parse("{BEGIN}\ntext\n{END}\n") }
    expect_raises(Bio::ParseError, /Missing \{BEGIN\}/) { Bio::ExPASy::Prodoc.parse("{PDOC00001}\n") }
    expect_raises(Bio::ParseError, /Missing \{END\}/) { Bio::ExPASy::Prodoc.parse("{PDOC00001}\n{BEGIN}\nunterminated\n") }
  end
end

describe Bio::ExPASy::ScanProsite do
  it "parses ScanProsite XML matchsets with pattern and profile hits" do
    result = Bio::ExPASy::ScanProsite.parse_xml(File.read(fixture_path("expasy", "scanprosite_demo.xml")))
    result.n_match.should eq(2)
    result.n_seq.should eq(1)
    result.matches.size.should eq(2)

    m1 = result.matches[0]
    {m1.sequence_ac, m1.sequence_id, m1.start, m1.stop, m1.signature_ac, m1.signature_id, m1.level_tag}.should eq(
      {"Q9DEMO1", "DEMO_SYNTH", 10, 22, "PS99001", "DEMO_SITE", "(0)"}
    )
    m1.score.should be_nil

    m2 = result.matches[1]
    m2.signature_ac.should eq("PS99002")
    m2.score.should eq(14.75)
    m2.level.should eq(0)
  end

  it "raises ParseError on empty, malformed, or incomplete ScanProsite XML" do
    expect_raises(Bio::ParseError) { Bio::ExPASy::ScanProsite.parse_xml("") }
    expect_raises(Bio::ParseError) { Bio::ExPASy::ScanProsite.parse_xml("<bad>") }
    expect_raises(Bio::ParseError) { Bio::ExPASy::ScanProsite.parse_xml("<other/>") }
    expect_raises(Bio::ParseError) do
      Bio::ExPASy::ScanProsite.parse_xml("<scanprosite_response><matchset><match><sequence_ac>P1</sequence_ac><signature_ac>PS1</signature_ac><start>abc</start><stop>5</stop></match></matchset></scanprosite_response>")
    end
  end
end

describe Bio::ExPASy::Cellosaurus do
  it "parses the recorded CC BY 4.0 Cellosaurus CVCL_0001 entry and skips API bibliography blocks" do
    entries = Bio::ExPASy::Cellosaurus.parse_all(File.read(fixture_path("expasy", "cellosaurus_CVCL_0001.txt")))
    entries.size.should eq(1)
    entry = entries.first
    entry.id.should eq("HEL")
    entry.accession.should eq("CVCL_0001")
    entry.synonyms.should contain("Human ErythroLeukemia")
    entry.cross_references.any? { |x| x.database == "BTO" && x.identifier == "BTO_0000565" }.should be_true
    entry.references.any? { |r| r.database == "PubMed" && r.identifier == "2985879" }.should be_true
    entry.diseases.any? { |d| d.vocabulary == "NCIt" && d.identifier == "C7152" }.should be_true
    entry.species.first.taxid.should eq("9606")
    entry.species.first.name.should eq("Homo sapiens (Human)")
    entry.sex.should eq("Male")
    entry.age.should eq("30Y")
    entry.category.should eq("Cancer cell line")
    entry.str_profiles.should_not be_empty
    entry.children.any?(&.accession.==("CVCL_KS72")).should be_true
    entry.date_info.not_nil!.created.should eq("04-04-12")
    entry.date_info.not_nil!.version.should eq(50)
  end

  it "skips cellosaurus.txt header preamble and parses HI/OI/AS fields" do
    sample = <<-TXT
    ----------------------------------------------------------------------------
     Cellosaurus header
    ____________________________________________________________________________
    ID   DemoLine
    AC   CVCL_9999
    AS   CVCL_8888
    OX   NCBI_TaxID=9606; ! Homo sapiens
    HI   CVCL_0001 ! HEL
    OI   CVCL_0002 ! SisterLine
    CA   Transformed cell line
    //
    TXT
    entries = Bio::ExPASy::Cellosaurus.parse_all(sample)
    entries.size.should eq(1)
    e = entries.first
    e.secondary_accessions.should eq(["CVCL_8888"])
    e.hierarchy.first.accession.should eq("CVCL_0001")
    e.same_origin.first.accession.should eq("CVCL_0002")
  end

  it "raises ParseError on malformed Cellosaurus records" do
    expect_raises(Bio::ParseError, /Missing AC/) { Bio::ExPASy::Cellosaurus.parse("ID   OnlyId\n//\n") }
    expect_raises(Bio::ParseError, /Invalid Cellosaurus accession/) { Bio::ExPASy::Cellosaurus.parse("ID   X\nAC   BAD_1\n//\n") }
    expect_raises(Bio::ParseError, /Malformed Cellosaurus DI/) { Bio::ExPASy::Cellosaurus.parse("ID   X\nAC   CVCL_0001\nDI   only_one\n//\n") }
  end
end

describe Bio::ExPASy::REST do
  it "fetches ENZYME, PROSITE, PRODOC, Cellosaurus, and ScanProsite through pluggable transport" do
    clock = FakeClock.new
    transport = StubExPASyTransport.new(clock)
      .reply(File.read(fixture_path("expasy", "enzyme_1.1.1.27.txt")))
      .reply(File.read(fixture_path("expasy", "prodoc_demo.doc")))
      .reply(File.read(fixture_path("expasy", "cellosaurus_CVCL_0001.txt")))
      .reply(File.read(fixture_path("expasy", "scanprosite_demo.xml")))

    client = Bio::ExPASy::REST.new(
      transport: transport,
      rate_limiter: Bio::NCBI::RateLimiter.new(3.0, clock),
      clock: clock
    )

    client.enzyme("1.1.1.27").id.should eq("1.1.1.27")
    client.prodoc("PDOC00001").accession.should eq("PDOC99001")
    client.cellosaurus("CVCL_0001").id.should eq("HEL")
    scan = client.scan_prosite("P04637", sig: "PS00348")
    scan.matches.size.should eq(2)

    transport.requests.size.should eq(4)
    transport.requests[0].url.should eq("https://enzyme.expasy.org/EC/1.1.1.27.txt")
    transport.requests[1].url.should eq("https://prosite.expasy.org/PDOC00001.txt")
    transport.requests[2].url.should eq("https://api.cellosaurus.org/cell-line/CVCL_0001?format=txt")
    transport.requests[3].method.should eq(:post)
    transport.requests[3].body.not_nil!.should contain("seq=P04637")
    transport.requests[3].body.not_nil!.should contain("sig=PS00348")
    # Rate limiter spaced 4 requests at 1/3 s each -> 3 sleeps.
    clock.sleeps.size.should eq(3)
  end

  it "retries transient HTTP 429 with Retry-After and raises NetworkError on 404" do
    clock = FakeClock.new
    transport = StubExPASyTransport.new(clock)
      .reply("Too Many Requests", status: 429, headers: HTTP::Headers{"Retry-After" => "5"})
      .reply(File.read(fixture_path("expasy", "enzyme_1.1.1.32_transferred.txt")))
      .reply("Not Found", status: 404)

    client = Bio::ExPASy::REST.new(
      transport: transport,
      rate_limiter: Bio::NCBI::RateLimiter.new(10.0, FakeClock.new),
      clock: clock,
      max_retries: 2
    )

    client.enzyme("1.1.1.32").transferred?.should be_true
    clock.sleeps.should eq([5.seconds])

    ex = expect_raises(Bio::NetworkError) { client.enzyme("9.9.9.9") }
    ex.status_code.should eq(404)
  end

  it "validates identifiers before sending requests" do
    transport = StubExPASyTransport.new
    client = Bio::ExPASy::REST.new(transport: transport, rate_limiter: Bio::NCBI::RateLimiter.new(10.0, FakeClock.new))
    expect_raises(ArgumentError) { client.enzyme("bad/ec") }
    expect_raises(ArgumentError) { client.prosite("NOT_PS") }
    expect_raises(ArgumentError) { client.prodoc("PS00001") }
    expect_raises(ArgumentError) { client.cellosaurus("HeLa") }
    expect_raises(ArgumentError) { client.scan_prosite("   ") }
    transport.requests.should be_empty
  end

  network_it "fetches live ENZYME, Cellosaurus, and ScanProsite data from ExPASy" do
    client = Bio::ExPASy::REST.new
    client.enzyme("1.1.1.27").description.should contain("lactate dehydrogenase")
    client.cellosaurus("CVCL_0001").id.should eq("HEL")
    result = client.scan_prosite("P04637")
    result.matches.any?(&.signature_ac.==("PS00348")).should be_true
  end
end
