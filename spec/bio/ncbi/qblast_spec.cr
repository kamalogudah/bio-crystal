require "../../spec_helper"
require "../../../src/bio/ncbi/qblast"

# Responses in spec/fixtures/search_io/qblast were written to the layout of
# NCBI's BLAST URL API (see record.sh to re-record them from the service); the
# report is the original BLAST+ XML in spec/fixtures/blast. Every example
# replays them through ReplayTransport and runs offline. The live example at
# the end is tagged `network`.

private BLAST_URL = Bio::NCBI::QBlast::BASE_URL

private def qblast_fixture(name : String) : String
  File.read(fixture_path("search_io", "qblast", name))
end

private def qblast_client(transport : ReplayTransport, *, clock : Bio::NCBI::Clock = FakeClock.new,
                          max_retries : Int32 = 3)
  Bio::NCBI::QBlast.new(email: "dev@example.org", transport: transport, clock: clock,
    rate_limiter: Bio::NCBI::RateLimiter.new(0.1, FakeClock.new), max_retries: max_retries)
end

describe Bio::NCBI::QBlast do
  describe "#submit" do
    it "POSTs the search to Blast.cgi and reads the request ID and time estimate" do
      transport = ReplayTransport.new.reply_body(qblast_fixture("put.html"))
      job = qblast_client(transport).submit("blastp", "swissprot", ">q\nMQIFVKTLTG", expect: 1e-5,
        hitlist_size: 3, word_size: 6, matrix: "BLOSUM62", filter: "F", entrez_query: "human[orgn]",
        megablast: false, service: "plain", params: {"NUCL_REWARD" => "2"})

      job.should eq(Bio::NCBI::QBlast::Job.new("QB7XK2M901R", 18))
      request = transport.requests.first
      request.url.should eq(BLAST_URL)
      request.form.to_h.should eq({
        "CMD" => "Put", "PROGRAM" => "blastp", "DATABASE" => "swissprot", "QUERY" => ">q\nMQIFVKTLTG",
        "EXPECT" => "1.0e-5", "HITLIST_SIZE" => "3", "WORD_SIZE" => "6", "MATRIX_NAME" => "BLOSUM62",
        "FILTER" => "F", "ENTREZ_QUERY" => "human[orgn]", "MEGABLAST" => "off", "SERVICE" => "plain",
        "NUCL_REWARD" => "2", "TOOL" => "bio-crystal", "EMAIL" => "dev@example.org",
      })
    end

    it "sends no email when there is none, and a custom tool" do
      transport = ReplayTransport.new.reply_body(qblast_fixture("put.html"))
      Bio::NCBI::QBlast.new(email: nil, tool: "my-pipeline", transport: transport, clock: FakeClock.new,
        rate_limiter: Bio::NCBI::RateLimiter.new(0.1, FakeClock.new)).submit("blastn", "nt", "ACGT")
      transport.requests.first.form.to_h.has_key?("EMAIL").should be_false
      transport.requests.first["TOOL"].should eq("my-pipeline")
    end

    it "checks the arguments before sending anything" do
      transport = ReplayTransport.new
      client = qblast_client(transport)
      expect_raises(ArgumentError, %(Unknown BLAST program "megablast")) { client.submit("megablast", "nt", "ACGT") }
      expect_raises(ArgumentError, "database must not be empty") { client.submit("blastn", " ", "ACGT") }
      expect_raises(ArgumentError, "query must not be empty") { client.submit("blastn", "nt", "") }
      expect_raises(ArgumentError, %(Parameter "cmd" is set by the client)) { client.submit("blastn", "nt", "ACGT", params: {"cmd" => "Delete"}) }
      expect_raises(ArgumentError, "email must not contain whitespace") { Bio::NCBI::QBlast.new(email: "a b") }
      expect_raises(ArgumentError, "poll_interval must be positive") { Bio::NCBI::QBlast.new(poll_interval: 0.seconds) }
      transport.requests.should be_empty
    end

    it "raises NetworkError with NCBI's explanation when it gives an error page" do
      transport = ReplayTransport.new.reply_body(qblast_fixture("put_error.html"))
      error = expect_raises(Bio::NetworkError, "did not return a request ID") do
        qblast_client(transport).submit("blastp", "nosuchdb", "MKV")
      end
      error.server_message.should eq("Message ID#24 Error: Invalid database name: nosuchdb")
      transport = ReplayTransport.new.reply_body(qblast_fixture("put_no_rid.html"))
      error = expect_raises(Bio::NetworkError) { qblast_client(transport).submit("blastp", "swissprot", "MKV") }
      error.server_message.should eq("The service is temporarily unavailable.")
    end
  end

  describe "#status" do
    it "reads each state" do
      {"status_waiting.html"      => {Bio::NCBI::QBlast::Status::Waiting, nil},
       "status_ready.html"        => {Bio::NCBI::QBlast::Status::Ready, true},
       "status_ready_nohits.html" => {Bio::NCBI::QBlast::Status::Ready, false},
       "status_failed.html"       => {Bio::NCBI::QBlast::Status::Failed, nil},
       "status_unknown.html"      => {Bio::NCBI::QBlast::Status::Unknown, nil}}.each do |file, (status, hits)|
        transport = ReplayTransport.new.reply_body(qblast_fixture(file))
        info = qblast_client(transport).status("QB7XK2M901R")
        {info.status, info.hits?}.should eq({status, hits})
        transport.requests.first.form.to_h.should eq({"CMD" => "Get", "RID" => "QB7XK2M901R",
                                                      "FORMAT_OBJECT" => "SearchInfo", "TOOL" => "bio-crystal",
                                                      "EMAIL" => "dev@example.org"})
      end
    end

    it "rejects a RID that is not alphanumeric before sending" do
      transport = ReplayTransport.new
      expect_raises(ArgumentError, "Invalid request ID") { qblast_client(transport).status("a&CMD=Delete") }
      transport.requests.should be_empty
    end

    it "fails on a page without a status" do
      transport = ReplayTransport.new.reply_body("<html>maintenance</html>")
      expect_raises(Bio::NetworkError, "gave no search status") { qblast_client(transport).status("QB7XK2M901R") }
    end
  end

  describe "#fetch and #results" do
    it "asks for the report in the format given and parses it" do
      transport = ReplayTransport.new.reply_body(File.read(fixture_path("blast", "blastp.xml")))
      results = qblast_client(transport).results("QB7XK2M901R")
      form = transport.requests.first.form
      {form["CMD"], form["RID"], form["FORMAT_TYPE"]}.should eq({"Get", "QB7XK2M901R", "XML"})
      results.should_not be_empty
      results.first.format.should eq(Bio::SearchIO::Format::BlastXML)
      results.first.hits.should_not be_empty
    end

    it "asks for tabular, text, and single-file XML2 reports" do
      {Bio::NCBI::QBlast::ResultFormat::Tabular => "Tabular", Bio::NCBI::QBlast::ResultFormat::Text => "Text",
       Bio::NCBI::QBlast::ResultFormat::XML2 => "XML2_S"}.each do |format, parameter|
        transport = ReplayTransport.new.reply_body("body")
        qblast_client(transport).fetch("QB7XK2M901R", format).should eq("body")
        transport.requests.first["FORMAT_TYPE"].should eq(parameter)
      end
    end

    it "parses a tabular report" do
      transport = ReplayTransport.new.reply_body(File.read(fixture_path("blast", "blastp.tsv")))
      results = qblast_client(transport).results("QB7XK2M901R", Bio::NCBI::QBlast::ResultFormat::Tabular)
      results.first.format.should eq(Bio::SearchIO::Format::BlastTabular)
    end

    it "raises SearchError for a failed or expired search and NetworkError for one still running" do
      transport = ReplayTransport.new.reply_body(qblast_fixture("status_failed.html"))
      expect_raises(Bio::NCBI::QBlast::SearchError, "QB7XK2M901R failed") { qblast_client(transport).fetch("QB7XK2M901R") }
      transport = ReplayTransport.new.reply_body(qblast_fixture("status_unknown.html"))
      expect_raises(Bio::NCBI::QBlast::SearchError, "expired or mistyped") { qblast_client(transport).fetch("QB7XK2M901R") }
      transport = ReplayTransport.new.reply_body(qblast_fixture("status_waiting.html"))
      expect_raises(Bio::NetworkError, "not finished (status WAITING)") { qblast_client(transport).fetch("QB7XK2M901R") }
    end
  end

  describe "#wait" do
    it "sleeps for the RTOE, then polls once a minute until the search is ready" do
      clock = FakeClock.new
      transport = ReplayTransport.new(clock)
        .reply_body(qblast_fixture("status_waiting.html"))
        .reply_body(qblast_fixture("status_waiting.html"))
        .reply_body(qblast_fixture("status_ready.html"))
      client = qblast_client(transport, clock: clock)

      info = client.wait(Bio::NCBI::QBlast::Job.new("QB7XK2M901R", 18))

      info.status.ready?.should be_true
      transport.done?.should be_true
      clock.sleeps.should eq([18.seconds, 1.minute, 1.minute])
      transport.requests.map(&.time).should eq([18.seconds, 78.seconds, 138.seconds])
    end

    it "takes a bare RID and does not sleep before the first poll" do
      clock = FakeClock.new
      transport = ReplayTransport.new(clock).reply_body(qblast_fixture("status_ready.html"))
      qblast_client(transport, clock: clock).wait("QB7XK2M901R").hits?.should be_true
      clock.sleeps.should be_empty
    end

    it "raises SearchError when the search failed or is unknown" do
      transport = ReplayTransport.new.reply_body(qblast_fixture("status_failed.html"))
      expect_raises(Bio::NCBI::QBlast::SearchError) { qblast_client(transport).wait("QB7XK2M901R") }
      transport = ReplayTransport.new.reply_body(qblast_fixture("status_unknown.html"))
      error = expect_raises(Bio::NCBI::QBlast::SearchError) { qblast_client(transport).wait("QB7XK2M901R") }
      error.status.should eq(Bio::NCBI::QBlast::Status::Unknown)
    end

    it "gives up at the time limit" do
      clock = FakeClock.new
      transport = ReplayTransport.new(clock)
      5.times { transport.reply_body(qblast_fixture("status_waiting.html")) }
      error = expect_raises(Bio::NCBI::QBlast::TimeoutError, "still running after 00:03:00") do
        qblast_client(transport, clock: clock).wait("QB7XK2M901R", timeout: 3.minutes)
      end
      error.rid.should eq("QB7XK2M901R")
      # Polls at 0, 1, 2, and 3 minutes; the next would pass the limit.
      transport.requests.size.should eq(4)
    end
  end

  describe "#search" do
    it "submits, waits, and returns parsed results" do
      clock = FakeClock.new
      transport = ReplayTransport.new(clock)
        .reply_body(qblast_fixture("put.html"))
        .reply_body(qblast_fixture("status_waiting.html"))
        .reply_body(qblast_fixture("status_ready.html"))
        .reply_body(File.read(fixture_path("blast", "blastp.xml")))
      results = qblast_client(transport, clock: clock).search("blastp", "swissprot", "MKV", hitlist_size: 5)

      results.should_not be_empty
      transport.requests.map(&.["CMD"]).should eq(%w[Put Get Get Get])
      transport.requests.last["FORMAT_TYPE"].should eq("XML")
      transport.requests[0]["HITLIST_SIZE"].should eq("5")
      transport.done?.should be_true
    end
  end

  describe "request handling" do
    it "retries transport failures and 5xx responses with backoff, then succeeds" do
      clock = FakeClock.new
      transport = ReplayTransport.new(clock).fail.reply_body("busy", 503).reply_body(qblast_fixture("put.html"))
      qblast_client(transport, clock: clock).submit("blastn", "nt", "ACGT").rid.should eq("QB7XK2M901R")
      clock.sleeps.should eq([5.seconds, 10.seconds])
    end

    it "honours Retry-After and caps the delay" do
      clock = FakeClock.new
      headers = HTTP::Headers{"Retry-After" => "3600"}
      transport = ReplayTransport.new(clock).reply_body("slow down", 429, headers).reply_body(qblast_fixture("put.html"))
      qblast_client(transport, clock: clock).submit("blastn", "nt", "ACGT")
      clock.sleeps.should eq([1.minute])
    end

    it "raises NetworkError with the attempts after the retries run out" do
      transport = ReplayTransport.new.fail.fail
      error = expect_raises(Bio::NetworkError, "NCBI BLAST request failed") do
        qblast_client(transport, max_retries: 1).submit("blastn", "nt", "ACGT")
      end
      error.attempts.should eq(2)
      error.cause.should be_a(Bio::NCBI::Transport::Error)
    end

    it "does not retry a client error, and shortens the query in the error URL" do
      query = "A" * 300
      transport = ReplayTransport.new.reply_body("<p>Error: bad request</p>", 400)
      error = expect_raises(Bio::NetworkError) { qblast_client(transport).submit("blastn", "nt", query) }
      error.status_code.should eq(400)
      error.server_message.should eq("Error: bad request")
      error.url.not_nil!.should contain("%28300+characters%29")
      error.url.not_nil!.should_not contain(query)
      transport.requests.size.should eq(1)
    end

    it "spaces requests at least ten seconds apart by default" do
      Bio::NCBI::QBlast.new(email: nil, transport: ReplayTransport.new).rate_limiter.interval.should eq(10.seconds)
    end
  end

  describe "pages recorded from NCBI (2026-11-20)" do
    it "reads the request ID and time estimate from a real Put response" do
      transport = ReplayTransport.new.reply_body(qblast_fixture("recorded_put.html"))
      qblast_client(transport).submit("blastp", "swissprot", "MQIFVKTLTG").should eq(
        Bio::NCBI::QBlast::Job.new("G14SZU7E014", 3))
    end

    it "reads WAITING from a real status page" do
      transport = ReplayTransport.new.reply_body(qblast_fixture("recorded_status_waiting.html"))
      info = qblast_client(transport).status("G14SZU7E014")
      {info.status, info.hits?}.should eq({Bio::NCBI::QBlast::Status::Waiting, nil})
    end
  end

  describe "NCBI response parsing" do
    it "reads the QBlastInfo block" do
      Bio::NCBI::QBlast.info_block("x QBlastInfoBegin\n\tRID = AB1\n\tRTOE = 5\nQBlastInfoEnd y")
        .should eq({"RID" => "AB1", "RTOE" => "5"})
      Bio::NCBI::QBlast.info_block("no block here").should be_empty
    end
  end

  network_it "searches ubiquitin against swissprot (live, takes a few minutes)" do
    qblast = Bio::NCBI::QBlast.new(email: ENV["NCBI_EMAIL"]?, tool: "bio-crystal-specs")
    results = qblast.search("blastp", "swissprot",
      "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG", hitlist_size: 3)
    results.size.should eq(1)
    best = results.first.hits.first.best_hsp.not_nil!
    best.percent_identity.not_nil!.should be > 90.0
    best.query_span.to_range.should eq(0...76)
  end
end
