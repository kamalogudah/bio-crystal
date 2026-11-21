require "../../spec_helper"
require "http/server"
require "log/spec"

# Responses in spec/fixtures/eutils were recorded from NCBI (see record.sh);
# every example here replays them through ReplayTransport and runs offline.
# The live examples at the end are tagged `network`.

private def bio_ids(*files : String) : Array(String)
  files.flat_map { |file| File.read(fixture_path("eutils", file)).scan(%r{<Id>(\d+)</Id>}).map(&.[1]) }
end

describe Bio::NCBI::REST do
  describe "requests" do
    it "POSTs a form with tool and email to the utility's endpoint" do
      transport = ReplayTransport.new.reply("einfo.xml")
      replay_client(transport).einfo

      request = transport.requests.first
      request.url.should eq("#{EUTILS}einfo.fcgi")
      request.form.to_h.should eq({"tool" => "bio-crystal", "email" => "dev@example.org"})
    end

    it "sends the API key, and no email when there is none" do
      transport = ReplayTransport.new.reply("einfo.xml")
      replay_client(transport, email: nil, api_key: "k3y").einfo

      transport.requests.first.form.to_h.should eq({"tool" => "bio-crystal", "api_key" => "k3y"})
    end

    it "sends a custom tool name and base URL" do
      transport = ReplayTransport.new.reply("einfo.xml")
      Bio::NCBI::REST.new(tool: "my-pipeline", email: nil, api_key: nil, base_url: "http://mirror.test/eutils",
        transport: transport, rate_limiter: Bio::NCBI::RateLimiter.new(3.0, FakeClock.new)).einfo

      transport.requests.first.url.should eq("http://mirror.test/eutils/einfo.fcgi")
      transport.requests.first["tool"].should eq("my-pipeline")
    end

    it "adds extra parameters and rejects ones the method sets" do
      transport = ReplayTransport.new.reply("esearch_bioruby_0.xml")
      client = replay_client(transport)
      client.esearch("pubmed", "bioruby", retmax: 3, params: {"sort" => "pub_date"})
      transport.requests.first["sort"].should eq("pub_date")

      expect_raises(ArgumentError, %(Parameter "term" is set by the client)) do
        client.esearch("pubmed", "bioruby", params: {"term" => "other"})
      end
      expect_raises(ArgumentError, %(Parameter "api_key" is set by the client)) do
        client.esearch("pubmed", "bioruby", params: {"api_key" => "other"})
      end
      transport.requests.size.should eq(1)
    end

    it "validates its settings" do
      expect_raises(ArgumentError, "email must not contain whitespace") { Bio::NCBI::REST.new(email: "a b@example.org") }
      expect_raises(ArgumentError, "tool must not be empty") { Bio::NCBI::REST.new(tool: "") }
      expect_raises(ArgumentError, "api_key must not be empty") { Bio::NCBI::REST.new(api_key: "") }
      expect_raises(ArgumentError, "max_retries") { Bio::NCBI::REST.new(max_retries: -1) }
      expect_raises(ArgumentError, "retry delays") { Bio::NCBI::REST.new(retry_delay: -1.second) }
    end

    it "rejects invalid IDs and ranges before sending anything" do
      transport = ReplayTransport.new
      client = replay_client(transport)
      expect_raises(ArgumentError, %(Invalid ID "1,2")) { client.efetch("pubmed", ["1,2"]) }
      expect_raises(ArgumentError, %(Invalid ID "")) { client.efetch("pubmed", [""]) }
      expect_raises(ArgumentError, %(Invalid ID "1 2")) { client.esummary("pubmed", ["1 2"]) }
      expect_raises(ArgumentError, "retstart must not be negative") { client.esearch("pubmed", "x", retstart: -1) }
      expect_raises(ArgumentError, "batch_size must be positive") { client.efetch("pubmed", [1], batch_size: 0) }
      expect_raises(ArgumentError, "page_size must be positive") { client.esearch_ids("pubmed", "x", page_size: 0) }
      expect_raises(ArgumentError, "Expected an E-utility name") { client.request("../esearch") }
      transport.requests.should be_empty
    end

    it "sends a raw request" do
      transport = ReplayTransport.new.reply("esearch_count.xml")
      body = replay_client(transport).request("esearch", {"db" => "pubmed", "term" => "bioruby", "rettype" => "count"})
      body.should contain("<Count>8</Count>")
      transport.requests.first.form.to_h.should eq({"db" => "pubmed", "term" => "bioruby", "rettype" => "count",
                                                    "tool" => "bio-crystal", "email" => "dev@example.org"})
    end
  end

  describe "#einfo" do
    it "lists the databases" do
      dbs = replay_client(ReplayTransport.new.reply("einfo.xml")).einfo
      dbs.size.should eq(38)
      dbs.first(3).should eq(["pubmed", "protein", "nuccore"])
    end

    it "describes one database, its fields, and its links" do
      transport = ReplayTransport.new.reply("einfo_pubmed.xml")
      info = replay_client(transport).einfo("pubmed")
      transport.requests.first["db"].should eq("pubmed")

      {info.name, info.menu_name, info.count, info.last_update}.should eq({"pubmed", "PubMed", 41261713_i64, "2026/10/08 23:37"})
      info.fields.size.should eq(48)
      title = info.fields.find!(&.name.==("TITL"))
      {title.full_name, title.date?, title.hidden?, title.term_count}.should eq({"Title", false, false, nil})
      info.fields.find!(&.name.==("UID")).hidden?.should be_true
      info.links.size.should eq(47)
      pmc = info.links.find!(&.name.==("pubmed_pmc"))
      {pmc.menu, pmc.db_to}.should eq({"PMC Links", "pmc"})
    end
  end

  describe "#esearch" do
    it "returns one page with the total count" do
      transport = ReplayTransport.new.reply("esearch_bioruby_0.xml")
      result = replay_client(transport).esearch("pubmed", "bioruby", retmax: 3)

      transport.requests.first.form.to_h.should eq({"db" => "pubmed", "term" => "bioruby", "retstart" => "0", "retmax" => "3",
                                                    "tool" => "bio-crystal", "email" => "dev@example.org"})
      {result.count, result.retstart, result.retmax}.should eq({8, 0, 3})
      result.ids.should eq(["31278684", "25431153", "23749959"])
      result.query_translation.should eq(%("bioruby"[All Fields]))
      result.history.should be_nil
      result.not_found.should be_empty
    end

    it "reports terms that matched nothing" do
      result = replay_client(ReplayTransport.new.reply("esearch_not_found.xml")).esearch("pubmed", "bioruby AND zzqqxyzzy")
      {result.count, result.ids}.should eq({0, [] of String})
      result.not_found.should eq(["zzqqxyzzy"])
      result.warnings.should eq(["No items found."])
    end

    it "stores the result on the history server" do
      transport = ReplayTransport.new.reply("esearch_history.xml")
      result = replay_client(transport).esearch("pubmed", "bioruby", retmax: 0, use_history: true)

      transport.requests.first["usehistory"].should eq("y")
      result.history.should eq(Bio::NCBI::History.new("pubmed", "MCID_6ac8d62ae81c930ab30b76c6", 1, 8))
      result.ids.should be_empty
    end

    it "searches within an earlier history session" do
      transport = ReplayTransport.new.reply("esearch_history.xml")
      earlier = Bio::NCBI::History.new("pubmed", "MCID_x", 1, 8)
      replay_client(transport).esearch("pubmed", "#1 AND 2010[dp]", history: earlier)

      transport.requests.first["WebEnv"].should eq("MCID_x")
      transport.requests.first["usehistory"].should eq("y")
      expect_raises(ArgumentError, %(History is of database "pubmed", not "pmc")) do
        replay_client(transport).esearch("pmc", "#1", history: earlier)
      end
    end

    it "raises an error NCBI reports in a successful response" do
      error = expect_raises(Bio::NetworkError, "NCBI esearch reported an error") do
        replay_client(ReplayTransport.new.reply("esearch_empty_term.xml")).esearch("pubmed", "")
      end
      error.status_code.should eq(200)
      error.server_message.should eq("Empty term and query_key - nothing todo")
      error.url.should eq("#{EUTILS}esearch.fcgi?db=pubmed&term=&retstart=0&retmax=20&tool=bio-crystal&email=dev%40example.org")
    end
  end

  describe "#esearch_count" do
    it "asks for the count only" do
      transport = ReplayTransport.new.reply("esearch_count.xml")
      replay_client(transport).esearch_count("pubmed", "bioruby").should eq(8)
      transport.requests.first["rettype"].should eq("count")
    end
  end

  describe "#esearch_ids" do
    it "pages through every ID with limit nil" do
      transport = ReplayTransport.new.reply("esearch_bioruby_0.xml").reply("esearch_bioruby_3.xml").reply("esearch_bioruby_6.xml")
      ids = replay_client(transport).esearch_ids("pubmed", "bioruby", limit: nil, page_size: 3)

      ids.should eq(bio_ids("esearch_bioruby_0.xml", "esearch_bioruby_3.xml", "esearch_bioruby_6.xml"))
      ids.size.should eq(8)
      transport.requests.map { |request| {request["retstart"], request["retmax"]} }
        .should eq([{"0", "3"}, {"3", "3"}, {"6", "3"}])
    end

    it "stops at the limit" do
      transport = ReplayTransport.new.reply("esearch_bioruby_0.xml").reply("esearch_bioruby_3.xml")
      replay_client(transport).esearch_ids("pubmed", "bioruby", limit: 6, page_size: 3).size.should eq(6)
      transport.requests.size.should eq(2)
      transport.done?.should be_true
    end

    it "asks only for what is left of the limit" do
      transport = ReplayTransport.new.reply("esearch_bioruby_0.xml")
      replay_client(transport).esearch_ids("pubmed", "bioruby", limit: 2, page_size: 3)
      transport.requests.first["retmax"].should eq("2")
    end

    it "sends nothing for limit 0" do
      transport = ReplayTransport.new
      replay_client(transport).esearch_ids("pubmed", "bioruby", limit: 0).should be_empty
      transport.requests.should be_empty
    end
  end

  describe "#efetch" do
    it "fetches IDs of any kind in batches and concatenates the responses" do
      transport = ReplayTransport.new.reply("efetch_medline.txt").reply("efetch_medline.txt")
      text = replay_client(transport).efetch("pubmed", [20739307, 16734914, "16734914"], rettype: "medline",
        retmode: "text", batch_size: 2)

      transport.requests.map(&.["id"]).should eq(["20739307,16734914", "16734914"])
      transport.requests.first.form.to_h.should eq({"db" => "pubmed", "id" => "20739307,16734914", "rettype" => "medline",
                                                    "retmode" => "text", "tool" => "bio-crystal", "email" => "dev@example.org"})
      text.should eq(File.read(fixture_path("eutils", "efetch_medline.txt")) * 2)
    end

    it "yields each batch's response" do
      transport = ReplayTransport.new.reply("efetch_medline.txt").reply_body("<second/>")
      bodies = [] of String
      replay_client(transport).efetch("pubmed", %w[1 2 3], batch_size: 2) { |body| bodies << body }
      bodies.size.should eq(2)
      bodies.last.should eq("<second/>")
    end

    it "sends nothing for no IDs" do
      transport = ReplayTransport.new
      replay_client(transport).efetch("pubmed", [] of String).should eq("")
      transport.requests.should be_empty
    end

    it "pages through a stored result set" do
      transport = ReplayTransport.new.reply("efetch_history_0.txt").reply("efetch_history_5.txt")
      history = Bio::NCBI::History.new("pubmed", "MCID_6ac8d62ae81c930ab30b76c6", 1, 8)
      text = replay_client(transport).efetch("pubmed", history, rettype: "medline", retmode: "text", batch_size: 5)

      transport.requests.map { |request| {request["WebEnv"], request["query_key"], request["retstart"], request["retmax"]} }
        .should eq([{history.web_env, "1", "0", "5"}, {history.web_env, "1", "5", "3"}])
      text.scan(/^PMID- /m).size.should eq(8)
    end

    it "fetches a slice of a stored result set" do
      transport = ReplayTransport.new.reply("efetch_history_5.txt")
      history = Bio::NCBI::History.new("pubmed", "MCID_x", 1, 8)
      replay_client(transport).efetch("pubmed", history, retstart: 5, retmax: 3)
      {transport.requests.first["retstart"], transport.requests.first["retmax"]}.should eq({"5", "3"})
    end

    it "needs retmax for a set of unknown size" do
      history = Bio::NCBI::History.new("pmc", "MCID_x", 1)
      expect_raises(ArgumentError, "pass retmax") { replay_client(ReplayTransport.new).efetch("pmc", history) }
    end

    it "raises Bio::NetworkError for an HTTP error, with NCBI's message, without retrying" do
      transport = ReplayTransport.new.reply("efetch_bad_db.xml", status: 400)
      error = expect_raises(Bio::NetworkError, "NCBI efetch request failed") do
        replay_client(transport).efetch("nosuchdb", [1])
      end
      error.status_code.should eq(400)
      error.server_message.should eq("Database: nosuchdb - is not supported")
      error.attempts.should eq(1)
      error.url.should eq("#{EUTILS}efetch.fcgi?db=nosuchdb&id=1&tool=bio-crystal&email=dev%40example.org")
      error.message.should eq("NCBI efetch request failed (URL #{error.url}, HTTP 400, server: Database: nosuchdb - is not supported)")
      transport.requests.size.should eq(1)
    end

    it "redacts the API key and shortens long ID lists in errors" do
      transport = ReplayTransport.new.reply("efetch_bad_db.xml", status: 400)
      error = expect_raises(Bio::NetworkError) do
        replay_client(transport, api_key: "s3cret").efetch("nosuchdb", (1..100).to_a)
      end
      url = error.url.should_not be_nil
      url.should_not contain("s3cret")
      url.should contain("api_key=REDACTED")
      url.should contain(URI.encode_www_form("#{(1..100).join(',')[0, 100]}...(291 characters)"))
      transport.requests.first["api_key"].should eq("s3cret")
    end
  end

  describe "#esummary" do
    it "parses version 1.0 document summaries" do
      transport = ReplayTransport.new.reply("esummary.xml")
      summaries = replay_client(transport).esummary("pubmed", [20739307, 16734914])

      transport.requests.first["id"].should eq("20739307,16734914")
      summaries.map(&.id).should eq(["20739307", "16734914"])
      bioruby = summaries.first
      bioruby["Title"].value.should eq("BioRuby: bioinformatics software for the Ruby programming language.")
      bioruby["PubDate"].type.should eq("Date")
      authors = bioruby["AuthorList"]
      {authors.type, authors.value}.should eq({"List", nil})
      authors.items.map(&.value).should eq(["Goto N", "Prins P", "Nakao M", "Bonnal R", "Aerts J", "Katayama T"])
      bioruby["ArticleIds"]["doi"].value.should eq("10.1093/bioinformatics/btq475")
      bioruby["Missing"]?.should be_nil
      expect_raises(KeyError, %(No item "Missing")) { bioruby["Missing"] }
    end

    it "logs the IDs NCBI has no summary for and keeps the rest" do
      Log.capture("bio.ncbi") do |logs|
        summaries = replay_client(ReplayTransport.new.reply("esummary_partial.xml")).esummary("pubmed", [20739307, 999999999])
        summaries.map(&.id).should eq(["20739307"])
        logs.check(:warn, "NCBI esummary: UID=999999999: cannot get document summary")
      end
    end

    it "raises when there is no summary at all" do
      body = File.read(fixture_path("eutils", "esummary_partial.xml")).gsub(%r{<DocSum>.*</DocSum>}m, "")
      error = expect_raises(Bio::NetworkError, "NCBI esummary reported an error") do
        replay_client(ReplayTransport.new.reply_body(body)).esummary("pubmed", [999999999])
      end
      error.server_message.should eq("UID=999999999: cannot get document summary")
    end

    it "summarizes a stored result set" do
      transport = ReplayTransport.new.reply("esummary.xml")
      history = Bio::NCBI::History.new("pubmed", "MCID_x", 1, 2)
      replay_client(transport).esummary("pubmed", history).size.should eq(2)
      {transport.requests.first["query_key"], transport.requests.first["retmax"]}.should eq({"1", "2"})
    end
  end

  describe "#elink" do
    it "parses the linked IDs" do
      transport = ReplayTransport.new.reply("elink.xml")
      sets = replay_client(transport).elink("pubmed", [20739307, 16734914], db: "pmc", linkname: "pubmed_pmc")

      transport.requests.first.form.to_h.should eq({"dbfrom" => "pubmed", "cmd" => "neighbor", "db" => "pmc", "linkname" => "pubmed_pmc",
                                                    "id" => "20739307,16734914", "tool" => "bio-crystal", "email" => "dev@example.org"})
      sets.size.should eq(1)
      set = sets.first
      {set.db_from, set.ids}.should eq({"pubmed", ["20739307", "16734914"]})
      {set.links.first.db_to, set.links.first.link_name}.should eq({"pmc", "pubmed_pmc"})
      set.ids_for("pubmed_pmc").should eq(["2951089", "1539031"])
      set.ids_for("pubmed_pmc_refs").should be_empty
    end

    it "sends one id parameter per ID with per_id" do
      transport = ReplayTransport.new.reply("elink.xml")
      replay_client(transport).elink("pubmed", [1, 2], per_id: true)
      transport.requests.first.form.fetch_all("id").should eq(["1", "2"])
      transport.requests.first["db"]?.should be_nil
    end

    it "stores links on the history server" do
      transport = ReplayTransport.new.reply("elink_history.xml")
      histories = replay_client(transport).elink_history("pubmed", [20739307, 16734914], db: "pmc", linkname: "pubmed_pmc")

      transport.requests.first["cmd"].should eq("neighbor_history")
      histories.size.should eq(1)
      {histories.first.db_to, histories.first.link_name}.should eq({"pmc", "pubmed_pmc"})
      histories.first.history.should eq(Bio::NCBI::History.new("pmc", "MCID_6ac8d67292ce56386b06473c", 1))
    end
  end

  describe "#epost" do
    it "stores IDs and returns the set" do
      transport = ReplayTransport.new.reply("epost.xml")
      history = replay_client(transport).epost("pubmed", [20739307, "16734914", 20739307])

      transport.requests.first["id"].should eq("20739307,16734914,20739307")
      web_env = File.read(fixture_path("eutils", "epost.xml"))[%r{<WebEnv>(.*)</WebEnv>}, 1]
      history.should eq(Bio::NCBI::History.new("pubmed", web_env, 1, 2))
    end

    it "adds to an existing session" do
      transport = ReplayTransport.new.reply("epost.xml")
      replay_client(transport).epost("pubmed", [1], history: Bio::NCBI::History.new("pubmed", "MCID_x", 1))
      transport.requests.first["WebEnv"].should eq("MCID_x")
    end

    it "raises with every error NCBI lists" do
      error = expect_raises(Bio::NetworkError) do
        replay_client(ReplayTransport.new.reply("epost_invalid.xml")).epost("pubmed", ["abc"])
      end
      error.server_message.should eq("Empty ID list; Nothing to store; " \
                                     "IDs contain invalid characters which was treated as delimiters.; " \
                                     "Some IDs have invalid value and were omitted. Maximum ID value 18446744073709551615")
      expect_raises(ArgumentError, "at least one ID") { replay_client(ReplayTransport.new).epost("pubmed", [] of Int32) }
    end
  end

  describe "malformed responses" do
    it "raises Bio::ParseError for a response that is not XML" do
      expect_raises(Bio::ParseError, "Malformed esearch response") do
        replay_client(ReplayTransport.new.reply_body("<eSearchResult><Count>8")).esearch("pubmed", "x")
      end
    end

    it "raises Bio::ParseError for missing or non-numeric elements" do
      expect_raises(Bio::ParseError, "Missing <Count>") do
        replay_client(ReplayTransport.new.reply_body("<eSearchResult/>")).esearch("pubmed", "x")
      end
      expect_raises(Bio::ParseError, %(Expected an integer in <Count>, found "many")) do
        replay_client(ReplayTransport.new.reply_body("<eSearchResult><Count>many</Count></eSearchResult>")).esearch_count("pubmed", "x")
      end
    end
  end

  describe "retries" do
    it "retries a server error after retry_delay" do
      clock = FakeClock.new
      transport = ReplayTransport.new.reply("http502.html", status: 502).reply("einfo.xml")
      replay_client(transport, clock: clock).einfo.size.should eq(38)
      transport.requests.size.should eq(2)
      clock.sleeps.should eq([1.second])
    end

    it "waits as long as Retry-After asks after HTTP 429" do
      clock = FakeClock.new
      transport = ReplayTransport.new.reply("http429.json", status: 429, headers: HTTP::Headers{"Retry-After" => "2"}).reply("einfo.xml")
      replay_client(transport, clock: clock).einfo
      clock.sleeps.should eq([2.seconds])
    end

    it "doubles the delay after each attempt, up to max_retry_delay" do
      clock = FakeClock.new
      transport = ReplayTransport.new
      4.times { transport.reply_body("", status: 503) }
      transport.reply("einfo.xml")
      replay_client(transport, clock: clock, max_retries: 4, retry_delay: 1.second, max_retry_delay: 5.seconds).einfo
      clock.sleeps.should eq([1.second, 2.seconds, 4.seconds, 5.seconds])

      clock = FakeClock.new
      transport = ReplayTransport.new.reply("http429.json", status: 429, headers: HTTP::Headers{"Retry-After" => "120"}).reply("einfo.xml")
      replay_client(transport, clock: clock).einfo
      clock.sleeps.should eq([1.minute])
    end

    it "raises with the last status and attempt count when retries run out" do
      transport = ReplayTransport.new
      3.times { transport.reply("http429.json", status: 429) }
      error = expect_raises(Bio::NetworkError) { replay_client(transport, max_retries: 2).einfo }
      {error.status_code, error.attempts, error.server_message}.should eq({429, 3, "API rate limit exceeded"})
      error.message.should eq("NCBI einfo request failed (URL #{EUTILS}einfo.fcgi?tool=bio-crystal&email=dev%40example.org, " \
                              "HTTP 429, 3 attempts, server: API rate limit exceeded)")
    end

    it "summarizes an HTML error page" do
      transport = ReplayTransport.new.reply("http502.html", status: 502)
      error = expect_raises(Bio::NetworkError) { replay_client(transport, max_retries: 0).einfo }
      (error.server_message.should_not be_nil).should start_with("502 Server Error Error: Server Error The server encountered a temporary error")
      transport.requests.size.should eq(1)
    end

    it "retries a request that got no response, then reports the cause" do
      clock = FakeClock.new
      transport = ReplayTransport.new.fail.fail("Connection reset").reply("einfo.xml")
      replay_client(transport, clock: clock).einfo
      clock.sleeps.should eq([1.second, 2.seconds])

      transport = ReplayTransport.new.fail.fail("Timed out")
      error = expect_raises(Bio::NetworkError, "NCBI einfo request failed") { replay_client(transport, max_retries: 1).einfo }
      {error.status_code, error.attempts}.should eq({nil, 2})
      error.cause.should be_a(Bio::NCBI::Transport::Error)
      (error.cause.should_not be_nil).message.should eq("Timed out")
    end

    it "does not retry other client errors" do
      transport = ReplayTransport.new.reply_body("Not found", status: 404)
      error = expect_raises(Bio::NetworkError) { replay_client(transport).einfo }
      {error.status_code, error.server_message, error.attempts}.should eq({404, "Not found", 1})
    end
  end

  describe "rate limit" do
    it "spaces requests 1/3 s apart without an API key" do
      clock = FakeClock.new
      transport = ReplayTransport.new(clock)
      4.times { transport.reply("einfo.xml") }
      client = replay_client(transport, rate_clock: clock)
      4.times { client.einfo }
      transport.requests.map(&.time.total_milliseconds.round).should eq([0, 333, 667, 1000])
    end

    it "does not wait after an idle period" do
      clock = FakeClock.new
      limiter = Bio::NCBI::RateLimiter.new(3.0, clock)
      limiter.wait
      clock.advance(5.seconds)
      limiter.wait
      clock.sleeps.should be_empty
    end

    it "spaces retries too" do
      clock = FakeClock.new
      transport = ReplayTransport.new(clock).reply_body("", status: 503).reply("einfo.xml")
      replay_client(transport, clock: clock, rate_clock: clock, retry_delay: Time::Span.zero).einfo
      (transport.requests[1].time - transport.requests[0].time).should eq((1.0 / 3).seconds)
    end

    it "defaults to 3 requests per second, 10 with an API key, and shares a limiter per key" do
      Bio::NCBI::REST.new(api_key: nil).rate_limiter.interval.should eq((1.0 / 3).seconds)
      keyed = Bio::NCBI::REST.new(api_key: "spec-key")
      keyed.rate_limiter.interval.should eq(0.1.seconds)
      Bio::NCBI::REST.new(api_key: "spec-key").rate_limiter.should be(keyed.rate_limiter)
      Bio::NCBI::REST.new(api_key: "other-key").rate_limiter.should_not be(keyed.rate_limiter)
      Bio::NCBI::REST.new(api_key: nil, requests_per_second: 1.0).rate_limiter.interval.should eq(1.second)
    end

    it "spaces concurrent fibers on the system clock" do
      limiter = Bio::NCBI::RateLimiter.new(50.0)
      done = Channel(Time::Instant).new
      start = Time.instant
      4.times { spawn { limiter.wait; done.send(Time.instant) } }
      times = Array.new(4) { done.receive - start }.sort!
      times.last.should be >= 59.milliseconds
    end

    it "rejects a rate that is not positive" do
      expect_raises(ArgumentError, "requests_per_second must be a positive number") { Bio::NCBI::RateLimiter.new(0.0) }
      expect_raises(ArgumentError, "requests_per_second must be a positive number") { Bio::NCBI::RateLimiter.new(Float64::NAN) }
    end
  end
end

describe Bio::NCBI::HTTPTransport do
  it "POSTs the form and returns the response whatever its status" do
    server = HTTP::Server.new do |context|
      request = context.request
      context.response.status_code = 503
      context.response.headers["Retry-After"] = "7"
      context.response.print("#{request.method} #{request.path} #{request.headers["Content-Type"]} #{request.body.try(&.gets_to_end)}")
    end
    address = server.bind_tcp("127.0.0.1", 0)
    spawn { server.listen }
    begin
      response = Bio::NCBI::HTTPTransport.new.post("http://127.0.0.1:#{address.port}/eutils/esearch.fcgi", "db=pubmed&term=a+b")
      response.status_code.should eq(503)
      response.headers["Retry-After"].should eq("7")
      response.body.should eq("POST /eutils/esearch.fcgi application/x-www-form-urlencoded db=pubmed&term=a+b")
    ensure
      server.close
    end
  end

  it "raises Transport::Error when no response arrives" do
    server = TCPServer.new("127.0.0.1", 0)
    port = server.local_address.port
    server.close
    error = expect_raises(Bio::NCBI::Transport::Error) do
      Bio::NCBI::HTTPTransport.new(connect_timeout: 2.seconds).post("http://127.0.0.1:#{port}/einfo.fcgi", "")
    end
    error.cause.should be_a(Socket::Error)
  end

  it "rejects URLs that are not http or https" do
    expect_raises(ArgumentError, "Expected an http or https URL") { Bio::NCBI::HTTPTransport.new.post("file:///etc/passwd", "") }
  end
end

describe "Bio::NCBI::REST against NCBI" do
  network_it "lists databases and describes PubMed" do
    client = live_client
    client.einfo.should contain("pubmed")
    client.einfo("pubmed").fields.map(&.name).should contain("TITL")
  end

  network_it "searches, stores, fetches, and summarizes through the history server" do
    client = live_client
    result = client.esearch("pubmed", "bioruby", retmax: 0, use_history: true)
    history = result.history.should_not be_nil
    result.count.should be >= 8
    client.efetch("pubmed", history, rettype: "uilist", retmode: "text", retmax: 3).split.size.should eq(3)
    client.esummary("pubmed", client.epost("pubmed", [20739307]))
      .first["Title"].value.should eq("BioRuby: bioinformatics software for the Ruby programming language.")
    client.elink("pubmed", [20739307], db: "pmc", linkname: "pubmed_pmc").first.ids_for("pubmed_pmc").should eq(["2951089"])
  end

  network_it "raises Bio::NetworkError for an HTTP error" do
    error = expect_raises(Bio::NetworkError) { live_client.efetch("nosuchdb", [1]) }
    error.status_code.should eq(400)
  end
end
