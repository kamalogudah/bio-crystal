require "../../spec_helper"
require "../../../src/bio-crystal/bio/motif/jaspar_rest"

private class FakeFetcher < Bio::Motif::JasparREST::Fetcher
  getter urls = [] of String

  def initialize(@responses : Hash(String, String))
  end

  def get(url : String) : String
    @urls << url
    @responses[url]? || raise Bio::NetworkError.new("not found", url: url, status_code: 404)
  end
end

private BASE = "https://jaspar.test/api/v1"

private def rest_fixture(name : String) : String
  File.read(fixture_path("motif", "jaspar_rest", name))
end

describe Bio::Motif::JasparREST do
  it "fetches a matrix as a PFM" do
    fetcher = FakeFetcher.new({"#{BASE}/matrix/DEMO0001.1/?format=json" => rest_fixture("matrix.json")})
    pfm = Bio::Motif::JasparREST.new(fetcher, BASE).matrix("DEMO0001.1")
    pfm.id.should eq("DEMO0001.1")
    pfm.name.should eq("Demo")
    pfm.counts.should eq([[7.0, 1.0, 1.0, 1.0], [0.0, 10.0, 0.0, 0.0], [0.0, 0.0, 9.0, 1.0], [5.0, 0.0, 0.0, 5.0]])
    pfm.attributes["collection"].should eq(["CORE"])
    pfm.attributes["species"].should eq(["Homo sapiens"])
    pfm.attributes["class"].should eq(["Demo class"])
    pfm.attributes["uniprot_ids"].should eq(["P00000"])
    fetcher.urls.should eq(["#{BASE}/matrix/DEMO0001.1/?format=json"])
  end

  it "makes no request for an id that is not a matrix id" do
    fetcher = FakeFetcher.new({} of String => String)
    client = Bio::Motif::JasparREST.new(fetcher, BASE)
    ["../x", "MA0004.1/../../x", "", "ma0004.1", "MA0004.1?x=1", "MA4.1"].each do |bad|
      expect_raises(ArgumentError, /matrix ID/) { client.matrix(bad) }
    end
    fetcher.urls.should be_empty
  end

  it "reports HTTP errors with the URL and status" do
    client = Bio::Motif::JasparREST.new(FakeFetcher.new({} of String => String), BASE)
    error = expect_raises(Bio::NetworkError) { client.matrix("MA0004.1") }
    error.status_code.should eq(404)
    error.url.should eq("#{BASE}/matrix/MA0004.1/?format=json")
  end

  it "searches, following next links and stopping at the limit" do
    first = "#{BASE}/matrix/?search=demo&page_size=100&format=json"
    second = "https://jaspar.test/api/v1/matrix/?search=demo&page=2&format=json"
    fetcher = FakeFetcher.new({first => rest_fixture("search_1.json"), second => rest_fixture("search_2.json")})
    client = Bio::Motif::JasparREST.new(fetcher, BASE)
    results = client.search(name: "demo")
    results.map(&.matrix_id).should eq(["DEMO0001.1", "DEMO0002.1", "DEMO0003.2"])
    results.map(&.collection).should eq(["CORE", "CORE", "CNE"])
    results.map(&.version).should eq(["1", "1", "2"])
    results.first.base_id.should eq("DEMO0001")
    fetcher.urls.should eq([first, second])

    limited = FakeFetcher.new({first.sub("page_size=100", "page_size=1") => rest_fixture("search_1.json")})
    Bio::Motif::JasparREST.new(limited, BASE).search(name: "demo", limit: 1).map(&.matrix_id).should eq(["DEMO0001.1"])
    limited.urls.size.should eq(1)
  end

  it "encodes search terms" do
    fetcher = FakeFetcher.new({} of String => String)
    client = Bio::Motif::JasparREST.new(fetcher, BASE)
    expect_raises(Bio::NetworkError) { client.search(name: "a b&c", collection: "CORE", tax_group: "vertebrates", limit: 5) }
    fetcher.urls.should eq(["#{BASE}/matrix/?search=a+b%26c&collection=CORE&tax_group=vertebrates&page_size=5&format=json"])
    expect_raises(ArgumentError, /limit/) { client.search(limit: 0) }
  end

  describe ".parse_matrix" do
    it "reads rows in any letter order and fractional values" do
      pfm = Bio::Motif::JasparREST.parse_matrix(%({"matrix_id":"X1","pfm":{"T":[0,1.5],"G":[0,0],"C":[0,0],"A":[2,0]}}))
      pfm.counts.should eq([[2.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.5]])
      pfm.name.should eq("X1")
    end

    it "rejects what is not a matrix" do
      bad = ->(json : String, pattern : Regex) { expect_raises(Bio::ParseError, pattern) { Bio::Motif::JasparREST.parse_matrix(json) } }
      bad.call("not json", /Malformed JSON/)
      bad.call(%({"matrix_id":"X1"}), /no pfm/)
      bad.call(%({"pfm":{}}), /no rows/)
      bad.call(%({"pfm":{"A":"x"}}), /not a list/)
      bad.call(%({"pfm":{"A":["x"]}}), /non-number/)
      bad.call(%({"pfm":{"AA":[1]}}), /Invalid letter/)
      bad.call(%({"pfm":{"A":[1,2],"C":[1],"G":[1],"T":[1]}}), /different lengths/)
      bad.call(%({"pfm":{"A":[-1],"C":[1],"G":[1],"T":[1]}}), /not negative/)
    end
  end

  it "rejects search responses without results or matrix ids" do
    url = "#{BASE}/matrix/?page_size=100&format=json"
    expect_raises(Bio::ParseError, /no results/) { Bio::Motif::JasparREST.new(FakeFetcher.new({url => "{}"}), BASE).search }
    expect_raises(Bio::ParseError, /matrix_id/) { Bio::Motif::JasparREST.new(FakeFetcher.new({url => %({"results":[{}]})}), BASE).search }
  end

  it "refuses non-HTTP URLs in the default fetcher" do
    expect_raises(ArgumentError, /http or https/) { Bio::Motif::JasparREST::HTTPFetcher.new.get("file:///etc/passwd") }
  end

  network_it "fetches MA0004.1 from the live JASPAR API" do
    pfm = Bio::Motif::JasparREST.new.matrix("MA0004.1")
    pfm.id.should eq("MA0004.1")
    pfm.width.should eq(6)
    pfm.nucleotide?.should be_true
  end
end
