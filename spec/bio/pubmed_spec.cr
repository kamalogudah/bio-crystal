require "../spec_helper"

# BioRuby's network test test_pubmed.rb, restated on recorded responses
# (spec/fixtures/eutils; see record.sh). The live examples at the end are
# tagged `network`.

private def pubmed(transport : ReplayTransport) : Bio::PubMed
  Bio::PubMed.new(replay_client(transport))
end

describe Bio::PubMed do
  describe "#esearch" do
    it "returns PMIDs as strings, stopping at a short page" do
      transport = ReplayTransport.new.reply("esearch_bioruby_0.xml")
      pmids = pubmed(transport).esearch("bioruby", limit: nil)
      pmids.size.should eq(3)
      transport.done?.should be_true
      transport.requests.first.form.to_h.should eq({"db" => "pubmed", "term" => "bioruby", "retstart" => "0", "retmax" => "10000",
                                                    "tool" => "bio-crystal", "email" => "dev@example.org"})
      pmids.each { |pmid| pmid.to_i.to_s.should eq(pmid) }
    end

    it "asks for 100 PMIDs by default and passes extra parameters" do
      transport = ReplayTransport.new.reply("esearch_bioruby_0.xml")
      pubmed(transport).esearch("bioruby", params: {"sort" => "pub_date"})
      {transport.requests.first["retmax"], transport.requests.first["sort"]}.should eq({"100", "pub_date"})
    end
  end

  it "#count counts the matches" do
    transport = ReplayTransport.new.reply("esearch_count.xml")
    pubmed(transport).count("bioruby").should eq(8)
    {transport.requests.first["db"], transport.requests.first["rettype"]}.should eq({"pubmed", "count"})
  end

  it "#search returns one page with a stored result set" do
    transport = ReplayTransport.new.reply("esearch_history.xml")
    result = pubmed(transport).search("bioruby", retmax: 0, use_history: true)
    (result.history.should_not be_nil).count.should eq(8)
  end

  describe "#efetch" do
    it "parses one MEDLINE record per PMID, given as strings or integers" do
      transport = ReplayTransport.new.reply("efetch_medline.txt")
      records = pubmed(transport).efetch([20739307, "16734914"])

      transport.requests.first.form.to_h.should eq({"db" => "pubmed", "id" => "20739307,16734914", "rettype" => "medline",
                                                    "retmode" => "text", "tool" => "bio-crystal", "email" => "dev@example.org"})
      records.map(&.pmid).should eq(["20739307", "16734914"])
      records.first.should be_a(Bio::MEDLINE)
    end

    it "yields records as each batch arrives" do
      transport = ReplayTransport.new.reply("efetch_medline.txt")
      pmids = [] of String?
      pubmed(transport).efetch([20739307, 16734914]) { |record| pmids << record.pmid }
      pmids.should eq(["20739307", "16734914"])
    end

    it "fetches a whole stored result set in batches" do
      transport = ReplayTransport.new.reply("efetch_history_0.txt").reply("efetch_history_5.txt")
      history = Bio::NCBI::History.new("pubmed", "MCID_x", 1, 8)
      records = pubmed(transport).efetch(history, batch_size: 5)

      records.size.should eq(8)
      records.compact_map(&.pmid).uniq!.size.should eq(8)
      transport.requests.map(&.["retstart"]).should eq(["0", "5"])
      transport.requests.map(&.["rettype"]).uniq!.should eq(["medline"])
    end

    it "returns nothing for a PMID PubMed does not have" do
      pubmed(ReplayTransport.new.reply_body("\n")).efetch([999999999]).should be_empty
    end

    it "raises Bio::ParseError for a response that is not MEDLINE" do
      expect_raises(Bio::ParseError, "Expected a field") do
        pubmed(ReplayTransport.new.reply_body("<html>busy</html>")).efetch([1])
      end
    end
  end

  it "#efetch_text returns the text of each record" do
    texts = pubmed(ReplayTransport.new.reply("efetch_medline.txt")).efetch_text([20739307, 16734914])
    texts.size.should eq(2)
    texts.each(&.should(match(/\APMID- \d+\n.*\n\z/m)))
    Bio::MEDLINE.new(texts.last).pmid.should eq("16734914")
  end

  it "#efetch_xml asks for PubMed XML, one document per batch" do
    transport = ReplayTransport.new.reply_body("<PubmedArticleSet/>").reply_body("<PubmedArticleSet/>")
    documents = pubmed(transport).efetch_xml([1, 2, 3], batch_size: 2)
    documents.should eq(["<PubmedArticleSet/>", "<PubmedArticleSet/>"])
    transport.requests.first["retmode"].should eq("xml")
    transport.requests.first["rettype"]?.should be_nil
  end

  it "#references converts each record" do
    references = pubmed(ReplayTransport.new.reply("efetch_medline.txt")).references(["20739307", "16734914"])
    references.map(&.doi).should eq(["10.1093/bioinformatics/btq475", "10.1186/1471-2105-7-273"])
    references.first.pages.should eq("2617-2619")
  end
end

describe "Bio::PubMed against NCBI" do
  network_it "searches, counts, and pages" do
    pubmed = Bio::PubMed.new(live_client)
    pmids = pubmed.esearch("agile bioinformatics")
    pmids.size.should be >= 3
    pmids.each { |pmid| pmid.to_i.to_s.should eq(pmid) }
    pubmed.count("agile bioinformatics").should be >= 3

    page = pubmed.search("p53", retstart: 20, retmax: 10).ids
    page.size.should eq(10)
    (page + pubmed.search("p53", retstart: 35, retmax: 15).ids + pubmed.search("p53", retmax: 10).ids).uniq.size.should eq(35)
  end

  network_it "fetches MEDLINE records, text, and XML" do
    pubmed = Bio::PubMed.new(live_client)
    pmids = [12_368_254, 18_689_808, 19_304_878]
    pubmed.efetch(pmids).map(&.pmid).should eq(pmids.map(&.to_s))
    pubmed.efetch_text(["16734914"]).size.should eq(1)
    pubmed.efetch_xml(["16734914", 16_381_885]).first.should contain("<PubmedArticleSet>")
    pubmed.references([20739307]).first.title.should eq("BioRuby: bioinformatics software for the Ruby programming language.")
  end
end
