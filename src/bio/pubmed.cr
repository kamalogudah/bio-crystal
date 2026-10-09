require "./ncbi"
require "./db/medline"

module Bio
  # PubMed through the NCBI E-utilities: searches give PMIDs, and fetches
  # give `Bio::MEDLINE` records or `Bio::Reference`s.
  #
  # ```
  # pubmed = Bio::PubMed.new(Bio::NCBI::REST.new(email: "me@example.org"))
  # pmids = pubmed.esearch("bioruby", limit: 20) # => ["31278684", ...]
  # pubmed.count("bioruby")                      # => 8
  # pubmed.efetch(pmids).each { |record| puts record.title }
  # pubmed.references(["20739307"]).first.doi # => "10.1093/bioinformatics/btq475"
  #
  # # Every match, however many, through the history server:
  # result = pubmed.search("crispr AND 2024[dp]", retmax: 0, use_history: true)
  # pubmed.efetch(result.history.not_nil!) { |record| index(record) }
  # ```
  #
  # Requests, rate limits, retries, and errors are those of the
  # `Bio::NCBI::REST` client given (by default one with `Bio::NCBI`'s
  # defaults). A PMID that does not exist is left out of the results rather
  # than raising.
  #
  # ## Differences from BioRuby
  #
  # `esearch` takes `limit:` (default 100) and keyword options instead of a
  # hash; `count` is BioRuby's `esearch(term, {"rettype" => "count"})`.
  # `efetch` parses the MEDLINE records instead of returning their text;
  # `efetch_text` returns the text of each, and `efetch_xml` PubMed XML
  # (BioRuby's `"retmode" => "xml"`). The deprecated `search`, `query`, and
  # `pmfetch` are not provided; `search` here returns a
  # `Bio::NCBI::SearchResult` page.
  class PubMed
    DB = "pubmed"

    getter rest : NCBI::REST

    def initialize(@rest : NCBI::REST = NCBI::REST.new)
    end

    # The first *limit* PMIDs that match *term* (all with `limit: nil`), in
    # PubMed's order (by relevance unless *params* has `sort`).
    def esearch(term : String, *, limit : Int? = 100, params : NCBI::REST::Params = NCBI::REST::Params.new) : Array(String)
      @rest.esearch_ids(DB, term, limit: limit, params: params)
    end

    # The number of PubMed records that match *term*.
    def count(term : String, *, params : NCBI::REST::Params = NCBI::REST::Params.new) : Int64
      @rest.esearch_count(DB, term, params: params)
    end

    # One page of a search, with the total count and, with *use_history*,
    # the stored result set. See `Bio::NCBI::REST#esearch`.
    def search(term : String, *, retstart : Int = 0, retmax : Int = 20, use_history : Bool = false,
               params : NCBI::REST::Params = NCBI::REST::Params.new) : NCBI::SearchResult
      @rest.esearch(DB, term, retstart: retstart, retmax: retmax, use_history: use_history, params: params)
    end

    # The records of *pmids*.
    def efetch(pmids : Enumerable) : Array(MEDLINE)
      records = [] of MEDLINE
      efetch(pmids) { |record| records << record }
      records
    end

    # Yields the record of each of *pmids* as its batch arrives.
    def efetch(pmids : Enumerable, & : MEDLINE ->) : Nil
      @rest.efetch(DB, pmids, rettype: "medline", retmode: "text") do |body|
        MEDLINE::Reader.new(body).each { |record| yield record }
      end
    end

    # The records of a stored result set, from the zero-based *retstart*:
    # *retmax* of them, or all to its end.
    def efetch(history : NCBI::History, *, retstart : Int = 0, retmax : Int? = nil, batch_size : Int = 500) : Array(MEDLINE)
      records = [] of MEDLINE
      efetch(history, retstart: retstart, retmax: retmax, batch_size: batch_size) { |record| records << record }
      records
    end

    # Yields each record of a stored result set as its batch arrives.
    def efetch(history : NCBI::History, *, retstart : Int = 0, retmax : Int? = nil, batch_size : Int = 500,
               & : MEDLINE ->) : Nil
      @rest.efetch(DB, history, rettype: "medline", retmode: "text", retstart: retstart, retmax: retmax,
        batch_size: batch_size) do |body|
        MEDLINE::Reader.new(body).each { |record| yield record }
      end
    end

    # The MEDLINE text of each of *pmids*, one string per record.
    def efetch_text(pmids : Enumerable) : Array(String)
      records = [] of String
      @rest.efetch(DB, pmids, rettype: "medline", retmode: "text") do |body|
        body.split(/(?:\r?\n){2,}/).each { |text| records << "#{text.strip}\n" unless text.blank? }
      end
      records
    end

    # PubMed XML (`PubmedArticleSet`) for *pmids*, one document per batch of
    # *batch_size*.
    def efetch_xml(pmids : Enumerable, *, batch_size : Int = 200) : Array(String)
      documents = [] of String
      @rest.efetch(DB, pmids, retmode: "xml", batch_size: batch_size) { |body| documents << body }
      documents
    end

    # The citations of *pmids*.
    def references(pmids : Enumerable) : Array(Reference)
      efetch(pmids).map(&.reference)
    end
  end
end
