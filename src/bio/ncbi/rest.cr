require "json"
require "log"
require "uri"
require "../errors"
require "./rate_limiter"
require "./results"
require "./transport"

module Bio::NCBI
  # :nodoc:
  Log = ::Log.for("bio.ncbi")

  # The `email` sent with every request unless a client sets its own:
  # `NCBI_EMAIL` from the environment at startup, or `nil`. NCBI asks for an
  # address where it can reach the developer before blocking a misbehaving
  # tool.
  class_property default_email : String? = ENV["NCBI_EMAIL"]?.presence

  # The `tool` name sent with every request unless a client sets its own.
  class_property default_tool : String = "bio-crystal"

  # The API key sent with every request unless a client sets its own:
  # `NCBI_API_KEY` from the environment at startup, or `nil`. A key raises
  # the default rate limit from 3 to 10 requests per second.
  class_property default_api_key : String? = ENV["NCBI_API_KEY"]?.presence

  # A client for the NCBI Entrez Programming Utilities (E-utilities):
  # EInfo, ESearch, EFetch, ESummary, ELink, EPost, ECitMatch, EGQuery, and ESpell.
  #
  # Note: NCBI's retired UniGene database (discontinued in 2019) is explicitly
  # unsupported and skipped; requesting `db: "unigene"` raises `ArgumentError`.
  #
  # ```
  # ncbi = Bio::NCBI::REST.new(email: "me@example.org")
  # ncbi.esearch_count("pubmed", "bioruby")                         # => 8
  # ids = ncbi.esearch_ids("pubmed", "bioruby", limit: 5)           # => ["31278684", ...]
  # ncbi.efetch("pubmed", ids, rettype: "medline", retmode: "text") # => "PMID- 31278684\n..."
  #
  # # Large result sets go through the history server instead of ID lists:
  # result = ncbi.esearch("nuccore", "Mycoplasma[orgn] AND complete genome", retmax: 0, use_history: true)
  # ncbi.efetch("nuccore", result.history.not_nil!, rettype: "fasta", batch_size: 100) do |chunk|
  #   File.write("genomes.fa", chunk, mode: "a")
  # end
  # ```
  #
  # ## Requests
  #
  # Every request is a form-encoded POST, so ID lists of any length fit, and
  # carries `tool`, `email` (when known), and `api_key` (when set). Options a
  # method has no argument for go in *params*, as NCBI names them
  # (`{"sort" => "pub_date", "datetype" => "pdat"}`); a key the method sets
  # itself raises `ArgumentError` instead of being silently overridden. ID
  # arguments take strings or integers. Methods that take IDs send them in
  # batches of *batch_size* and gather the results; an empty ID list sends
  # nothing. `request` sends any utility with raw parameters.
  #
  # ## Rate limit and retries
  #
  # NCBI allows 3 requests per second without an API key and 10 with one.
  # Clients share a process-wide `RateLimiter` per key (see
  # `RateLimiter.shared`) that spaces requests at that rate, so separate
  # clients and fibers together stay within it; *requests_per_second* or
  # *rate_limiter* override it.
  #
  # A request that gets no response (`Transport::Error`) or HTTP 429, 500,
  # 502, 503, or 504 is retried up to *max_retries* times, waiting as long as
  # the `Retry-After` header asks, or else *retry_delay* doubled after each
  # attempt, at most *max_retry_delay*. Each retry also waits for the rate
  # limiter.
  #
  # ## Errors
  #
  # Any other HTTP status, a retried request that still fails, and an
  # `<ERROR>` element in an XML response raise `Bio::NetworkError`, with the
  # request as a URL (`api_key` redacted, long values shortened), the status
  # (200 for an error NCBI reports in a successful response), NCBI's message,
  # and the number of attempts. A response that is not the expected XML
  # raises `Bio::ParseError`. ESummary is the exception to the `<ERROR>` rule:
  # NCBI lists the IDs it has no summary for as errors next to the summaries
  # it found, so those are logged as warnings on `bio.ncbi`, and only a
  # response with no summary at all raises.
  #
  # ## Differences from BioRuby
  #
  # Methods take the database first and keyword options rather than a hash;
  # results are typed (`SearchResult`, `DbInfo`, `DocSum`, `LinkSet`,
  # `History`) instead of ID arrays scanned out of the XML with regular
  # expressions. `esearch` returns one page; `esearch_ids` pages the way
  # BioRuby's `esearch(term, hash, limit, step)` does (`limit: nil` is
  # BioRuby's `limit = 0`, everything) and `esearch_count` is its
  # `rettype=count`. ESummary, ELink, EPost, and the history server are new.
  # An `email` is optional (BioRuby raises without one) and no BioRuby
  # address is sent by default. The rate limiter is shared per API key rather
  # than per process. `ESearch` and `EFetch`, BioRuby's per-database shortcut
  # modules, have no equivalent: pass the database and `rettype`.
  class REST
    BASE_URL   = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    GQUERY_URL = "https://eutils.ncbi.nlm.nih.gov/gquery"

    # Retired NCBI databases explicitly skipped by this client.
    RETIRED_DATABASES = {"unigene"}

    # Statuses retried as transient: rate limit exceeded, and server errors.
    RETRY_STATUSES = {429, 500, 502, 503, 504}

    # Requests per second NCBI allows without and with an API key.
    DEFAULT_RATE =  3.0
    API_KEY_RATE = 10.0

    alias Params = Hash(String, String)

    getter email : String?
    getter tool : String
    getter api_key : String?
    getter base_url : String
    getter rate_limiter : RateLimiter
    getter max_retries : Int32
    getter retry_delay : Time::Span
    getter max_retry_delay : Time::Span

    def initialize(*, email : String? = NCBI.default_email, tool : String = NCBI.default_tool,
                   api_key : String? = NCBI.default_api_key, base_url : String = BASE_URL,
                   @transport : Transport = HTTPTransport.new, requests_per_second : Float64? = nil,
                   rate_limiter : RateLimiter? = nil, @max_retries : Int32 = 3,
                   @retry_delay : Time::Span = 1.second, @max_retry_delay : Time::Span = 1.minute,
                   @clock : Clock = Clock.system)
      @email = check_token("email", email)
      @tool = check_token("tool", tool) || raise ArgumentError.new("tool must not be empty")
      @api_key = check_token("api_key", api_key)
      @base_url = base_url.ends_with?('/') ? base_url : "#{base_url}/"
      raise ArgumentError.new("max_retries must not be negative, not #{@max_retries}") if @max_retries < 0
      if @retry_delay.negative? || @max_retry_delay.negative?
        raise ArgumentError.new("retry delays must not be negative")
      end
      @rate_limiter = rate_limiter ||
                      RateLimiter.shared(@api_key, requests_per_second || (@api_key ? API_KEY_RATE : DEFAULT_RATE))
    end

    # The names of every Entrez database.
    def einfo : Array(String)
      root = xml("einfo", merge([] of {String, String}, Params.new))
      XMLParse.list(root, "DbList", "DbName")
    end

    # The description, record count, searchable fields, and links of *db*.
    def einfo(db : String) : DbInfo
      check_supported_db(db)
      DbInfo.from_xml(xml("einfo", merge([{"db", db}], Params.new)))
    end

    # One page of the IDs in *db* that match *term*: *retmax* IDs from the
    # zero-based *retstart*, and the total count.
    #
    # With *use_history*, the whole result set is also stored on the history
    # server (`SearchResult#history`), ready for `efetch` and `esummary`;
    # `retmax: 0` then fetches no IDs at all. With *history*, the search runs
    # in that `WebEnv` session, so *term* can combine earlier sets as `#1`,
    # `#2`, ... (their query keys) and the result is stored there too.
    def esearch(db : String, term : String, *, retstart : Int = 0, retmax : Int = 20, use_history : Bool = false,
                history : History? = nil, params : Params = Params.new) : SearchResult
      check_supported_db(db)
      check_range(retstart, retmax)
      form = [{"db", db}, {"term", term}, {"retstart", retstart.to_s}, {"retmax", retmax.to_s}]
      if history
        check_db(history, db)
        form << {"WebEnv", history.web_env}
      end
      form << {"usehistory", "y"} if use_history || history
      SearchResult.from_xml(xml("esearch", merge(form, params)), db)
    end

    # The number of records in *db* that match *term*.
    def esearch_count(db : String, term : String, *, params : Params = Params.new) : Int64
      check_supported_db(db)
      XMLParse.int64(xml("esearch", merge([{"db", db}, {"term", term}, {"rettype", "count"}], params)), "Count")
    end

    # The first *limit* IDs in *db* that match *term* (all of them with
    # `limit: nil`), fetched in pages of *page_size* (NCBI's maximum is
    # 10,000).
    #
    # PubMed returns no more than the first 10,000 IDs this way; use
    # `esearch(use_history: true)` and `efetch` with the history beyond that.
    def esearch_ids(db : String, term : String, *, limit : Int? = 100, page_size : Int = 10_000,
                    params : Params = Params.new) : Array(String)
      raise ArgumentError.new("limit must not be negative, not #{limit}") if limit && limit < 0
      raise ArgumentError.new("page_size must be positive, not #{page_size}") unless page_size > 0
      ids = [] of String
      loop do
        wanted = limit ? Math.min(page_size, limit - ids.size) : page_size
        break if wanted <= 0
        page = esearch(db, term, retstart: ids.size, retmax: wanted, params: params)
        ids.concat(page.ids)
        break if page.ids.size < wanted || ids.size >= page.count
      end
      ids
    end

    # The records *ids* of *db*, in *rettype* and *retmode* (see NCBI's
    # EFetch documentation for each database's values), as one string: the
    # responses to each batch of *batch_size* IDs, concatenated.
    #
    # Concatenated XML is not one document; use the block form, which yields
    # each response as it arrives, when an XML fetch may take more than one
    # batch.
    def efetch(db : String, ids : Enumerable, *, rettype : String? = nil, retmode : String? = nil,
               batch_size : Int = 200, params : Params = Params.new) : String
      String.build do |io|
        efetch(db, ids, rettype: rettype, retmode: retmode, batch_size: batch_size, params: params) { |body| io << body }
      end
    end

    # Yields the response to each batch of *batch_size* of *ids*.
    def efetch(db : String, ids : Enumerable, *, rettype : String? = nil, retmode : String? = nil,
               batch_size : Int = 200, params : Params = Params.new, & : String ->) : Nil
      check_supported_db(db)
      each_id_batch(ids, batch_size) do |batch|
        yield post("efetch", merge([{"db", db}, {"id", batch}] + format(rettype, retmode), params))
      end
    end

    # The records of a stored result set, from the zero-based *retstart*:
    # *retmax* of them, or all to the end of the set (which needs
    # `History#count`). Fetched in batches of *batch_size* and concatenated.
    def efetch(db : String, history : History, *, rettype : String? = nil, retmode : String? = nil,
               retstart : Int = 0, retmax : Int? = nil, batch_size : Int = 500, params : Params = Params.new) : String
      String.build do |io|
        efetch(db, history, rettype: rettype, retmode: retmode, retstart: retstart, retmax: retmax,
          batch_size: batch_size, params: params) { |body| io << body }
      end
    end

    # Yields the response to each batch of a stored result set.
    def efetch(db : String, history : History, *, rettype : String? = nil, retmode : String? = nil,
               retstart : Int = 0, retmax : Int? = nil, batch_size : Int = 500, params : Params = Params.new,
               & : String ->) : Nil
      check_supported_db(db)
      each_history_batch(db, history, retstart, retmax, batch_size) do |form|
        yield post("efetch", merge(form + format(rettype, retmode), params))
      end
    end

    # The document summaries of *ids* in *db*, in batches of *batch_size*.
    def esummary(db : String, ids : Enumerable, *, batch_size : Int = 200,
                 params : Params = Params.new) : Array(DocSum)
      check_supported_db(db)
      summaries = [] of DocSum
      each_id_batch(ids, batch_size) do |batch|
        summaries.concat(summary_page(merge([{"db", db}, {"id", batch}], params)))
      end
      summaries
    end

    # The document summaries of a stored result set, with the paging of the
    # history form of `efetch`.
    def esummary(db : String, history : History, *, retstart : Int = 0, retmax : Int? = nil,
                 batch_size : Int = 500, params : Params = Params.new) : Array(DocSum)
      check_supported_db(db)
      summaries = [] of DocSum
      each_history_batch(db, history, retstart, retmax, batch_size) do |form|
        summaries.concat(summary_page(merge(form, params)))
      end
      summaries
    end

    # The records linked from *ids* in *dbfrom* (ELink `neighbor`): to *db*
    # (all databases if `nil`), through *linkname* only if given (for example
    # `"pubmed_pmc"`).
    #
    # All *ids* make one `LinkSet` whose links are the union of theirs;
    # with `per_id: true` each ID gets its own `LinkSet`, in order.
    def elink(dbfrom : String, ids : Enumerable, *, db : String? = nil, linkname : String? = nil,
              per_id : Bool = false, params : Params = Params.new) : Array(LinkSet)
      root = elink_xml(dbfrom, ids, db, linkname, per_id, "neighbor", params) || return [] of LinkSet
      XMLParse.children(root, "LinkSet").map { |node| LinkSet.from_xml(node) }
    end

    # Stores the records linked from *ids* on the history server (ELink
    # `neighbor_history`) and returns one `LinkSet::LinkHistory` per link
    # name. The count of each set is unknown, so pass `retmax` to `efetch`.
    def elink_history(dbfrom : String, ids : Enumerable, *, db : String, linkname : String? = nil,
                      params : Params = Params.new) : Array(LinkSet::LinkHistory)
      root = elink_xml(dbfrom, ids, db, linkname, false, "neighbor_history", params) ||
             return [] of LinkSet::LinkHistory
      XMLParse.children(root, "LinkSet").flat_map { |node| LinkSet.from_xml(node).histories }
    end

    # Stores *ids* of *db* on the history server, in a new session or, with
    # *history*, in that one, and returns the new set. Its `count` is the
    # number of distinct IDs sent.
    def epost(db : String, ids : Enumerable, *, history : History? = nil) : History
      check_supported_db(db)
      list = id_list(ids)
      raise ArgumentError.new("epost needs at least one ID") if list.empty?
      form = [{"db", db}, {"id", list.join(',')}]
      if history
        check_db(history, db)
        form << {"WebEnv", history.web_env}
      end
      root = xml("epost", merge(form, Params.new))
      History.new(db, XMLParse.text(root, "WebEnv"), XMLParse.int32(root, "QueryKey"), list.uniq.size.to_i64)
    end

    # Matches PubMed citations (`ecitmatch.cgi`) by journal, year, volume,
    # first page, author name, and caller key. Returns one `CitationMatch`
    # per input query in NCBI's order.
    def ecitmatch(citations : Enumerable(CitationQuery), *, db : String = "pubmed",
                  retmode : String = "xml", params : Params = Params.new) : Array(CitationMatch)
      check_supported_db(db)
      list = citations.to_a
      return [] of CitationMatch if list.empty?
      bdata = list.map(&.to_bdata).join('\r')
      form = merge([{"db", db}, {"retmode", retmode}, {"bdata", bdata}], params)
      body = post_url("#{@base_url}ecitmatch.cgi", "ecitmatch", form)
      CitationMatch.parse(body)
    end

    # Searches all Entrez databases for *term* and returns per-database hit
    # counts (`gquery`, the live successor to `egquery.fcgi`).
    def egquery(term : String, *, params : Params = Params.new) : GlobalQueryResult
      raise ArgumentError.new("term must not be empty") if term.strip.empty?
      form = merge([{"term", term}, {"retmode", "xml"}], params)
      url = gquery_endpoint
      body = post_url(url, "egquery", form)
      root = parse_and_check_xml(body, "egquery", url, form)
      GlobalQueryResult.from_xml(root)
    end

    # Checks spelling of *term* against *db* (`espell.fcgi`).
    def espell(db : String, term : String, *, params : Params = Params.new) : SpellResult
      check_supported_db(db)
      raise ArgumentError.new("term must not be empty") if term.strip.empty?
      root = xml("espell", merge([{"db", db}, {"term", term}], params))
      SpellResult.from_xml(root)
    end

    # Sends *utility* (`"esearch"`, `"ecitmatch"`, ...) with *params* plus
    # `tool`, `email`, and `api_key`, and returns the response body, with the
    # rate limit, retries, and HTTP error handling of every other method. The
    # body is not checked for `<ERROR>` elements.
    def request(utility : String, params : Params = Params.new) : String
      unless utility.matches?(/\A[a-z]+\z/)
        raise ArgumentError.new("Expected an E-utility name such as \"esearch\", not #{utility.inspect}")
      end
      if db = params["db"]?
        check_supported_db(db)
      end
      if utility == "ecitmatch"
        post_url("#{@base_url}ecitmatch.cgi", utility, merge([] of {String, String}, params))
      elsif utility == "egquery"
        post_url(gquery_endpoint, utility, merge([] of {String, String}, params))
      else
        post(utility, merge([] of {String, String}, params))
      end
    end

    private def elink_xml(dbfrom, ids, db, linkname, per_id, cmd, params) : XML::Node?
      check_supported_db(dbfrom)
      check_supported_db(db) if db
      list = id_list(ids)
      return if list.empty?
      form = [{"dbfrom", dbfrom}, {"cmd", cmd}]
      form << {"db", db} if db
      form << {"linkname", linkname} if linkname
      if per_id
        list.each { |id| form << {"id", id} }
      else
        form << {"id", list.join(',')}
      end
      xml("elink", merge(form, params))
    end

    private def summary_page(form) : Array(DocSum)
      root = xml("esummary", form, partial: "DocSum")
      XMLParse.children(root, "DocSum").map { |node| DocSum.from_xml(node) }
    end

    private def format(rettype, retmode) : Array({String, String})
      form = [] of {String, String}
      form << {"rettype", rettype} if rettype
      form << {"retmode", retmode} if retmode
      form
    end

    private def each_id_batch(ids, batch_size, &)
      raise ArgumentError.new("batch_size must be positive, not #{batch_size}") unless batch_size > 0
      id_list(ids).each_slice(batch_size) { |batch| yield batch.join(',') }
    end

    # Yields the form of each batch of a history fetch.
    private def each_history_batch(db, history, retstart, retmax, batch_size, &)
      check_db(history, db)
      check_range(retstart, retmax || 0)
      raise ArgumentError.new("batch_size must be positive, not #{batch_size}") unless batch_size > 0
      stop = if retmax
               retstart.to_i64 + retmax
             elsif count = history.count
               count
             else
               raise ArgumentError.new("The size of this result set is unknown; pass retmax")
             end
      start = retstart.to_i64
      while start < stop
        size = Math.min(batch_size.to_i64, stop - start)
        yield [{"db", db}, {"WebEnv", history.web_env}, {"query_key", history.query_key.to_s},
               {"retstart", start.to_s}, {"retmax", size.to_s}]
        start += size
      end
    end

    private def check_range(retstart, retmax) : Nil
      raise ArgumentError.new("retstart must not be negative, not #{retstart}") if retstart < 0
      raise ArgumentError.new("retmax must not be negative, not #{retmax}") if retmax < 0
    end

    private def check_db(history : History, db : String) : Nil
      return if history.db == db
      raise ArgumentError.new("History is of database #{history.db.inspect}, not #{db.inspect}")
    end

    private def check_supported_db(db : String) : Nil
      if RETIRED_DATABASES.includes?(db.downcase)
        raise ArgumentError.new("NCBI database #{db.inspect} has been retired and is explicitly skipped")
      end
    end

    private def gquery_endpoint : String
      if @base_url.ends_with?("/entrez/eutils/")
        "#{@base_url.rchop("/entrez/eutils/")}/gquery"
      else
        "#{@base_url}egquery.fcgi"
      end
    end

    private def check_token(name : String, value : String?) : String?
      return if value.nil?
      raise ArgumentError.new("#{name} must not be empty") if value.empty?
      raise ArgumentError.new("#{name} must not contain whitespace: #{value.inspect}") if value.each_char.any?(&.whitespace?)
      value
    end

    private def id_list(ids : Enumerable) : Array(String)
      ids.map do |id|
        text = id.to_s.strip
        if text.empty? || text.includes?(',') || text.each_char.any?(&.whitespace?)
          raise ArgumentError.new("Invalid ID #{id.to_s.inspect}")
        end
        text
      end
    end

    # *form* plus the caller's *params*, which must not repeat a key the
    # method sets, then `tool`, `email`, and `api_key`.
    private def merge(form : Array({String, String}), params : Params) : Array({String, String})
      params.each_key do |key|
        if key.in?("tool", "email", "api_key") || form.any?(&.[0].==(key))
          raise ArgumentError.new("Parameter #{key.inspect} is set by the client; use its argument instead")
        end
      end
      result = form + params.to_a
      result << {"tool", @tool}
      @email.try { |email| result << {"email", email} }
      @api_key.try { |key| result << {"api_key", key} }
      result
    end

    # Posts *form* (already through `merge`) and parses the XML response,
    # raising for non-empty `<ERROR>` elements. With *partial*, errors are
    # only logged if the response also has elements of that name.
    private def xml(utility : String, form : Array({String, String}), partial : String? = nil) : XML::Node
      url = "#{@base_url}#{utility}.fcgi"
      body = post_url(url, utility, form)
      parse_and_check_xml(body, utility, url, form, partial)
    end

    private def parse_and_check_xml(body : String, utility : String, url : String,
                                    form : Array({String, String}), partial : String? = nil) : XML::Node
      root = XMLParse.document(body, utility)
      errors = XMLParse.children(root, "ERROR").map(&.content.strip).reject(&.empty?)
      unless errors.empty?
        if partial && XMLParse.child?(root, partial)
          errors.each { |error| Log.warn { "NCBI #{utility}: #{error}" } }
        else
          raise NetworkError.new("NCBI #{utility} reported an error", url: describe_url(url, form),
            status_code: 200, server_message: errors.join("; "))
        end
      end
      root
    end

    private def post(utility : String, form : Array({String, String})) : String
      post_url("#{@base_url}#{utility}.fcgi", utility, form)
    end

    private def post_url(url : String, utility : String, form : Array({String, String})) : String
      body = URI::Params.build { |builder| form.each { |(key, value)| builder.add(key, value) } }
      attempts = 0
      loop do
        attempts += 1
        @rate_limiter.wait
        begin
          response = @transport.post(url, body)
        rescue ex : Transport::Error
          if attempts <= @max_retries
            Log.warn { "NCBI #{utility}: #{ex.message}; retrying (attempt #{attempts} of #{@max_retries + 1})" }
            @clock.sleep(backoff(attempts, nil))
            next
          end
          raise NetworkError.new("NCBI #{utility} request failed", url: describe_url(url, form),
            attempts: attempts, cause: ex)
        end
        return response.body if response.success?

        status = response.status_code
        message = server_message(response.body)
        if RETRY_STATUSES.includes?(status) && attempts <= @max_retries
          Log.warn { "NCBI #{utility}: HTTP #{status}; retrying (attempt #{attempts} of #{@max_retries + 1})" }
          @clock.sleep(backoff(attempts, response.headers["Retry-After"]?))
          next
        end
        raise NetworkError.new("NCBI #{utility} request failed", url: describe_url(url, form),
          status_code: status, server_message: message, attempts: attempts)
      end
    end

    # How long to wait before retry *attempts*: `Retry-After` seconds if the
    # server sent them, else `retry_delay` doubled per attempt; at most
    # `max_retry_delay`.
    private def backoff(attempts : Int32, retry_after : String?) : Time::Span
      delay = retry_after.try(&.strip.to_i?).try(&.clamp(0, nil).seconds) ||
              @retry_delay * (2.0 ** (attempts - 1))
      delay > @max_retry_delay ? @max_retry_delay : delay
    end

    # The request as a URL, for error messages: `api_key` redacted and values
    # over 100 characters (long ID lists) shortened.
    private def describe(utility : String, form : Array({String, String})) : String
      describe_url("#{@base_url}#{utility}.fcgi", form)
    end

    private def describe_url(url : String, form : Array({String, String})) : String
      query = URI::Params.build do |builder|
        form.each do |(key, value)|
          value = "REDACTED" if key == "api_key"
          value = "#{value[0, 100]}...(#{value.size} characters)" if value.size > 100
          builder.add(key, value)
        end
      end
      "#{url}?#{query}"
    end

    # NCBI's explanation in an error response: the `error` of a JSON body,
    # the `<ERROR>` elements of an XML one, or the start of the text with
    # markup removed.
    private def server_message(body : String) : String?
      text = body.strip
      return if text.empty?
      if text.starts_with?('{')
        begin
          error = JSON.parse(text)["error"]?.try(&.as_s?)
          return error if error
        rescue JSON::ParseException
        end
      end
      errors = text.scan(%r{<ERROR>(.*?)</ERROR>}m).map(&.[1].strip)
      return errors.join("; ") unless errors.empty?
      plain = text.gsub(/<[^>]*>/, " ").split.join(' ')
      plain.size > 200 ? "#{plain[0, 200]}..." : plain.presence
    end
  end
end
