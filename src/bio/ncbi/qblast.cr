require "uri"
require "./rest"
require "../search_io"
require "../search_io/xml"

module Bio::NCBI
  # A client for NCBI's remote BLAST service (the BLAST URL API behind
  # `Blast.cgi`, which BioPerl and Biopython call `qblast`), on the same
  # transport, rate limiter, and clock as `Bio::NCBI::REST`.
  #
  # ```
  # qblast = Bio::NCBI::QBlast.new(email: "me@example.org")
  # results = qblast.search("blastp", "swissprot", File.read("query.fa"), hitlist_size: 10)
  # results.first.hits.each { |hit| puts "#{hit.id}\t#{hit.evalue}" }
  # ```
  #
  # A search has three steps, each available alone: `#submit` (`CMD=Put`)
  # returns a `Job` with the request ID (RID) and NCBI's estimated time of
  # execution (RTOE); `#status` (`CMD=Get&FORMAT_OBJECT=SearchInfo`) says
  # whether it is waiting, ready, failed, or unknown (expired); `#fetch`
  # (`CMD=Get`) returns the report. `#wait` polls `#status` and `#results`
  # fetches and parses the report into `Bio::SearchIO::QueryResult`s.
  #
  # ## Politeness
  #
  # NCBI asks clients to send at most one request every ten seconds, to poll
  # a RID no more than once a minute, and to give a contact `email` and
  # `tool`. The defaults keep to this: `rate_limiter` spaces every request
  # ten seconds apart (shared by all clients in the process), `#wait` sleeps
  # for the RTOE before the first poll and `poll_interval` (one minute)
  # between polls, and `email` and `tool` are sent with each request. Do not
  # lower them for bulk work: use a local BLAST+ (`Bio::Blast::Runner`) or
  # NCBI's cloud BLAST.
  #
  # Failed requests are retried like `Bio::NCBI::REST`'s (transport failures
  # and HTTP 429 and 5xx, with backoff) and then raise `Bio::NetworkError`.
  # A search NCBI reports failed or expired raises `QBlast::SearchError`, and
  # one still waiting at `timeout` raises `QBlast::TimeoutError`.
  #
  # ## Differences from BioPerl and Biopython
  #
  # * The three steps are separate calls instead of one blocking `qblast`.
  # * The result is the `Bio::SearchIO` model, not text to parse.
  # * Only the BLAST URL API's own parameters are checked (program, database,
  #   query); extra *params* are sent as given, and the ones the client sets
  #   are rejected.
  class QBlast
    BASE_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"

    # The programs the URL API runs.
    PROGRAMS = %w[blastn blastp blastx tblastn tblastx]

    # What `#status` reports for a RID.
    enum Status
      # Queued or running.
      Waiting
      # Finished; `#fetch` returns the report.
      Ready
      # NCBI could not run the search.
      Failed
      # NCBI does not know the RID (it expired after about 36 hours, or was mistyped).
      Unknown
    end

    # The report layouts `#fetch` can ask for.
    enum ResultFormat
      XML
      # `XML2_S`, the single-file XML2 layout.
      XML2
      Tabular
      Text

      # The `FORMAT_TYPE` value.
      def parameter : String
        xml2? ? "XML2_S" : to_s
      end

      # The `Bio::SearchIO` layout of the report.
      def search_io_format : SearchIO::Format
        case self
        in .xml?     then SearchIO::Format::BlastXML
        in .xml2?    then SearchIO::Format::BlastXML2
        in .tabular? then SearchIO::Format::BlastTabular
        in .text?    then SearchIO::Format::BlastText
        end
      end
    end

    # A submitted search: its request ID and NCBI's estimate, in seconds, of
    # how long it will take.
    record Job, rid : String, rtoe : Int32

    # The answer to `#status`. `hits?` is whether the finished search found
    # any hit, and `nil` while it is not finished.
    record Info, status : Status, hits : Bool? do
      def hits? : Bool?
        hits
      end
    end

    # NCBI reports the search failed, or does not know its RID.
    class SearchError < Bio::Error
      getter rid : String
      getter status : Status

      def initialize(@rid : String, @status : Status)
        super("NCBI BLAST search #{@rid} #{@status.failed? ? "failed" : "is unknown (expired or mistyped RID)"}")
      end
    end

    # A search did not finish before the time limit of `#wait`.
    class TimeoutError < Bio::Error
      getter rid : String
      getter timeout : Time::Span

      def initialize(@rid : String, @timeout : Time::Span)
        super("NCBI BLAST search #{@rid} was still running after #{@timeout}")
      end
    end

    alias Params = Hash(String, String)

    # Parameters the methods set themselves.
    private RESERVED = %w[CMD RID PROGRAM DATABASE QUERY FORMAT_TYPE FORMAT_OBJECT TOOL EMAIL]

    getter email : String?
    getter tool : String
    getter base_url : String
    getter rate_limiter : RateLimiter
    getter max_retries : Int32
    getter retry_delay : Time::Span
    getter max_retry_delay : Time::Span
    getter poll_interval : Time::Span

    def initialize(*, email : String? = NCBI.default_email, tool : String = NCBI.default_tool,
                   @base_url : String = BASE_URL, @transport : Transport = HTTPTransport.new,
                   rate_limiter : RateLimiter? = nil, @max_retries : Int32 = 3,
                   @retry_delay : Time::Span = 5.seconds, @max_retry_delay : Time::Span = 1.minute,
                   @poll_interval : Time::Span = 1.minute, @clock : Clock = Clock.system)
      @email = QBlast.token("email", email)
      @tool = QBlast.token("tool", tool) || raise ArgumentError.new("tool must not be empty")
      raise ArgumentError.new("max_retries must not be negative, not #{@max_retries}") if @max_retries < 0
      if @retry_delay.negative? || @max_retry_delay.negative?
        raise ArgumentError.new("retry delays must not be negative")
      end
      raise ArgumentError.new("poll_interval must be positive") unless @poll_interval.positive?
      @rate_limiter = rate_limiter || RateLimiter.shared("qblast", 0.1)
    end

    # :nodoc:
    def self.token(name : String, value : String?) : String?
      return unless value
      raise ArgumentError.new("#{name} must not be empty") if value.empty?
      raise ArgumentError.new("#{name} must not contain whitespace") if value.matches?(/\s/)
      value
    end

    # Submits a search of *query* (FASTA text, a bare sequence, or an
    # accession or GI) against *database* with *program*.
    #
    # The common options have keywords; *params* adds any other URL API
    # parameter by its upper-case name (`{"NUCL_REWARD" => "2"}`).
    # Raises `ArgumentError` for an unknown program, an empty database or
    # query, or a reserved parameter, before any request is sent.
    def submit(program : String, database : String, query : String, *, expect : Float64? = nil,
               hitlist_size : Int? = nil, word_size : Int? = nil, matrix : String? = nil,
               filter : String? = nil, entrez_query : String? = nil, megablast : Bool? = nil,
               service : String? = nil, params : Params = Params.new) : Job
      unless PROGRAMS.includes?(program)
        raise ArgumentError.new("Unknown BLAST program #{program.inspect} (known: #{PROGRAMS.join(", ")})")
      end
      raise ArgumentError.new("database must not be empty") if database.blank?
      raise ArgumentError.new("query must not be empty") if query.blank?
      if reserved = params.keys.find { |key| RESERVED.includes?(key.upcase) }
        raise ArgumentError.new("Parameter #{reserved.inspect} is set by the client")
      end
      form = [{"CMD", "Put"}, {"PROGRAM", program}, {"DATABASE", database}, {"QUERY", query}]
      form << {"EXPECT", expect.to_s} if expect
      form << {"HITLIST_SIZE", hitlist_size.to_s} if hitlist_size
      form << {"WORD_SIZE", word_size.to_s} if word_size
      form << {"MATRIX_NAME", matrix} if matrix
      form << {"FILTER", filter} if filter
      form << {"ENTREZ_QUERY", entrez_query} if entrez_query
      form << {"MEGABLAST", megablast ? "on" : "off"} unless megablast.nil?
      form << {"SERVICE", service} if service
      params.each { |key, value| form << {key, value} }
      body = post(form)
      info = QBlast.info_block(body)
      rid = info["RID"]? || raise NetworkError.new("NCBI BLAST did not return a request ID", url: @base_url,
        status_code: 200, server_message: QBlast.server_message(body))
      Job.new(rid, info["RTOE"]?.try(&.to_i?) || 0)
    end

    # Asks NCBI how the search *rid* is doing.
    def status(rid : String) : Info
      QBlast.check_rid(rid)
      body = post([{"CMD", "Get"}, {"RID", rid}, {"FORMAT_OBJECT", "SearchInfo"}])
      info = QBlast.info_block(body)
      status = case info["Status"]?.try(&.upcase)
               when "WAITING" then Status::Waiting
               when "READY"   then Status::Ready
               when "FAILED"  then Status::Failed
               when "UNKNOWN" then Status::Unknown
               else
                 raise NetworkError.new("NCBI BLAST gave no search status", url: @base_url, status_code: 200,
                   server_message: QBlast.server_message(body))
               end
      hits = info["ThereAreHits"]?.try { |value| value.downcase == "yes" }
      Info.new(status, hits)
    end

    # Fetches the finished report of *rid* as text in *format*. Raises
    # `SearchError` if NCBI says the search failed or is unknown, and
    # `Bio::NetworkError` if it is not finished yet.
    def fetch(rid : String, format : ResultFormat = ResultFormat::XML) : String
      QBlast.check_rid(rid)
      body = post([{"CMD", "Get"}, {"RID", rid}, {"FORMAT_TYPE", format.parameter}])
      if (info = QBlast.info_block(body)) && (state = info["Status"]?)
        case state.upcase
        when "FAILED"  then raise SearchError.new(rid, Status::Failed)
        when "UNKNOWN" then raise SearchError.new(rid, Status::Unknown)
        else
          raise NetworkError.new("NCBI BLAST search #{rid} is not finished (status #{state})", url: @base_url,
            status_code: 200)
        end
      end
      body
    end

    # Waits until the search *job* (or RID) is ready, and returns its last
    # `Info`. It sleeps for the job's RTOE, then polls every `poll_interval`
    # until *timeout*. Raises `SearchError` for a failed or unknown search
    # and `TimeoutError` at *timeout*.
    def wait(job : Job | String, *, timeout : Time::Span = 30.minutes) : Info
      rid, rtoe = job.is_a?(Job) ? {job.rid, job.rtoe} : {job, 0}
      started = @clock.now
      first = rtoe.seconds
      @clock.sleep(first > timeout ? timeout : first) if first.positive?
      loop do
        info = status(rid)
        case info.status
        in .ready? then return info
        in .failed?, .unknown?
          raise SearchError.new(rid, info.status)
        in .waiting?
          raise TimeoutError.new(rid, timeout) if @clock.now - started + @poll_interval > timeout
          @clock.sleep(@poll_interval)
        end
      end
    end

    # Fetches and parses the report of *rid*: one `QueryResult` per query.
    def results(rid : String, format : ResultFormat = ResultFormat::XML) : Array(SearchIO::QueryResult)
      SearchIO.parse(fetch(rid, format), format.search_io_format)
    end

    # Submits a search, waits for it, and returns its results (see
    # `#submit`, `#wait`, and `#results`).
    def search(program : String, database : String, query : String, *, timeout : Time::Span = 30.minutes,
               format : ResultFormat = ResultFormat::XML, **options) : Array(SearchIO::QueryResult)
      job = submit(program, database, query, **options)
      wait(job, timeout: timeout)
      results(job.rid, format)
    end

    # :nodoc:
    def self.check_rid(rid : String) : Nil
      unless rid.matches?(/\A[A-Za-z0-9]+\z/)
        raise ArgumentError.new("Invalid request ID #{rid.inspect}")
      end
    end

    # :nodoc:
    #
    # The `key = value` lines between `QBlastInfoBegin` and `QBlastInfoEnd`.
    def self.info_block(body : String) : Hash(String, String)
      info = {} of String => String
      block = body[/QBlastInfoBegin(.*?)QBlastInfoEnd/m, 1]? || return info
      block.each_line do |line|
        if match = line.match(/\A\s*(\w+)\s*=\s*(.*?)\s*\z/)
          info[match[1]] = match[2]
        end
      end
      info
    end

    # :nodoc:
    #
    # NCBI's explanation in an error page: its `Message ID#` or `Error:`
    # line, or the start of the page with markup removed.
    def self.server_message(body : String) : String?
      if match = body.match(/(?:Message ID#\S+\s+)?Error:[^\n<]*/)
        return match[0].strip
      end
      plain = body.gsub(/<head>.*?<\/head>|<script.*?<\/script>|<style.*?<\/style>|<[^>]*>/m, " ").split.join(' ')
      return if plain.empty?
      plain.size > 200 ? "#{plain[0, 200]}..." : plain
    end

    private def post(form : Array({String, String})) : String
      form += [{"TOOL", @tool}]
      @email.try { |address| form << {"EMAIL", address} }
      body = URI::Params.build { |builder| form.each { |(key, value)| builder.add(key, value) } }
      attempts = 0
      loop do
        attempts += 1
        @rate_limiter.wait
        begin
          response = @transport.post(@base_url, body)
        rescue ex : Transport::Error
          if attempts <= @max_retries
            Log.warn { "NCBI BLAST: #{ex.message}; retrying (attempt #{attempts} of #{@max_retries + 1})" }
            @clock.sleep(backoff(attempts, nil))
            next
          end
          raise NetworkError.new("NCBI BLAST request failed", url: describe(form), attempts: attempts, cause: ex)
        end
        return response.body if response.success?
        status = response.status_code
        if REST::RETRY_STATUSES.includes?(status) && attempts <= @max_retries
          Log.warn { "NCBI BLAST: HTTP #{status}; retrying (attempt #{attempts} of #{@max_retries + 1})" }
          @clock.sleep(backoff(attempts, response.headers["Retry-After"]?))
          next
        end
        raise NetworkError.new("NCBI BLAST request failed", url: describe(form), status_code: status,
          server_message: QBlast.server_message(response.body), attempts: attempts)
      end
    end

    private def backoff(attempts : Int32, retry_after : String?) : Time::Span
      delay = retry_after.try(&.strip.to_i?).try(&.clamp(0, nil).seconds) ||
              @retry_delay * (2.0 ** (attempts - 1))
      delay > @max_retry_delay ? @max_retry_delay : delay
    end

    # The request as a URL for error messages, with the query shortened.
    private def describe(form : Array({String, String})) : String
      query = URI::Params.build do |builder|
        form.each do |(key, value)|
          value = "#{value[0, 60]}...(#{value.size} characters)" if value.size > 100
          builder.add(key, value)
        end
      end
      "#{@base_url}?#{query}"
    end
  end
end
