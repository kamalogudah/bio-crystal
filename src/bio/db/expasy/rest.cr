require "http/client"
require "log"
require "uri"
require "../../errors"
require "../../ncbi/rate_limiter"
require "../prosite"
require "../uniprotkb"
require "./enzyme"
require "./prodoc"
require "./cellosaurus"
require "./scan_prosite"

module Bio::ExPASy
  # :nodoc:
  Log = ::Log.for("bio.expasy")

  # Client for SIB ExPASy web services: ENZYME, PROSITE, PRODOC, ScanProsite,
  # Cellosaurus, and UniProtKB/Swiss-Prot entry retrieval.
  #
  # This file is opt-in (`require "bio-crystal/bio/db/expasy/rest"`) so the
  # core shard remains free of HTTP and libxml2 requirements unless requested.
  #
  # Requests follow polite throttling (`requests_per_second`, default 3.0) via
  # `Bio::NCBI::RateLimiter`, follow HTTP 301/302/303/307/308 redirects (as
  # used by ScanProsite's `PSScan.cgi`), and retry transient transport errors
  # and HTTP 429/500/502/503/504 responses with exponential backoff and
  # `Retry-After` support.
  class REST
    ENZYME_BASE_URL      = "https://enzyme.expasy.org"
    PROSITE_BASE_URL     = "https://prosite.expasy.org"
    SCANPROSITE_URL      = "https://prosite.expasy.org/cgi-bin/prosite/scanprosite/PSScan.cgi"
    CELLOSAURUS_BASE_URL = "https://api.cellosaurus.org"
    UNIPROT_BASE_URL     = "https://rest.uniprot.org"

    RETRY_STATUSES = {429, 500, 502, 503, 504}
    DEFAULT_RATE   = 3.0

    # Minimal HTTP transport interface for ExPASy GET/POST requests.
    abstract class Transport
      class Error < Bio::Error
      end

      abstract def get(url : String) : HTTP::Client::Response
      abstract def post(url : String, form : String) : HTTP::Client::Response
    end

    # Default `HTTP::Client` transport with timeouts and redirect following.
    class HTTPTransport < Transport
      getter connect_timeout : Time::Span
      getter read_timeout : Time::Span
      getter max_redirects : Int32

      def initialize(*, @connect_timeout : Time::Span = 30.seconds, @read_timeout : Time::Span = 2.minutes,
                     @user_agent : String = "bio-crystal", @max_redirects : Int32 = 5)
      end

      def get(url : String) : HTTP::Client::Response
        request(:get, url, nil)
      end

      def post(url : String, form : String) : HTTP::Client::Response
        request(:post, url, form)
      end

      private def request(method : Symbol, url : String, form : String?) : HTTP::Client::Response
        target = url
        current_method = method
        current_form = form

        (@max_redirects + 1).times do
          uri = URI.parse(target)
          unless uri.scheme.in?("http", "https") && uri.host.presence
            raise ArgumentError.new("Expected an http or https URL, not #{target.inspect}")
          end
          begin
            response = HTTP::Client.new(uri) do |client|
              client.connect_timeout = @connect_timeout
              client.read_timeout = @read_timeout
              headers = HTTP::Headers{"User-Agent" => @user_agent}
              if current_method == :post
                headers["Content-Type"] = "application/x-www-form-urlencoded"
                client.post(uri.request_target, headers: headers, body: current_form || "")
              else
                client.get(uri.request_target, headers: headers)
              end
            end
            if response.status_code.in?(301, 302, 303, 307, 308) && (location = response.headers["Location"]?)
              target = uri.resolve(location).to_s
              if response.status_code == 303
                current_method = :get
                current_form = nil
              end
              next
            end
            return response
          rescue ex : ArgumentError
            raise ex
          rescue ex
            raise Error.new("#{ex.class}: #{ex.message}", ex)
          end
        end
        raise Error.new("Too many redirects for #{url}")
      end
    end

    getter enzyme_base_url : String
    getter prosite_base_url : String
    getter scanprosite_url : String
    getter cellosaurus_base_url : String
    getter uniprot_base_url : String
    getter rate_limiter : Bio::NCBI::RateLimiter
    getter max_retries : Int32
    getter retry_delay : Time::Span
    getter max_retry_delay : Time::Span

    def initialize(*,
                   enzyme_base_url : String = ENZYME_BASE_URL,
                   prosite_base_url : String = PROSITE_BASE_URL,
                   scanprosite_url : String = SCANPROSITE_URL,
                   cellosaurus_base_url : String = CELLOSAURUS_BASE_URL,
                   uniprot_base_url : String = UNIPROT_BASE_URL,
                   @transport : Transport = HTTPTransport.new,
                   requests_per_second : Float64 = DEFAULT_RATE,
                   rate_limiter : Bio::NCBI::RateLimiter? = nil,
                   @max_retries : Int32 = 3,
                   @retry_delay : Time::Span = 1.second,
                   @max_retry_delay : Time::Span = 1.minute,
                   @clock : Bio::NCBI::Clock = Bio::NCBI::Clock.system)
      @enzyme_base_url = enzyme_base_url.rstrip('/')
      @prosite_base_url = prosite_base_url.rstrip('/')
      @scanprosite_url = scanprosite_url
      @cellosaurus_base_url = cellosaurus_base_url.rstrip('/')
      @uniprot_base_url = uniprot_base_url.rstrip('/')
      raise ArgumentError.new("max_retries must not be negative, not #{@max_retries}") if @max_retries < 0
      if @retry_delay.negative? || @max_retry_delay.negative?
        raise ArgumentError.new("retry delays must not be negative")
      end
      @rate_limiter = rate_limiter || Bio::NCBI::RateLimiter.shared("expasy", requests_per_second)
    end

    # Fetches and parses an ENZYME record by EC number (e.g. `"1.1.1.27"`).
    def enzyme(ec : String) : Enzyme
      unless ec.matches?(/\A\d+\.\d+\.\d+\.(?:\d+|n\d+)\z/)
        raise ArgumentError.new("Invalid EC number: #{ec.inspect}")
      end
      Enzyme.parse(get("#{@enzyme_base_url}/EC/#{ec}.txt", "ENZYME"))
    end

    # Fetches and parses a PROSITE entry by accession (e.g. `"PS00001"`).
    def prosite(accession : String) : Bio::PROSITE
      unless accession.matches?(/\APS\d{5}\z/)
        raise ArgumentError.new("Invalid PROSITE accession: #{accession.inspect}")
      end
      Bio::PROSITE.new(get("#{@prosite_base_url}/#{accession}.txt", "PROSITE"))
    end

    # Fetches and parses a PRODOC documentation entry (e.g. `"PDOC00001"`).
    def prodoc(accession : String) : Prodoc
      unless accession.matches?(/\APDOC\d{5}\z/)
        raise ArgumentError.new("Invalid PRODOC accession: #{accession.inspect}")
      end
      Prodoc.parse(get("#{@prosite_base_url}/#{accession}.txt", "PRODOC"))
    end

    # Fetches and parses a Cellosaurus cell line entry (e.g. `"CVCL_0001"`).
    def cellosaurus(accession : String) : Cellosaurus
      unless accession.matches?(/\ACVCL_[A-Za-z0-9]+\z/)
        raise ArgumentError.new("Invalid Cellosaurus accession: #{accession.inspect}")
      end
      Cellosaurus.parse(get("#{@cellosaurus_base_url}/cell-line/#{accession}?format=txt", "Cellosaurus"))
    end

    # Runs ScanProsite on a sequence or UniProt accession (*seq*) and parses
    # the XML matchset into a typed `ScanProsite::Result`.
    def scan_prosite(seq : String, *, sig : String? = nil, skip : Bool = true,
                     lowscore : Bool = false, minhits : Int32? = nil,
                     params : Hash(String, String) = {} of String => String) : ScanProsite::Result
      raise ArgumentError.new("seq must not be empty") if seq.strip.empty?
      form_pairs = [{"seq", seq}, {"output", "xml"}, {"skip", skip ? "on" : "off"}]
      form_pairs << {"sig", sig} if sig
      form_pairs << {"lowscore", "1"} if lowscore
      form_pairs << {"minhits", minhits.to_s} if minhits
      params.each do |k, v|
        if form_pairs.any?(&.[0].==(k))
          raise ArgumentError.new("Parameter #{k.inspect} is set by scan_prosite; use its argument instead")
        end
        form_pairs << {k, v}
      end
      body = URI::Params.build { |b| form_pairs.each { |(k, v)| b.add(k, v) } }
      ScanProsite.parse_xml(post(@scanprosite_url, body, "ScanProsite"))
    end

    # Fetches and parses a UniProtKB/Swiss-Prot flat-file record by accession
    # or entry name (e.g. `"P04637"`).
    def swissprot(accession : String) : Bio::UniProtKB
      unless accession.matches?(/\A[A-Za-z0-9_]+\z/)
        raise ArgumentError.new("Invalid UniProt accession or ID: #{accession.inspect}")
      end
      Bio::UniProtKB.new(get("#{@uniprot_base_url}/uniprotkb/#{accession}.txt", "UniProtKB"))
    end

    private def get(url : String, service : String) : String
      execute(url, service) { @transport.get(url) }
    end

    private def post(url : String, form : String, service : String) : String
      execute(url, service) { @transport.post(url, form) }
    end

    private def execute(url : String, service : String, & : -> HTTP::Client::Response) : String
      attempts = 0
      loop do
        attempts += 1
        @rate_limiter.wait
        begin
          response = yield
        rescue ex : Transport::Error
          if attempts <= @max_retries
            Log.warn { "ExPASy #{service}: #{ex.message}; retrying (attempt #{attempts} of #{@max_retries + 1})" }
            @clock.sleep(backoff(attempts, nil))
            next
          end
          raise NetworkError.new("ExPASy #{service} request failed", url: url, attempts: attempts, cause: ex)
        end
        return response.body if response.success?

        status = response.status_code
        message = response.body.strip.gsub(/<[^>]*>/, " ").split.join(' ')
        message = message.size > 200 ? "#{message[0, 200]}..." : message.presence
        if RETRY_STATUSES.includes?(status) && attempts <= @max_retries
          Log.warn { "ExPASy #{service}: HTTP #{status}; retrying (attempt #{attempts} of #{@max_retries + 1})" }
          @clock.sleep(backoff(attempts, response.headers["Retry-After"]?))
          next
        end
        raise NetworkError.new("ExPASy #{service} request failed", url: url, status_code: status,
          server_message: message, attempts: attempts)
      end
    end

    private def backoff(attempts : Int32, retry_after : String?) : Time::Span
      delay = retry_after.try(&.strip.to_i?).try(&.clamp(0, nil).seconds) ||
              @retry_delay * (2.0 ** (attempts - 1))
      delay > @max_retry_delay ? @max_retry_delay : delay
    end
  end
end
