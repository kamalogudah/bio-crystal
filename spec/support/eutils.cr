require "../../src/bio/pubmed"

# A `Bio::NCBI::Clock` that only moves when told to or when something sleeps
# on it, so rate limits and backoff are checked without waiting.
class FakeClock < Bio::NCBI::Clock
  getter now : Time::Span = Time::Span.zero

  # Every `sleep`, in order.
  getter sleeps = [] of Time::Span

  def sleep(span : Time::Span) : Nil
    @sleeps << span
    @now += span
  end

  def advance(span : Time::Span) : Nil
    @now += span
  end
end

# A `Bio::NCBI::Transport` that records each request and answers it with the
# next queued reply: a recorded body from `spec/fixtures/eutils`, or a
# connection failure. An unexpected request fails the example.
class ReplayTransport < Bio::NCBI::Transport
  record Request, url : String, form : URI::Params, time : Time::Span do
    # The values of the form field *name*.
    def [](name : String) : String
      form[name]
    end

    def []?(name : String) : String?
      form[name]?
    end
  end

  private record Reply, status : Int32, body : String, headers : HTTP::Headers, error : String?

  getter requests = [] of Request
  @replies = Deque(Reply).new

  # *clock* stamps each request with its time.
  def initialize(@clock : Bio::NCBI::Clock = FakeClock.new)
  end

  # Queues the fixture *name* as the next reply.
  def reply(name : String, status : Int32 = 200, headers : HTTP::Headers = HTTP::Headers.new) : self
    reply_body(File.read(fixture_path("eutils", name)), status, headers)
  end

  def reply_body(body : String, status : Int32 = 200, headers : HTTP::Headers = HTTP::Headers.new) : self
    @replies << Reply.new(status, body, headers, nil)
    self
  end

  # Queues a request that gets no response.
  def fail(message : String = "Connection refused") : self
    @replies << Reply.new(0, "", HTTP::Headers.new, message)
    self
  end

  # Returns `true` once every queued reply has been used.
  def done? : Bool
    @replies.empty?
  end

  def post(url : String, form : String) : HTTP::Client::Response
    @requests << Request.new(url, URI::Params.parse(form), @clock.now)
    reply = @replies.shift? || raise "Unexpected request: #{url}?#{form}"
    raise Bio::NCBI::Transport::Error.new(reply.error) if reply.error
    HTTP::Client::Response.new(HTTP::Status.new(reply.status), reply.body, reply.headers)
  end
end

EUTILS = Bio::NCBI::REST::BASE_URL

# A client on *transport* that never reaches NCBI or sleeps: the rate limiter
# runs on *rate_clock* and backoff on *clock*, both fake unless given. No
# email or API key comes from the environment.
def replay_client(transport : ReplayTransport, *, clock : Bio::NCBI::Clock = FakeClock.new,
                  rate_clock : Bio::NCBI::Clock = FakeClock.new, email : String? = "dev@example.org",
                  api_key : String? = nil, requests_per_second : Float64 = 3.0, max_retries : Int32 = 3,
                  retry_delay : Time::Span = 1.second, max_retry_delay : Time::Span = 1.minute) : Bio::NCBI::REST
  Bio::NCBI::REST.new(email: email, api_key: api_key, transport: transport, clock: clock,
    rate_limiter: Bio::NCBI::RateLimiter.new(requests_per_second, rate_clock), max_retries: max_retries,
    retry_delay: retry_delay, max_retry_delay: max_retry_delay)
end

# The client for live `network` specs: `NCBI_EMAIL` and `NCBI_API_KEY` from
# the environment if set, with the default transport and shared rate limit.
def live_client : Bio::NCBI::REST
  Bio::NCBI::REST.new
end
