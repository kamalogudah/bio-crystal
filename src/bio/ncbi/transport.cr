require "http/client"

module Bio::NCBI
  # Sends one form-encoded POST request and returns the response, whatever
  # its status. `Bio::NCBI::REST` adds the parameters, rate limit, retries,
  # and error handling; a transport only moves bytes. `HTTPTransport` is the
  # real one; tests substitute one that replays recorded responses.
  abstract class Transport
    # The request reached no response: the connection failed, timed out, or
    # broke. `Bio::NCBI::REST` retries it and reports it as the `cause` of a
    # `Bio::NetworkError`.
    class Error < Bio::Error
    end

    # POSTs *form*, an `application/x-www-form-urlencoded` body, to *url*.
    # Raises `Transport::Error` if no response arrives.
    abstract def post(url : String, form : String) : HTTP::Client::Response
  end

  # A `Transport` on `HTTP::Client`, with a new connection for each request.
  # Compressed responses are decompressed.
  #
  # Anything `HTTP::Client` raises while connecting, sending, or reading
  # (socket and DNS errors, timeouts, TLS failures, a malformed response)
  # becomes a `Transport::Error` with the original as its `cause`.
  class HTTPTransport < Transport
    getter connect_timeout : Time::Span
    getter read_timeout : Time::Span

    def initialize(*, @connect_timeout : Time::Span = 30.seconds, @read_timeout : Time::Span = 5.minutes,
                   @user_agent : String = "bio-crystal")
    end

    def post(url : String, form : String) : HTTP::Client::Response
      uri = URI.parse(url)
      unless uri.scheme.in?("http", "https") && uri.host.presence
        raise ArgumentError.new("Expected an http or https URL, not #{url.inspect}")
      end
      headers = HTTP::Headers{"Content-Type" => "application/x-www-form-urlencoded", "User-Agent" => @user_agent}
      begin
        HTTP::Client.new(uri) do |client|
          client.connect_timeout = @connect_timeout
          client.read_timeout = @read_timeout
          client.post(uri.request_target, headers: headers, body: form)
        end
      rescue ex
        raise Error.new("#{ex.class}: #{ex.message}", ex)
      end
    end
  end
end
