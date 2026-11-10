require "http/client"
require "uri"
require "./errors"

module Bio::TogoWS
  # TogoWS REST entry retrieval client. Database availability is maintained
  # by the service and can vary independently for each database.
  class REST
    BASE_URL = "https://togows.org"

    getter base_url : String
    getter timeout : Time::Span

    def initialize(*, base_url : String = BASE_URL, @timeout : Time::Span = 30.seconds)
      @base_url = base_url.rstrip('/')
      raise ArgumentError.new("timeout must be positive") unless @timeout > Time::Span.zero
    end

    # Retrieves one or more IDs. A format such as `fasta` or `json` is
    # appended to each ID, as defined by TogoWS.
    def entry(database : String, ids : Enumerable(String), format : String? = nil) : String
      check_component("database", database)
      entries = ids.to_a
      raise ArgumentError.new("ids must not be empty") if entries.empty?
      entries.each { |id| check_component("id", id) }
      check_component("format", format) if format
      suffix = format ? ".#{format}" : ""
      path = "entry/#{URI.encode_path(database)}/#{URI.encode_path(entries.join(","))}#{suffix}"
      get("#{@base_url}/#{path}")
    end

    def entry(database : String, id : String, format : String? = nil) : String
      entry(database, [id], format)
    end

    private def get(url : String) : String
      uri = URI.parse(url)
      begin
        HTTP::Client.new(uri) do |client|
          client.connect_timeout = @timeout
          client.read_timeout = @timeout
          response = client.get(uri.request_target, headers: HTTP::Headers{"User-Agent" => "bio-crystal"})
          unless response.success?
            raise Bio::NetworkError.new("TogoWS request failed", url: url, status_code: response.status_code,
              server_message: response.body.strip.presence)
          end
          response.body
        end
      rescue ex : Bio::NetworkError
        raise ex
      rescue ex
        raise Bio::NetworkError.new("TogoWS transport failed", url: url, cause: ex)
      end
    end

    private def check_component(name : String, value : String) : Nil
      raise ArgumentError.new("#{name} must not be empty") if value.empty?
      raise ArgumentError.new("#{name} contains a path or query delimiter") if value.includes?('/') || value.includes?('?') || value.includes?('#')
    end
  end
end
