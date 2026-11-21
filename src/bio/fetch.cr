require "http/client"
require "uri"
require "../bio/errors"

module Bio::Fetch
  # EMBL-EBI Dbfetch REST client. The service's database and format catalogues
  # are dynamic; callers choose a database, identifier, and output format.
  class REST
    BASE_URL = "https://www.ebi.ac.uk/Tools/dbfetch/dbfetch"

    getter base_url : String
    getter timeout : Time::Span

    def initialize(*, base_url : String = BASE_URL, @timeout : Time::Span = 30.seconds)
      @base_url = base_url.rstrip('/')
      raise ArgumentError.new("timeout must be positive") unless @timeout > Time::Span.zero
    end

    # Retrieves one or more identifiers in the Dbfetch REST path format.
    # HTTP errors (including unknown IDs/databases) raise `Bio::NetworkError`.
    def fetch(database : String, ids : Enumerable(String), format : String = "default", *, style : String = "raw") : String
      check_component("database", database)
      check_component("format", format)
      check_component("style", style)
      entries = ids.to_a
      raise ArgumentError.new("ids must not be empty") if entries.empty?
      entries.each { |id| check_component("id", id) }
      path = [database, entries.join(","), format].map { |part| URI.encode_path(part) }.join('/')
      get("#{@base_url}/#{path}?style=#{URI.encode_www_form(style)}")
    end

    def fetch(database : String, id : String, format : String = "default", *, style : String = "raw") : String
      fetch(database, [id], format, style: style)
    end

    private def get(url : String) : String
      uri = URI.parse(url)
      begin
        HTTP::Client.new(uri) do |client|
          client.connect_timeout = @timeout
          client.read_timeout = @timeout
          response = client.get(uri.request_target, headers: HTTP::Headers{"User-Agent" => "bio-crystal"})
          unless response.success?
            raise Bio::NetworkError.new("Dbfetch request failed", url: url, status_code: response.status_code,
              server_message: response.body.strip.presence)
          end
          response.body
        end
      rescue ex : Bio::NetworkError
        raise ex
      rescue ex
        raise Bio::NetworkError.new("Dbfetch transport failed", url: url, cause: ex)
      end
    end

    private def check_component(name : String, value : String) : Nil
      raise ArgumentError.new("#{name} must not be empty") if value.empty?
      raise ArgumentError.new("#{name} contains a path or query delimiter") if value.includes?('/') || value.includes?('?') || value.includes?('#')
    end
  end
end
