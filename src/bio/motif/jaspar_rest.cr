require "http/client"
require "json"
require "../errors"
require "./pfm"

module Bio::Motif
  # A client for the JASPAR REST API (version 1), which serves matrices as
  # JSON. This file is not loaded by `require "bio-crystal"` (it pulls in
  # `HTTP::Client`): `require "bio-crystal/bio/motif/jaspar_rest"`. Nothing
  # runs unless you call it, and the specs use a `Fetcher` that serves
  # recorded text; the one live check is tagged `network`.
  #
  # ```
  # jaspar = Bio::Motif::JasparREST.new
  # pfm = jaspar.matrix("MA0004.1")
  # jaspar.search(name: "Arnt", collection: "CORE").map(&.matrix_id)
  # ```
  #
  # A matrix comes back as a `PFM` with `id` the matrix ID and `name` the TF
  # name; the attributes `collection`, `species`, `class`, `family`, and
  # `uniprot_ids` are filled from the response when it has them. Use
  # `.parse_matrix` to read a response you saved yourself. JASPAR asks
  # clients to be moderate; this one makes one request per call (plus one
  # per result page of a search) and does not retry.
  class JasparREST
    BASE_URL = "https://jaspar.elixir.no/api/v1"

    # Gets the text at a URL. Replace it to serve recorded responses or to change the transport.
    abstract class Fetcher
      abstract def get(url : String) : String
    end

    # HTTP GET over `HTTP::Client`, following up to 5 redirects, with a
    # timeout. An HTTP error status raises `Bio::NetworkError`.
    class HTTPFetcher < Fetcher
      def initialize(@timeout : Time::Span = 60.seconds, @user_agent : String = "bio-crystal")
      end

      def get(url : String) : String
        target = url
        6.times do
          uri = URI.parse(target)
          unless uri.scheme.in?("http", "https") && uri.host.presence
            raise ArgumentError.new("Expected an http or https URL, not #{url.inspect}")
          end
          begin
            HTTP::Client.new(uri) do |client|
              client.connect_timeout = @timeout
              client.read_timeout = @timeout
              response = client.get(uri.request_target, headers: HTTP::Headers{"User-Agent" => @user_agent, "Accept" => "application/json"})
              if response.status.redirection? && (location = response.headers["Location"]?)
                target = uri.resolve(location).to_s
                next
              end
              unless response.success?
                raise Bio::NetworkError.new("JASPAR request failed", url: target, status_code: response.status_code,
                  server_message: response.body.strip.presence.try(&.[0, 200]))
              end
              return response.body
            end
          rescue ex : Bio::NetworkError
            raise ex
          rescue ex
            raise Bio::NetworkError.new("JASPAR transport failed", url: target, cause: ex)
          end
        end
        raise Bio::NetworkError.new("Too many redirects", url: url)
      end
    end

    # One row of a search: enough to choose a matrix, then fetch it with `#matrix`.
    record Summary, matrix_id : String, name : String, collection : String?, base_id : String?, version : String?

    # Matrix IDs look like `MA0004.1` (or `MA0004` for the latest version).
    ID_PATTERN = /\A[A-Z]{2,4}\d{4}(?:\.\d+)?\z/

    getter base_url : String

    def initialize(@fetcher : Fetcher = HTTPFetcher.new, @base_url : String = BASE_URL)
    end

    # The matrix *id*. Raises `ArgumentError` for an id that does not look like a
    # JASPAR matrix ID, `Bio::NetworkError` for transport or HTTP errors, and
    # `Bio::ParseError` for a response that is not a matrix.
    def matrix(id : String) : PFM
      raise ArgumentError.new("Not a JASPAR matrix ID: #{id.inspect}") unless id.matches?(ID_PATTERN)
      JasparREST.parse_matrix(@fetcher.get("#{@base_url}/matrix/#{id}/?format=json"))
    end

    # Searches matrices by *name* (or any text JASPAR's search takes) in
    # a *collection* (`CORE`, `CNE`, ...) and a taxonomic group, up to
    # *limit* results, following the response's `next` links. Raises
    # `ArgumentError` for a *limit* below 1.
    def search(*, name : String? = nil, collection : String? = nil, tax_group : String? = nil, limit : Int32 = 100) : Array(Summary)
      raise ArgumentError.new("limit must be at least 1") if limit < 1
      params = URI::Params.build do |form|
        form.add "search", name if name
        form.add "collection", collection if collection
        form.add "tax_group", tax_group if tax_group
        form.add "page_size", {limit, 100}.min.to_s
        form.add "format", "json"
      end
      results = [] of Summary
      url : String? = "#{@base_url}/matrix/?#{params}"
      while url && results.size < limit
        page = parse_json(@fetcher.get(url))
        rows = page["results"]?.try(&.as_a?) || raise Bio::ParseError.new("Search response has no results list", format: "JASPAR REST")
        rows.each do |row|
          break if results.size >= limit
          results << summary(row)
        end
        url = page["next"]?.try(&.as_s?).presence
      end
      results
    end

    # Reads the JSON of one matrix (as `GET /matrix/MA0004.1/?format=json` returns it).
    def self.parse_matrix(json : String) : PFM
      data = parse_json(json)
      id = data["matrix_id"]?.try(&.as_s?)
      name = data["name"]?.try(&.as_s?) || id || ""
      pfm = data["pfm"]?.try(&.as_h?) || raise Bio::ParseError.new("Response has no pfm", format: "JASPAR REST", entry_id: id)
      rows = {} of Char => Array(Float64)
      pfm.each do |letter, values|
        raise Bio::ParseError.new("Invalid letter #{letter.inspect} in pfm", format: "JASPAR REST", entry_id: id) unless letter.size == 1
        array = values.as_a? || raise Bio::ParseError.new("Row #{letter} is not a list", format: "JASPAR REST", entry_id: id)
        rows[letter[0].upcase] = array.map { |value| value.as_f? || value.as_i64?.try(&.to_f64) || raise Bio::ParseError.new("Row #{letter} holds a non-number", format: "JASPAR REST", entry_id: id) }
      end
      raise Bio::ParseError.new("pfm has no rows", format: "JASPAR REST", entry_id: id) if rows.empty?
      letters = rows.keys
      letters = "ACGT".chars if letters.sort == "ACGT".chars
      attributes = {} of String => Array(String)
      data["collection"]?.try(&.as_s?).try { |value| attributes["collection"] = [value] }
      {"species" => "species", "class" => "class", "family" => "family", "uniprot_ids" => "uniprot_ids"}.each do |key, field|
        values = data[key]?.try(&.as_a?)
        next unless values
        texts = values.compact_map { |item| item.as_s? || item.as_h?.try { |hash| hash["species"]?.try(&.as_s?) } }
        attributes[field] = texts unless texts.empty?
      end
      begin
        PFM.from_letter_rows(letters.map { |letter| rows[letter] }, letters.join, name: name, id: id, attributes: attributes)
      rescue ex : ArgumentError
        raise Bio::ParseError.new(ex.message || "Invalid matrix", format: "JASPAR REST", entry_id: id)
      end
    end

    protected def self.parse_json(text : String) : JSON::Any
      JSON.parse(text)
    rescue ex : JSON::ParseException
      raise Bio::ParseError.new("Malformed JSON: #{ex.message}", format: "JASPAR REST")
    end

    private def parse_json(text : String) : JSON::Any
      JasparREST.parse_json(text)
    end

    private def summary(row : JSON::Any) : Summary
      id = row["matrix_id"]?.try(&.as_s?) || raise Bio::ParseError.new("Search result has no matrix_id", format: "JASPAR REST")
      Summary.new(id, row["name"]?.try(&.as_s?) || id, row["collection"]?.try(&.as_s?), row["base_id"]?.try(&.as_s?),
        row["version"]?.try { |value| value.as_s? || value.as_i64?.try(&.to_s) })
    end
  end
end
