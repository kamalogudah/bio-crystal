require "./gene_model/text"

module Bio
  # HGNC gene nomenclature tables (the "complete set" and custom downloads
  # from genenames.org), read by header name.
  #
  # ```
  # text = "HGNC ID\tApproved symbol\tApproved name\tStatus\tChromosome\tAlias symbols\tPrevious symbols\tNCBI Gene ID\n" \
  #        "HGNC:5\tA1BG\talpha-1-B glycoprotein\tApproved\t19q13.43\tABG|GAB\t\t1\n"
  # table = Bio::HGNC.parse(text)
  # table["A1BG"].hgnc_id            # => "HGNC:5"
  # table.lookup("GAB").first.symbol # => "A1BG"
  # ```
  #
  # ## Format
  #
  # Tab-separated text whose first row is a header. Header names are matched
  # after lower-casing and replacing every run of non-alphanumeric
  # characters with `_`, so both layouts of the download are read:
  #
  # | Field | Accepted headers |
  # | --- | --- |
  # | HGNC ID (required) | `hgnc_id`, `hgnc id` |
  # | Symbol (required) | `symbol`, `approved symbol` |
  # | Name | `name`, `approved name` |
  # | Status | `status` |
  # | Locus group / type | `locus_group`, `locus group`; `locus_type`, `locus type` |
  # | Location | `location`, `chromosome` |
  # | Aliases | `alias_symbol`, `alias symbols`, `synonyms` |
  # | Previous symbols | `prev_symbol`, `previous symbols` |
  # | Previous names | `prev_name`, `previous names` |
  # | NCBI Gene ID | `entrez_id`, `ncbi gene id` |
  # | Ensembl | `ensembl_gene_id`, `ensembl gene id` |
  # | UniProt | `uniprot_ids`, `uniprot ids` |
  # | RefSeq | `refseq_accession`, `refseq accession` |
  # | OMIM | `omim_id`, `omim id` |
  #
  # Every other column is kept in `Record#extra` under its normalized name.
  # List fields are split at `|` (or, in the older layout, at `,` for
  # symbol and ID columns). Surrounding double quotes are removed; no other
  # quoting is interpreted. An HGNC ID is `HGNC:` followed by digits, and a
  # bare number is read as that.
  #
  # ## Malformed input
  #
  # | Input | Strict | Lenient |
  # | --- | --- | --- |
  # | No header, or a header without an HGNC ID or symbol column | raises | raises |
  # | Row with a different column count | raises | skipped |
  # | Empty or malformed HGNC ID; empty symbol | raises | skipped |
  # | Duplicate HGNC ID | raises | the first row is kept |
  #
  # Errors are `Bio::ParseError` (format `"HGNC"`); lenient mode logs to `Log`
  # source `bio.hgnc`.
  module HGNC
    ALIASES = {
      "hgnc_id" => "hgnc_id", "symbol" => "symbol", "approved_symbol" => "symbol",
      "name" => "name", "approved_name" => "name", "status" => "status",
      "locus_group" => "locus_group", "locus_type" => "locus_type",
      "location" => "location", "chromosome" => "location",
      "alias_symbol" => "aliases", "alias_symbols" => "aliases", "synonyms" => "aliases",
      "prev_symbol" => "previous_symbols", "previous_symbols" => "previous_symbols",
      "prev_name" => "previous_names", "previous_names" => "previous_names",
      "entrez_id" => "entrez_id", "ncbi_gene_id" => "entrez_id",
      "ensembl_gene_id" => "ensembl_gene_id",
      "uniprot_ids" => "uniprot_ids",
      "refseq_accession" => "refseq_accessions", "refseq_accessions" => "refseq_accessions",
      "omim_id" => "omim_ids",
    }

    struct Record
      getter hgnc_id : String
      getter symbol : String
      getter name : String?
      getter status : String?
      getter locus_group : String?
      getter locus_type : String?
      getter location : String?
      getter aliases : Array(String)
      getter previous_symbols : Array(String)
      getter previous_names : Array(String)
      getter entrez_id : String?
      getter ensembl_gene_id : String?
      getter uniprot_ids : Array(String)
      getter refseq_accessions : Array(String)
      getter omim_ids : Array(String)
      getter extra : Hash(String, String)
      getter line_number : Int64?

      def initialize(@hgnc_id, @symbol, *, @name = nil, @status = nil, @locus_group = nil, @locus_type = nil,
                     @location = nil, @aliases = [] of String, @previous_symbols = [] of String,
                     @previous_names = [] of String, @entrez_id = nil, @ensembl_gene_id = nil,
                     @uniprot_ids = [] of String, @refseq_accessions = [] of String,
                     @omim_ids = [] of String, @extra = {} of String => String, @line_number = nil)
      end

      def approved? : Bool
        @status.try(&.downcase) == "approved"
      end
    end

    # How a looked-up symbol relates to a record.
    enum Match
      Approved
      Previous
      Alias
    end

    # Records indexed for lookup by symbol, ID, and Entrez ID.
    class Table
      getter records : Array(Record)

      def initialize(@records : Array(Record))
        @by_id = {} of String => Record
        @by_symbol = {} of String => Record
        @by_entrez = {} of String => Record
        @by_previous = {} of String => Array(Record)
        @by_alias = {} of String => Array(Record)
        @records.each do |record|
          @by_id[record.hgnc_id] ||= record
          @by_symbol[record.symbol] ||= record
          record.entrez_id.try { |id| @by_entrez[id] ||= record }
          record.previous_symbols.each { |s| (@by_previous[s] ||= [] of Record) << record }
          record.aliases.each { |s| (@by_alias[s] ||= [] of Record) << record }
        end
      end

      def size : Int32
        @records.size
      end

      # The record with the approved *symbol* (case-sensitive), or `nil`.
      def []?(symbol : String) : Record?
        @by_symbol[symbol]?
      end

      # :ditto:
      #
      # Raises `KeyError`.
      def [](symbol : String) : Record
        self[symbol]? || raise KeyError.new("No approved HGNC symbol #{symbol}")
      end

      def by_id?(hgnc_id : String) : Record?
        @by_id[hgnc_id]?
      end

      def by_entrez?(entrez_id : String | Int) : Record?
        @by_entrez[entrez_id.to_s]?
      end

      # Records for *symbol*, how it matched: the approved symbol alone if
      # there is one; otherwise every record that lists it as a previous
      # symbol, otherwise every one that lists it as an alias. More than one
      # record means the symbol is ambiguous.
      def lookup(symbol : String) : Array(Record)
        match(symbol).map(&.[0])
      end

      # Like `lookup`, with the kind of match.
      def match(symbol : String) : Array({Record, Match})
        if record = @by_symbol[symbol]?
          [{record, Match::Approved}]
        elsif previous = @by_previous[symbol]?
          previous.map { |r| {r, Match::Previous} }
        elsif aliased = @by_alias[symbol]?
          aliased.map { |r| {r, Match::Alias} }
        else
          [] of {Record, Match}
        end
      end
    end

    # Parses a table. Raises `Bio::ParseError` for a missing or unusable
    # header, whatever *lenient*.
    def self.parse(input : String | IO, *, lenient : Bool = false) : Table
      io = input.is_a?(String) ? IO::Memory.new(input) : input
      columns = nil.as(Array(String)?)
      records = [] of Record
      seen = Set(String).new
      GeneModel::Text.each_line(io) do |line, number, offset|
        fields = line.split('\t')
        unless header = columns
          columns = header = fields.map { |name| ALIASES[normalize(name)]? || normalize(name) }
          unless header.includes?("hgnc_id") && header.includes?("symbol")
            raise ParseError.new("Header needs an HGNC ID and a symbol column", format: "HGNC", line_number: number, byte_offset: offset)
          end
          next
        end
        begin
          record = build(header, fields, number, offset)
          if seen.includes?(record.hgnc_id)
            raise ParseError.new("Duplicate HGNC ID #{record.hgnc_id}", format: "HGNC", line_number: number, byte_offset: offset, entry_id: record.hgnc_id)
          end
          seen << record.hgnc_id
          records << record
        rescue error : ParseError
          GeneModel::Text.recover(error, lenient, "bio.hgnc", "skipping the row")
        end
      end
      raise ParseError.new("No header row", format: "HGNC") if columns.nil?
      Table.new(records)
    end

    private def self.normalize(name : String) : String
      name.strip.downcase.gsub(/[^a-z0-9]+/, "_").strip('_')
    end

    private def self.build(header : Array(String), fields : Array(String), number : Int64, offset : Int64) : Record
      unless fields.size == header.size
        raise ParseError.new("Expected #{header.size} columns, found #{fields.size}", format: "HGNC", line_number: number, byte_offset: offset)
      end
      values = {} of String => String
      extra = {} of String => String
      header.each_with_index do |key, i|
        text = fields[i].strip
        text = text[1...-1] if text.size >= 2 && text.starts_with?('"') && text.ends_with?('"')
        next if text.empty?
        (ALIASES.has_value?(key) ? values : extra)[key] = text
      end
      id = values["hgnc_id"]? || ""
      id = "HGNC:#{id}" if id.matches?(/\A\d+\z/)
      unless id.matches?(/\AHGNC:\d+\z/)
        raise ParseError.new("Malformed HGNC ID #{id.inspect}", format: "HGNC", line_number: number, byte_offset: offset)
      end
      symbol = values["symbol"]? || raise ParseError.new("Empty symbol", format: "HGNC", line_number: number, byte_offset: offset, entry_id: id)
      Record.new(id, symbol, name: values["name"]?, status: values["status"]?, locus_group: values["locus_group"]?,
        locus_type: values["locus_type"]?, location: values["location"]?,
        aliases: list(values["aliases"]?, true), previous_symbols: list(values["previous_symbols"]?, true),
        previous_names: list(values["previous_names"]?, false), entrez_id: values["entrez_id"]?,
        ensembl_gene_id: values["ensembl_gene_id"]?, uniprot_ids: list(values["uniprot_ids"]?, true),
        refseq_accessions: list(values["refseq_accessions"]?, true), omim_ids: list(values["omim_ids"]?, true),
        extra: extra, line_number: number)
    end

    private def self.list(text : String?, comma : Bool) : Array(String)
      return [] of String unless text
      parts = text.includes?('|') || !comma ? text.split('|') : text.split(',')
      parts.map(&.strip.strip('"')).reject(&.empty?)
    end
  end
end
