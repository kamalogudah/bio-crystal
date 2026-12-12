require "xml"
require "../errors"

module Bio::NCBI
  # A result set stored on the Entrez history server: the `WebEnv` session and
  # the `query_key` within it, from `REST#esearch(use_history: true)`,
  # `REST#epost`, or `REST#elink_history`. Pass it to `REST#efetch`,
  # `REST#esummary`, or `REST#esearch` instead of an ID list.
  #
  # NCBI expires a session after some hours without use.
  struct History
    # The Entrez database the IDs belong to.
    getter db : String
    getter web_env : String
    getter query_key : Int32
    # How many IDs the set holds, when the response said so.
    getter count : Int64?

    def initialize(@db : String, @web_env : String, @query_key : Int32, @count : Int64? = nil)
    end
  end

  # One page of an ESearch result.
  struct SearchResult
    # How many records match in total, not just on this page.
    getter count : Int64
    getter retstart : Int64
    getter retmax : Int64
    # The IDs on this page, in NCBI's order.
    getter ids : Array(String)
    # The query as Entrez understood it, with field tags and MeSH mapping.
    getter query_translation : String?
    # The stored result set, with `use_history: true`.
    getter history : History?
    # Terms and fields that matched nothing (`PhraseNotFound`, `FieldNotFound`).
    getter not_found : Array(String)
    # Notes such as ignored phrases and "No items found."
    getter warnings : Array(String)

    def initialize(@count, @retstart, @retmax, @ids, @query_translation = nil, @history = nil,
                   @not_found = [] of String, @warnings = [] of String)
    end

    # :nodoc:
    def self.from_xml(root : XML::Node, db : String) : self
      count = XMLParse.int64(root, "Count")
      history = XMLParse.text?(root, "WebEnv").try do |web_env|
        History.new(db, web_env, XMLParse.int32(root, "QueryKey"), count)
      end
      new(count, XMLParse.int64?(root, "RetStart") || 0_i64, XMLParse.int64?(root, "RetMax") || 0_i64,
        XMLParse.list(root, "IdList", "Id"), XMLParse.text?(root, "QueryTranslation"), history,
        XMLParse.child?(root, "ErrorList").try { |list| XMLParse.texts(list) } || [] of String,
        XMLParse.child?(root, "WarningList").try { |list| XMLParse.texts(list) } || [] of String)
    end
  end

  # What EInfo says about one database.
  struct DbInfo
    # A searchable field, such as `TITL` (`[Title]`).
    struct Field
      getter name : String
      getter full_name : String
      getter description : String
      getter term_count : Int64?
      getter? date : Bool
      getter? numerical : Bool
      getter? single_token : Bool
      getter? hierarchy : Bool
      getter? hidden : Bool

      def initialize(@name, @full_name, @description, @term_count, @date, @numerical, @single_token,
                     @hierarchy, @hidden)
      end
    end

    # A link to another database, usable as `REST#elink(linkname:)`.
    struct Link
      getter name : String
      getter menu : String
      getter description : String
      getter db_to : String

      def initialize(@name, @menu, @description, @db_to)
      end
    end

    getter name : String
    getter menu_name : String?
    getter description : String?
    getter db_build : String?
    getter count : Int64?
    # As NCBI writes it, for example `"2026/10/08 23:37"`.
    getter last_update : String?
    getter fields : Array(Field)
    getter links : Array(Link)

    def initialize(@name, @menu_name, @description, @db_build, @count, @last_update, @fields, @links)
    end

    # :nodoc:
    def self.from_xml(root : XML::Node) : self
      info = XMLParse.child(root, "DbInfo")
      flag = ->(node : XML::Node, name : String) { XMLParse.text?(node, name) == "Y" }
      fields = XMLParse.children(XMLParse.child?(info, "FieldList"), "Field").map do |field|
        Field.new(XMLParse.text(field, "Name"), XMLParse.text?(field, "FullName") || "",
          XMLParse.text?(field, "Description") || "", XMLParse.int64?(field, "TermCount"),
          flag.call(field, "IsDate"), flag.call(field, "IsNumerical"), flag.call(field, "SingleToken"),
          flag.call(field, "Hierarchy"), flag.call(field, "IsHidden"))
      end
      links = XMLParse.children(XMLParse.child?(info, "LinkList"), "Link").map do |link|
        Link.new(XMLParse.text(link, "Name"), XMLParse.text?(link, "Menu") || "",
          XMLParse.text?(link, "Description") || "", XMLParse.text(link, "DbTo"))
      end
      new(XMLParse.text(info, "DbName"), XMLParse.text?(info, "MenuName"), XMLParse.text?(info, "Description"),
        XMLParse.text?(info, "DbBuild"), XMLParse.int64?(info, "Count"), XMLParse.text?(info, "LastUpdate"),
        fields, links)
    end
  end

  # One ESummary document summary (version 1.0 XML, `DocSum`): the record's
  # ID and its named, typed items in NCBI's order.
  #
  # ```
  # summary["Title"].value                   # => "BioRuby: bioinformatics software ..."
  # summary["AuthorList"].items.map(&.value) # => ["Goto N", "Prins P", ...]
  # summary["ArticleIds"]["doi"].value       # => "10.1093/bioinformatics/btq475"
  # ```
  struct DocSum
    # A summary item. `type` is NCBI's (`String`, `Integer`, `Date`, `List`,
    # `Structure`, ...); lists and structures hold `items` and no `value`.
    struct Item
      getter name : String
      getter type : String
      getter value : String?
      getter items : Array(Item)

      def initialize(@name, @type, @value = nil, @items = [] of Item)
      end

      # The first sub-item called *name*.
      def [](name : String) : Item
        self[name]? || raise KeyError.new("No item #{name.inspect} in #{@name}")
      end

      # The first sub-item called *name*, or `nil`.
      def []?(name : String) : Item?
        @items.find(&.name.==(name))
      end

      # :nodoc:
      def self.from_xml(node : XML::Node) : self
        name = node["Name"]? || ""
        type = node["Type"]? || ""
        children = XMLParse.children(node, "Item").map { |child| from_xml(child) }
        if children.empty? && !type.in?("List", "Structure")
          new(name, type, node.content)
        else
          new(name, type, nil, children)
        end
      end
    end

    getter id : String
    getter items : Array(Item)

    def initialize(@id, @items)
    end

    # The first item called *name*.
    def [](name : String) : Item
      self[name]? || raise KeyError.new("No item #{name.inspect} in the summary of #{@id}")
    end

    # The first item called *name*, or `nil`.
    def []?(name : String) : Item?
      @items.find(&.name.==(name))
    end

    # :nodoc:
    def self.from_xml(node : XML::Node) : self
      new(XMLParse.text(node, "Id"), XMLParse.children(node, "Item").map { |item| Item.from_xml(item) })
    end
  end

  # The links ELink found for one set of source IDs.
  struct LinkSet
    # The IDs linked by one link name.
    struct LinkSetDb
      getter db_to : String
      getter link_name : String
      getter ids : Array(String)

      def initialize(@db_to, @link_name, @ids)
      end
    end

    # The links of one link name, stored on the history server
    # (`REST#elink_history`).
    struct LinkHistory
      getter db_to : String
      getter link_name : String
      getter history : History

      def initialize(@db_to, @link_name, @history)
      end
    end

    getter db_from : String
    # The source IDs.
    getter ids : Array(String)
    getter links : Array(LinkSetDb)
    getter histories : Array(LinkHistory)

    def initialize(@db_from, @ids, @links = [] of LinkSetDb, @histories = [] of LinkHistory)
    end

    # The linked IDs of *link_name*, empty if there are none.
    def ids_for(link_name : String) : Array(String)
      @links.find(&.link_name.==(link_name)).try(&.ids) || [] of String
    end

    # :nodoc:
    def self.from_xml(node : XML::Node) : self
      links = XMLParse.children(node, "LinkSetDb").map do |db|
        ids = XMLParse.children(db, "Link").map { |link| XMLParse.text(link, "Id") }
        LinkSetDb.new(XMLParse.text(db, "DbTo"), XMLParse.text?(db, "LinkName") || "", ids)
      end
      histories = XMLParse.text?(node, "WebEnv").try do |web_env|
        XMLParse.children(node, "LinkSetDbHistory").map do |db|
          db_to = XMLParse.text(db, "DbTo")
          LinkHistory.new(db_to, XMLParse.text?(db, "LinkName") || "",
            History.new(db_to, web_env, XMLParse.int32(db, "QueryKey")))
        end
      end || [] of LinkHistory
      new(XMLParse.text(node, "DbFrom"), XMLParse.list(node, "IdList", "Id"), links, histories)
    end
  end

  # Input citation passed to `Bio::NCBI::REST#ecitmatch`.
  struct CitationQuery
    getter journal : String
    getter year : String
    getter volume : String
    getter first_page : String
    getter author_name : String
    getter key : String

    def initialize(@journal : String = "", @year : String = "", @volume : String = "",
                   @first_page : String = "", @author_name : String = "", @key : String = "")
      if [@journal, @year, @volume, @first_page, @author_name, @key].any? { |part| part.includes?('|') || part.includes?('\r') || part.includes?('\n') }
        raise ArgumentError.new("Citation fields must not contain '|', CR, or LF")
      end
    end

    # Formats this query as NCBI's pipe-delimited `bdata` line:
    # `journal|year|volume|first_page|author_name|key|`.
    def to_bdata : String
      "#{@journal}|#{@year}|#{@volume}|#{@first_page}|#{@author_name}|#{@key}|"
    end
  end

  # One line of an `ecitmatch.cgi` response.
  struct CitationMatch
    enum Status
      Matched
      NotFound
      Ambiguous
      Invalid
    end

    getter journal : String
    getter year : String
    getter volume : String
    getter first_page : String
    getter author_name : String
    getter key : String
    # PubMed ID when matched, or `nil` otherwise.
    getter pmid : String?
    # Raw trailing token returned by NCBI (e.g. `"2014248"`, `"NOT_FOUND"`,
    # `"AMBIGUOUS"`).
    getter raw_result : String
    getter status : Status

    def initialize(@journal : String, @year : String, @volume : String, @first_page : String,
                   @author_name : String, @key : String, @pmid : String?, @raw_result : String,
                   @status : Status)
    end

    def matched? : Bool
      @status.matched?
    end

    # Parses an `ecitmatch.cgi` plain-text response into typed `CitationMatch`
    # entries. Raises `Bio::ParseError` on malformed lines.
    def self.parse(body : String) : Array(self)
      results = [] of self
      body.each_line.with_index(1_i64) do |raw_line, line_no|
        line = raw_line.chomp('\r')
        next if line.strip.empty?
        parts = line.split('|')
        unless parts.size == 7
          raise ParseError.new("Expected 7 pipe-separated fields in ecitmatch line, found #{parts.size}",
            format: "NCBI ECitMatch", line_number: line_no)
        end
        result_tok = parts[6].strip
        pmid : String? = nil
        status = case result_tok
                 when /\A\d+\z/
                   pmid = result_tok
                   Status::Matched
                 when "NOT_FOUND"
                   Status::NotFound
                 when /\AAMBIGUOUS/i
                   Status::Ambiguous
                 else
                   Status::Invalid
                 end
        results << new(parts[0], parts[1], parts[2], parts[3], parts[4], parts[5], pmid, result_tok, status)
      end
      results
    end
  end

  # Result of an Entrez global query (`egquery` / `gquery`), giving hit counts
  # across all Entrez databases for a single search term.
  struct GlobalQueryResult
    struct Item
      getter db_name : String
      getter menu_name : String
      getter count : Int64
      getter status : String

      def initialize(@db_name : String, @menu_name : String, @count : Int64, @status : String)
      end

      def ok? : Bool
        @status == "Ok"
      end
    end

    getter term : String
    getter items : Array(Item)

    def initialize(@term : String, @items : Array(Item))
    end

    def [](db_name : String) : Item
      self[db_name]? || raise KeyError.new("No database #{db_name.inspect} in global query result")
    end

    def []?(db_name : String) : Item?
      @items.find(&.db_name.==(db_name))
    end

    # Parses an `egquery` XML document string.
    def self.parse(body : String) : self
      from_xml(XMLParse.document(body, "egquery"))
    end

    # :nodoc:
    def self.from_xml(root : XML::Node) : self
      term = XMLParse.text(root, "Term")
      container = XMLParse.child(root, "eGQueryResult")
      items = XMLParse.children(container, "ResultItem").map do |node|
        Item.new(
          XMLParse.text(node, "DbName"),
          XMLParse.text?(node, "MenuName") || "",
          XMLParse.int64?(node, "Count") || 0_i64,
          XMLParse.text?(node, "Status") || ""
        )
      end
      new(term, items)
    end
  end

  # Result of an Entrez spelling check (`espell.fcgi`).
  struct SpellResult
    # One token of `<SpelledQuery>`, either original text or a replacement.
    struct Part
      getter text : String
      getter? replaced : Bool

      def initialize(@text : String, @replaced : Bool)
      end
    end

    getter database : String
    getter query : String
    getter corrected_query : String
    getter parts : Array(Part)

    def initialize(@database : String, @query : String, @corrected_query : String, @parts : Array(Part))
    end

    def corrected? : Bool
      !@corrected_query.empty? && @corrected_query != @query
    end

    # Parses an `espell` XML document string.
    def self.parse(body : String) : self
      from_xml(XMLParse.document(body, "espell"))
    end

    # :nodoc:
    def self.from_xml(root : XML::Node) : self
      database = XMLParse.text(root, "Database")
      query = XMLParse.text(root, "Query")
      corrected = XMLParse.text?(root, "CorrectedQuery") || ""
      parts = [] of Part
      if spelled = XMLParse.child?(root, "SpelledQuery")
        spelled.children.each do |child|
          next unless child.element?
          case child.name
          when "Original"
            text = child.content
            parts << Part.new(text, false) unless text.empty?
          when "Replaced"
            text = child.content
            parts << Part.new(text, true) unless text.empty?
          end
        end
      end
      new(database, query, corrected, parts)
    end
  end

  # :nodoc:
  #
  # Element lookups for the E-utilities XML parsers. Missing required
  # elements and bad numbers raise `Bio::ParseError` with `FORMAT`; the
  # caller adds the utility name.
  module XMLParse
    FORMAT = "E-utilities XML"

    def self.document(body : String, utility : String) : XML::Node
      doc = XML.parse(body, XML::ParserOptions::NONET | XML::ParserOptions::NOERROR | XML::ParserOptions::NOWARNING)
      doc.root || raise ParseError.new("Empty #{utility} response", format: FORMAT)
    rescue ex : XML::Error
      raise ParseError.new("Malformed #{utility} response: #{ex.message}", format: FORMAT)
    end

    def self.children(node : XML::Node?, name : String) : Array(XML::Node)
      return [] of XML::Node unless node
      node.children.select { |child| child.element? && child.name == name }
    end

    def self.child?(node : XML::Node, name : String) : XML::Node?
      node.children.find { |child| child.element? && child.name == name }
    end

    def self.child(node : XML::Node, name : String) : XML::Node
      child?(node, name) || raise ParseError.new("Missing <#{name}> in <#{node.name}>", format: FORMAT)
    end

    def self.text?(node : XML::Node, name : String) : String?
      child?(node, name).try(&.content.strip)
    end

    def self.text(node : XML::Node, name : String) : String
      child(node, name).content.strip
    end

    def self.int64?(node : XML::Node, name : String) : Int64?
      text = text?(node, name)
      return if text.nil? || text.empty?
      text.to_i64? || raise ParseError.new("Expected an integer in <#{name}>, found #{text.inspect}", format: FORMAT)
    end

    def self.int64(node : XML::Node, name : String) : Int64
      int64?(node, name) || raise ParseError.new("Missing <#{name}> in <#{node.name}>", format: FORMAT)
    end

    def self.int32(node : XML::Node, name : String) : Int32
      value = text(node, name)
      value.to_i32? || raise ParseError.new("Expected an integer in <#{name}>, found #{value.inspect}", format: FORMAT)
    end

    # The text of each *item* element in the *list* child of *node*.
    def self.list(node : XML::Node, list : String, item : String) : Array(String)
      children(child?(node, list), item).map(&.content.strip)
    end

    # The text of every element child of *node*.
    def self.texts(node : XML::Node) : Array(String)
      node.children.select(&.element?).map(&.content.strip)
    end
  end
end
