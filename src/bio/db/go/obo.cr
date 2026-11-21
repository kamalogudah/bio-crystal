require "../../errors"

module Bio::GO
  # Ontologies in OBO flat-file format 1.2 and 1.4, as GO and most OBO
  # Foundry ontologies publish them (`go.obo`, `go-basic.obo`).
  #
  # ```
  # obo = Bio::GO::OBO.parse(File.read("go-basic.obo"))
  # obo.header.format_version # => "1.2"
  # term = obo["GO:0005739"].not_nil!
  # term.name                 # => "mitochondrion"
  # term.namespace            # => "cellular_component"
  # term.is_a                 # => ["GO:0043231"]
  # term.relationships        # => [{"part_of", "GO:0005737"}]
  # term.synonyms.first.scope # => "EXACT"
  #
  # Bio::GO::OBO::Reader.open("go.obo") do |reader|
  #   reader.each { |stanza| puts stanza.id if stanza.term? && !stanza.obsolete? }
  # end
  # ```
  #
  # A file is a header of `tag: value` lines, then stanzas, each starting
  # with a `[Term]`, `[Typedef]`, or `[Instance]` line. `Reader` reads the
  # header when it is created and then yields one `Stanza` at a time, so a
  # large ontology is read in bounded memory; `.parse` collects them all.
  #
  # Values are stored as written, without the trailing `! comment` and
  # `{qualifier=...}` modifiers that apply to them. Accessors unescape them
  # (`\n`, `\t`, `\W`, and a backslash before any other character) and split
  # quoted text from cross-reference lists in `def` and `synonym`. Blank
  # lines and lines starting with `!` are skipped.
  #
  # A line that is not `tag: value`, a stanza line without its closing `]`,
  # a quoted string without its closing quote, and a cross-reference list
  # without its closing `]` raise `Bio::ParseError` with format `OBO`, the
  # line number, and the stanza's ID once read.
  #
  # BioRuby has no OBO reader; this one follows the OBO 1.4 syntax
  # specification (<https://owlcollab.github.io/oboformat/doc/obo-syntax.html>).
  module OBO
    # Name used for `Bio::ParseError#format`.
    FORMAT_NAME = "OBO"

    # One `tag: value` line: the value as written, without its comment and
    # trailing modifiers, which are kept separately.
    record TagValue, tag : String, value : String, qualifiers : String? = nil, comment : String? = nil,
      line_number : Int64? = nil do
      # The value with escapes resolved.
      def text : String
        OBO.unescape(value)
      end
    end

    # A synonym: its text, scope (`EXACT`, `BROAD`, `NARROW`, or `RELATED`),
    # optional synonym type, and cross-references.
    record Synonym, text : String, scope : String, type : String? = nil, xrefs : Array(String) = [] of String

    # Tag-value lists shared by the header and stanzas.
    module TagValues
      # Every line, in order.
      abstract def tag_values : Array(TagValue)

      # Every value of *tag*, unescaped, in order.
      def values(tag : String) : Array(String)
        tag_values.compact_map { |pair| pair.text if pair.tag == tag }
      end

      # The first value of *tag*, unescaped, or `nil`.
      def value(tag : String) : String?
        tag_values.find(&.tag.==(tag)).try(&.text)
      end

      # The tags present, once each, in order of first appearance.
      def tags : Array(String)
        tag_values.map(&.tag).uniq!
      end
    end

    # The lines before the first stanza.
    class Header
      include TagValues

      getter tag_values : Array(TagValue)

      def initialize(@tag_values = [] of TagValue)
      end

      def format_version : String?
        value("format-version")
      end

      def data_version : String?
        value("data-version")
      end

      # The ontology's ID, such as `"go"`.
      def ontology : String?
        value("ontology")
      end

      def default_namespace : String?
        value("default-namespace")
      end

      # Every `subsetdef` as `{id, description}`.
      def subsetdefs : Array({String, String?})
        tag_values.select(&.tag.==("subsetdef")).map do |pair|
          id, _, rest = pair.value.partition(/\s+/)
          {OBO.unescape(id), OBO.quoted(rest, pair)[0]}
        end
      end
    end

    # One `[Term]`, `[Typedef]`, or `[Instance]` stanza.
    class Stanza
      include TagValues

      # The word in brackets: `"Term"`, `"Typedef"`, or `"Instance"`.
      getter type : String
      getter tag_values : Array(TagValue)
      # The line of the `[...]` line.
      getter line_number : Int64?

      def initialize(@type : String, @tag_values = [] of TagValue, @line_number : Int64? = nil)
      end

      def term? : Bool
        @type == "Term"
      end

      def typedef? : Bool
        @type == "Typedef"
      end

      def id : String?
        value("id")
      end

      def name : String?
        value("name")
      end

      def namespace : String?
        value("namespace")
      end

      # The quoted text of `def`.
      def definition : String?
        tag_value("def").try { |pair| OBO.quoted(pair.value, pair)[0] }
      end

      # The cross-references after the quoted text of `def`.
      def definition_xrefs : Array(String)
        tag_value("def").try { |pair| OBO.quoted(pair.value, pair)[1] } || [] of String
      end

      def comment : String?
        value("comment")
      end

      def alt_ids : Array(String)
        values("alt_id")
      end

      def subsets : Array(String)
        values("subset")
      end

      # Cross-references, each without its quoted description.
      def xrefs : Array(String)
        tag_values.compact_map { |pair| OBO.unescape(pair.value.split(/\s+"/, 2).first) if pair.tag == "xref" }
      end

      # Parent IDs from `is_a`.
      def is_a : Array(String) # ameba:disable Naming/PredicateName (named after the OBO tag)
        values("is_a").map { |text| text.split.first? || text }
      end

      # `relationship` lines as `{relation, target}`, such as
      # `{"part_of", "GO:0005737"}`.
      def relationships : Array({String, String})
        values("relationship").compact_map do |text|
          relation, target = text.split + [""]
          {relation, target} unless relation.empty? || target.empty?
        end
      end

      # `intersection_of` lines as `{relation, target}`, with a `nil`
      # relation for a plain class (genus).
      def intersection_of : Array({String?, String})
        values("intersection_of").compact_map do |text|
          words = text.split
          case words.size
          when 0 then nil
          when 1 then {nil, words[0]}
          else        {words[0], words[1]}
          end
        end
      end

      def synonyms : Array(Synonym)
        tag_values.select(&.tag.==("synonym")).map do |pair|
          text, xrefs, rest = OBO.quoted(pair.value, pair)
          words = rest.split
          Synonym.new(text || "", words[0]? || "RELATED", words[1]?, xrefs)
        end
      end

      def obsolete? : Bool
        value("is_obsolete") == "true"
      end

      def replaced_by : Array(String)
        values("replaced_by")
      end

      def consider : Array(String)
        values("consider")
      end

      private def tag_value(tag : String) : TagValue?
        tag_values.find(&.tag.==(tag))
      end
    end

    # A whole ontology: its header and stanzas.
    class Document
      getter header : Header
      getter stanzas : Array(Stanza)

      def initialize(@header : Header, @stanzas : Array(Stanza))
        @by_id = {} of String => Stanza
        @stanzas.each do |stanza|
          id = stanza.id || next
          @by_id[id] ||= stanza
          stanza.alt_ids.each { |alt| @by_id[alt] ||= stanza }
        end
      end

      # The stanza with *id* or with *id* as an `alt_id`, or `nil`.
      def [](id : String) : Stanza?
        @by_id[id]?
      end

      def terms : Array(Stanza)
        @stanzas.select(&.term?)
      end

      def typedefs : Array(Stanza)
        @stanzas.select(&.typedef?)
      end
    end

    # Parses a whole OBO file.
    def self.parse(input : String | IO) : Document
      reader = Reader.new(input.is_a?(String) ? IO::Memory.new(input) : input)
      stanzas = reader.to_a
      Document.new(reader.header, stanzas)
    end

    # Reads an OBO file one stanza at a time.
    class Reader
      include Iterator(Stanza)

      getter header : Header

      @line_number = 0_i64
      # The `[...]` line read ahead of its stanza.
      @pending : {String, Int64}? = nil

      # Reads the header from *io*.
      def initialize(@io : IO)
        @header = Header.new(read_tag_values(nil))
      end

      # Opens the file at *path*, yields a reader over it, and closes it.
      def self.open(path : Path | String, & : self -> T) : T forall T
        File.open(path) { |file| yield new(file) }
      end

      def next : Stanza | Iterator::Stop
        type, line = @pending || return stop
        @pending = nil
        Stanza.new(type, read_tag_values(nil, line), line)
      end

      # Reads lines up to the next stanza line (kept in `@pending`) or the end.
      private def read_tag_values(id : String?, stanza_line : Int64? = nil) : Array(TagValue)
        values = [] of TagValue
        while line = @io.gets(chomp: true)
          @line_number += 1
          line = line.rchop('\r').lstrip
          next if line.empty? || line.starts_with?('!')
          if line.starts_with?('[')
            close = line.index(']') || raise error("Stanza line without a closing ]", id)
            @pending = {line[1...close].strip, @line_number}
            return values
          end
          tag, colon, rest = line.partition(':')
          raise error("Expected \"tag: value\"", id) if colon.empty? || tag.blank?
          tag_value = OBO.split_value(tag.strip, rest.strip, @line_number, id)
          id ||= tag_value.text if tag_value.tag == "id"
          values << tag_value
        end
        values
      end

      private def error(message : String, id : String?) : ParseError
        ParseError.new(message, format: FORMAT_NAME, line_number: @line_number, entry_id: id)
      end
    end

    # :nodoc:
    #
    # Splits *raw* into the value, its trailing `{...}` modifiers, and its
    # `! comment`, honouring escapes and quoted strings.
    def self.split_value(tag : String, raw : String, line_number : Int64?, id : String?) : TagValue
      comment_at, unclosed = comment_index(raw)
      if unclosed
        raise ParseError.new("Quoted string without its closing quote", format: FORMAT_NAME,
          line_number: line_number, entry_id: id)
      end
      value = comment_at ? raw[0, comment_at].rstrip : raw
      comment = comment_at.try { |start| raw[start + 1..].strip }
      qualifiers = nil
      if value.ends_with?('}') && !value.ends_with?("\\}") && (open = trailing_brace(value))
        qualifiers = value[open + 1...-1].strip
        value = value[0, open].rstrip
      end
      TagValue.new(tag, value, qualifiers, comment, line_number)
    end

    # Where the `! comment` of *raw* starts (an unescaped `!` outside quotes,
    # at the start or after whitespace), and whether a quote is left open.
    private def self.comment_index(raw : String) : {Int32?, Bool}
      quoted = false
      escaped = false
      raw.each_char_with_index do |char, index|
        if escaped
          escaped = false
        elsif char == '\\'
          escaped = true
        elsif char == '"'
          quoted = !quoted
        elsif char == '!' && !quoted && (index == 0 || raw[index - 1].ascii_whitespace?)
          return {index, false}
        end
      end
      {nil, quoted}
    end

    # The index of the `{` that opens the modifiers ending *value*, if it is
    # outside quotes and preceded by whitespace.
    private def self.trailing_brace(value : String) : Int32?
      quoted = false
      escaped = false
      open = nil
      value.each_char_with_index do |char, index|
        if escaped
          escaped = false
        elsif char == '\\'
          escaped = true
        elsif char == '"'
          quoted = !quoted
        elsif char == '{' && !quoted && index > 0 && value[index - 1].ascii_whitespace?
          open = index
        end
      end
      open
    end

    # :nodoc:
    #
    # A value of the form `"quoted text" [xref, xref] rest`: the unescaped
    # text (or `nil` if the value does not start with a quote), the
    # cross-references, and the text between the quote and the list.
    def self.quoted(value : String, tag_value : TagValue? = nil) : {String?, Array(String), String}
      return {nil, [] of String, value} unless value.starts_with?('"')
      reader = Char::Reader.new(value)
      reader.next_char
      closed = false
      text = String.build do |io|
        while reader.has_next?
          char = reader.current_char
          if char == '"'
            closed = true
            break
          elsif char == '\\'
            reader.next_char
            io << escape_char(reader.current_char) if reader.has_next?
          else
            io << char
          end
          reader.next_char
        end
      end
      raise quote_error("Quoted string without its closing quote", tag_value) unless closed
      rest = value.byte_slice(reader.pos + 1).strip
      xrefs = [] of String
      if open = rest.index('[')
        close = rest.rindex(']') || raise quote_error("Cross-reference list without its closing ]", tag_value)
        xrefs = split_xrefs(rest[open + 1...close])
        rest = (rest[0, open] + rest[close + 1..]).strip
      end
      {text, xrefs, rest}
    end

    private def self.quote_error(message : String, tag_value : TagValue?) : ParseError
      ParseError.new("#{message} in #{tag_value.try(&.tag) || "value"}", format: FORMAT_NAME,
        line_number: tag_value.try(&.line_number))
    end

    # Splits a cross-reference list at commas that are not escaped or quoted.
    private def self.split_xrefs(list : String) : Array(String)
      items = [] of String
      current = String::Builder.new
      quoted = false
      escaped = false
      list.each_char do |char|
        if escaped
          current << char
          escaped = false
        elsif char == '\\'
          current << char
          escaped = true
        elsif char == '"'
          current << char
          quoted = !quoted
        elsif char == ',' && !quoted
          items << current.to_s
          current = String::Builder.new
        else
          current << char
        end
      end
      items << current.to_s
      items.map { |item| unescape(item.split(/\s+"/, 2).first.strip) }.reject(&.empty?)
    end

    # Resolves OBO escapes: `\n` newline, `\t` tab, `\W` space, and a
    # backslash before any other character gives that character.
    def self.unescape(text : String) : String
      return text unless text.includes?('\\')
      String.build do |io|
        escaped = false
        text.each_char do |char|
          if escaped
            io << escape_char(char)
            escaped = false
          elsif char == '\\'
            escaped = true
          else
            io << char
          end
        end
        io << '\\' if escaped
      end
    end

    private def self.escape_char(char : Char) : Char
      case char
      when 'n' then '\n'
      when 't' then '\t'
      when 'W' then ' '
      else          char
      end
    end
  end
end
