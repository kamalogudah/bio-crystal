require "xml"
require "../errors"

module Bio::NCBI
  # Unified schema model compiled from either an XML DTD (`DTD.parse`) or an
  # XML Schema / XSD (`XSD.parse`), used by `EntrezXML` to map Entrez XML
  # elements into typed scalar, list, or dictionary values and optionally
  # validate structure without making implicit network requests.
  class Schema
    # How an element's children are modeled.
    enum Kind
      # `EMPTY` or empty complex type.
      Empty
      # `#PCDATA` or simple/scalar text content.
      Text
      # Named child elements (dictionary / struct).
      Dictionary
      # Homogeneous or repeatable sequence of child elements (list).
      List
      # Mixed text and child elements.
      Mixed
      # Unconstrained (`ANY`).
      Any
    end

    # Declaration for one child particle within a parent element.
    struct ChildSpec
      getter name : String
      getter min_occurs : Int32
      # `nil` means unbounded (`*` / `+` / `maxOccurs="unbounded"`).
      getter max_occurs : Int32?

      def initialize(@name : String, @min_occurs : Int32 = 1, @max_occurs : Int32? = 1)
      end

      def repeatable? : Bool
        max = @max_occurs
        max.nil? || max > 1
      end

      def required? : Bool
        @min_occurs > 0
      end
    end

    # Declaration for one attribute of an element.
    struct AttributeSpec
      getter name : String
      getter type : String
      getter? required : Bool
      getter default_value : String?
      getter allowed_values : Array(String)?

      def initialize(@name : String, @type : String = "CDATA", @required : Bool = false,
                     @default_value : String? = nil, @allowed_values : Array(String)? = nil)
      end
    end

    # Element definition in a DTD or XSD schema.
    struct ElementSpec
      getter name : String
      getter kind : Kind
      getter children : Hash(String, ChildSpec)
      getter child_order : Array(String)
      getter attributes : Hash(String, AttributeSpec)
      getter? choice : Bool

      def initialize(@name : String, @kind : Kind, @children : Hash(String, ChildSpec) = {} of String => ChildSpec,
                     @child_order : Array(String) = [] of String,
                     @attributes : Hash(String, AttributeSpec) = {} of String => AttributeSpec,
                     @choice : Bool = false)
      end

      def list? : Bool
        @kind.list?
      end

      def repeatable_child?(child_name : String) : Bool
        @children[child_name]?.try(&.repeatable?) || false
      end
    end

    getter name : String
    getter source_format : String
    getter elements : Hash(String, ElementSpec)
    getter root_elements : Array(String)

    def initialize(@name : String, @source_format : String, @elements : Hash(String, ElementSpec),
                   @root_elements : Array(String) = [] of String)
    end

    def [](element_name : String) : ElementSpec?
      @elements[element_name]?
    end

    def has_element?(element_name : String) : Bool
      @elements.has_key?(element_name)
    end
  end

  # Parses XML Document Type Definitions (DTDs) such as NCBI's `eSpell.dtd`,
  # `egquery.dtd`, `esearch.dtd`, and `pubmed_*.dtd` into a `Schema`.
  module DTD
    FORMAT = "DTD"

    # Parses DTD source text into a `Schema`. Supports `<!ELEMENT>`,
    # `<!ATTLIST>`, parameter entities (`<!ENTITY % name "...">`), and XML
    # comments. Raises `Bio::ParseError` on malformed declarations.
    def self.parse(text : String, *, name : String = "anonymous.dtd") : Schema
      cleaned = strip_comments(text)
      entities = extract_parameter_entities(cleaned)
      expanded = expand_parameter_entities(cleaned, entities)

      elements = {} of String => Schema::ElementSpec
      attributes_by_elem = Hash(String, Hash(String, Schema::AttributeSpec)).new do |hash, key|
        hash[key] = {} of String => Schema::AttributeSpec
      end

      scan_declarations(expanded) do |decl_kind, body|
        case decl_kind
        when "ELEMENT"
          spec = parse_element_decl(body)
          elements[spec.name] = spec
        when "ATTLIST"
          elem_name, attrs = parse_attlist_decl(body)
          attrs.each { |attr| attributes_by_elem[elem_name][attr.name] = attr }
        when "ENTITY", "NOTATION"
          # Already handled or ignored for structural typing.
        else
          raise ParseError.new("Unsupported DTD declaration <!#{decl_kind} ...>", format: FORMAT)
        end
      end

      if elements.empty?
        raise ParseError.new("DTD contains no <!ELEMENT> declarations", format: FORMAT)
      end

      merged = {} of String => Schema::ElementSpec
      elements.each do |elem_name, spec|
        attrs = attributes_by_elem[elem_name]? || {} of String => Schema::AttributeSpec
        merged[elem_name] = Schema::ElementSpec.new(
          spec.name, spec.kind, spec.children, spec.child_order, attrs, spec.choice?
        )
      end

      # Roots are elements not referenced as children of another element.
      referenced = Set(String).new
      merged.each_value do |spec|
        spec.children.each_key { |child| referenced << child }
      end
      roots = merged.keys.reject { |elem| referenced.includes?(elem) }
      Schema.new(name, "DTD", merged, roots)
    end

    private def self.strip_comments(text : String) : String
      text.gsub(/<!--.*?-->/m, " ")
    end

    private def self.extract_parameter_entities(text : String) : Hash(String, String)
      entities = {} of String => String
      text.scan(/<!ENTITY\s+%\s+([A-Za-z_][A-Za-z0-9._:-]*)\s+(?:"([^"]*)"|'([^']*)')\s*>/m) do |match|
        entities[match[1]] = match[2]? || match[3]? || ""
      end
      entities
    end

    private def self.expand_parameter_entities(text : String, entities : Hash(String, String)) : String
      return text if entities.empty?
      result = text
      5.times do
        changed = false
        result = result.gsub(/%([A-Za-z_][A-Za-z0-9._:-]*);/) do |full|
          key = $1
          if val = entities[key]?
            changed = true
            val
          else
            full
          end
        end
        break unless changed
      end
      result
    end

    private def self.scan_declarations(text : String, & : String, String ->) : Nil
      idx = 0
      len = text.bytesize
      while idx < len
        start = text.index("<!", idx)
        break unless start
        if text[start, 2] == "<!"
          finish = find_decl_end(text, start + 2)
          raise ParseError.new("Unterminated DTD declaration", format: FORMAT) unless finish
          inner = text[start + 2...finish].strip
          match = inner.match(/\A([A-Z]+)\s+(.*)\z/m)
          unless match
            raise ParseError.new("Malformed DTD declaration: <!#{inner}>", format: FORMAT)
          end
          yield match[1], match[2].strip
          idx = finish + 1
        else
          idx = start + 1
        end
      end
    end

    private def self.find_decl_end(text : String, start : Int32) : Int32?
      in_quote : Char? = nil
      i = start
      while i < text.size
        ch = text[i]
        if in_quote
          in_quote = nil if ch == in_quote
        else
          if ch == '"' || ch == '\''
            in_quote = ch
          elsif ch == '>'
            return i
          end
        end
        i += 1
      end
      nil
    end

    private def self.parse_element_decl(body : String) : Schema::ElementSpec
      match = body.match(/\A([A-Za-z_][A-Za-z0-9._:-]*)\s+(.*)\z/m)
      unless match
        raise ParseError.new("Malformed <!ELEMENT #{body}>", format: FORMAT)
      end
      elem_name = match[1]
      model = match[2].strip

      case model
      when "EMPTY"
        return Schema::ElementSpec.new(elem_name, Schema::Kind::Empty)
      when "ANY"
        return Schema::ElementSpec.new(elem_name, Schema::Kind::Any)
      end

      unless model.starts_with?('(')
        raise ParseError.new("Invalid content model #{model.inspect} for <!ELEMENT #{elem_name}>", format: FORMAT)
      end

      compact = model.gsub(/\s+/, "")
      if compact == "(#PCDATA)" || compact == "(#PCDATA)*"
        return Schema::ElementSpec.new(elem_name, Schema::Kind::Text)
      end

      has_pcdata = compact.includes?("#PCDATA")
      outer_quant = trailing_quantifier(compact)
      inner = strip_outer_parens(compact)
      is_choice = top_level_separator(inner) == '|'

      children = {} of String => Schema::ChildSpec
      order = [] of String
      extract_child_specs(inner, outer_quant, is_choice, children, order)

      kind = if has_pcdata
               Schema::Kind::Mixed
             elsif children.size == 1 && children.each_value.first.repeatable?
               Schema::Kind::List
             elsif is_choice && outer_quant.in?('*', '+')
               Schema::Kind::List
             else
               Schema::Kind::Dictionary
             end

      Schema::ElementSpec.new(elem_name, kind, children, order, choice: is_choice)
    end

    private def self.trailing_quantifier(expr : String) : Char?
      last = expr[-1]?
      last.in?('?', '*', '+') ? last : nil
    end

    private def self.strip_outer_parens(expr : String) : String
      text = expr
      text = text[0...-1] if text[-1]?.in?('?', '*', '+')
      if text.starts_with?('(') && text.ends_with?(')')
        text[1...-1]
      else
        text
      end
    end

    private def self.top_level_separator(expr : String) : Char?
      depth = 0
      expr.each_char do |ch|
        case ch
        when '(' then depth += 1
        when ')' then depth -= 1
        when ',', '|'
          return ch if depth == 0
        end
      end
      nil
    end

    private def self.extract_child_specs(expr : String, outer_quant : Char?, choice_context : Bool,
                                         children : Hash(String, Schema::ChildSpec),
                                         order : Array(String)) : Nil
      expr.scan(/([A-Za-z_][A-Za-z0-9._:-]*)([?*+]?)/) do |match|
        token = match[1]
        next if token == "PCDATA"
        quant = match[2][0]?
        eff_min = if choice_context || outer_quant.in?('?', '*') || quant.in?('?', '*')
                    0
                  else
                    1
                  end
        eff_max : Int32? = if outer_quant.in?('*', '+') || quant.in?('*', '+')
                             nil
                           else
                             1
                           end
        if existing = children[token]?
          # Element appears multiple times in the content model -> repeatable.
          children[token] = Schema::ChildSpec.new(token, Math.min(existing.min_occurs, eff_min), nil)
        else
          children[token] = Schema::ChildSpec.new(token, eff_min, eff_max)
          order << token
        end
      end
    end

    private def self.parse_attlist_decl(body : String) : {String, Array(Schema::AttributeSpec)}
      tokens = tokenize_attlist(body)
      if tokens.empty?
        raise ParseError.new("Empty <!ATTLIST> declaration", format: FORMAT)
      end
      elem_name = tokens.shift
      attrs = [] of Schema::AttributeSpec
      i = 0
      while i + 2 < tokens.size
        attr_name = tokens[i]
        attr_type = tokens[i + 1]
        default_tok = tokens[i + 2]
        i += 3
        allowed : Array(String)? = nil
        if attr_type.starts_with?('(') && attr_type.ends_with?(')')
          allowed = attr_type[1...-1].split('|').map(&.strip)
          attr_type = "ENUM"
        end
        required = false
        default_val : String? = nil
        case default_tok
        when "#REQUIRED"
          required = true
        when "#IMPLIED"
          required = false
        when "#FIXED"
          default_val = unquote(tokens[i]? || "")
          i += 1
        else
          default_val = unquote(default_tok)
        end
        attrs << Schema::AttributeSpec.new(attr_name, attr_type, required, default_val, allowed)
      end
      {elem_name, attrs}
    end

    private def self.tokenize_attlist(body : String) : Array(String)
      tokens = [] of String
      i = 0
      while i < body.size
        ch = body[i]
        if ch.ascii_whitespace?
          i += 1
          next
        elsif ch == '('
          close = body.index(')', i) || raise ParseError.new("Unterminated attribute enumeration", format: FORMAT)
          tokens << body[i..close]
          i = close + 1
        elsif ch == '"' || ch == '\''
          close = body.index(ch, i + 1) || raise ParseError.new("Unterminated quoted string in ATTLIST", format: FORMAT)
          tokens << body[i..close]
          i = close + 1
        else
          j = i
          while j < body.size && !body[j].ascii_whitespace? && body[j] != '(' && body[j] != '"' && body[j] != '\''
            j += 1
          end
          tokens << body[i...j]
          i = j
        end
      end
      tokens
    end

    private def self.unquote(token : String) : String
      if (token.starts_with?('"') && token.ends_with?('"')) || (token.starts_with?('\'') && token.ends_with?('\''))
        token[1...-1]
      else
        token
      end
    end
  end

  # Parses W3C XML Schema (XSD) documents into a `Schema`.
  module XSD
    FORMAT = "XSD"

    # Parses XSD XML text into a `Schema`. Handles `<xs:element>`,
    # `<xs:complexType>`, `<xs:sequence>`, `<xs:choice>`, `<xs:all>`,
    # `<xs:attribute>`, `<xs:simpleType>`, `type=` references, `ref=`,
    # `minOccurs`, and `maxOccurs`.
    def self.parse(text : String, *, name : String = "anonymous.xsd") : Schema
      doc = XML.parse(text, XML::ParserOptions::NONET | XML::ParserOptions::NOERROR | XML::ParserOptions::NOWARNING)
      root = doc.root || raise ParseError.new("Empty XSD document", format: FORMAT)
      unless local_name(root) == "schema"
        raise ParseError.new("Expected <schema> root element in XSD, found <#{root.name}>", format: FORMAT)
      end

      named_complex_types = {} of String => XML::Node
      named_simple_types = Set(String).new
      elements = {} of String => Schema::ElementSpec
      roots = [] of String

      element_children(root).each do |node|
        case local_name(node)
        when "complexType"
          if type_name = node["name"]?
            named_complex_types[strip_prefix(type_name)] = node
          end
        when "simpleType"
          if type_name = node["name"]?
            named_simple_types << strip_prefix(type_name)
          end
        end
      end

      element_children(root).each do |node|
        next unless local_name(node) == "element"
        elem_name = node["name"]? || next
        roots << elem_name
        collect_element(node, named_complex_types, named_simple_types, elements)
      end

      if elements.empty?
        raise ParseError.new("XSD contains no <element> definitions", format: FORMAT)
      end

      Schema.new(name, "XSD", elements, roots)
    rescue ex : XML::Error
      raise ParseError.new("Malformed XSD document: #{ex.message}", format: FORMAT)
    end

    private def self.collect_element(node : XML::Node, complex_types : Hash(String, XML::Node),
                                     simple_types : Set(String),
                                     elements : Hash(String, Schema::ElementSpec)) : Nil
      elem_name = node["name"]? || return
      inline_complex = element_children(node).find { |child| local_name(child) == "complexType" }
      type_ref = node["type"]?.try { |t| strip_prefix(t) }
      complex_node = inline_complex || (type_ref ? complex_types[type_ref]? : nil)

      if complex_node
        spec = parse_complex_type(elem_name, complex_node, complex_types, simple_types, elements)
        elements[elem_name] = spec
      else
        elements[elem_name] = Schema::ElementSpec.new(elem_name, Schema::Kind::Text)
      end
    end

    private def self.parse_complex_type(elem_name : String, complex_node : XML::Node,
                                        complex_types : Hash(String, XML::Node),
                                        simple_types : Set(String),
                                        elements : Hash(String, Schema::ElementSpec)) : Schema::ElementSpec
      mixed = complex_node["mixed"]? == "true"
      children = {} of String => Schema::ChildSpec
      order = [] of String
      attrs = {} of String => Schema::AttributeSpec
      is_choice = false
      has_simple_content = false

      element_children(complex_node).each do |child|
        case local_name(child)
        when "sequence", "all"
          collect_compositor(child, false, complex_types, simple_types, elements, children, order)
        when "choice"
          is_choice = true
          collect_compositor(child, true, complex_types, simple_types, elements, children, order)
        when "attribute"
          attr = parse_attribute(child)
          attrs[attr.name] = attr
        when "simpleContent"
          has_simple_content = true
          element_children(child).each do |ext|
            element_children(ext).each do |sub|
              if local_name(sub) == "attribute"
                attr = parse_attribute(sub)
                attrs[attr.name] = attr
              end
            end
          end
        end
      end

      kind = if has_simple_content
               Schema::Kind::Text
             elsif mixed
               Schema::Kind::Mixed
             elsif children.empty?
               Schema::Kind::Empty
             elsif children.size == 1 && children.each_value.first.repeatable?
               Schema::Kind::List
             else
               Schema::Kind::Dictionary
             end

      Schema::ElementSpec.new(elem_name, kind, children, order, attrs, choice: is_choice)
    end

    private def self.collect_compositor(compositor : XML::Node, choice_ctx : Bool,
                                        complex_types : Hash(String, XML::Node),
                                        simple_types : Set(String),
                                        elements : Hash(String, Schema::ElementSpec),
                                        children : Hash(String, Schema::ChildSpec),
                                        order : Array(String)) : Nil
      comp_min = parse_occurs(compositor["minOccurs"]?, 1) || 0
      comp_max = parse_occurs(compositor["maxOccurs"]?, 1)

      element_children(compositor).each do |item|
        case local_name(item)
        when "element"
          child_name = item["name"]? || item["ref"]?.try { |r| strip_prefix(r) }
          next unless child_name
          min_occ = parse_occurs(item["minOccurs"]?, 1) || 0
          max_occ = parse_occurs(item["maxOccurs"]?, 1)
          eff_min = (choice_ctx || comp_min == 0) ? 0 : min_occ
          eff_max : Int32? = (comp_max.nil? || max_occ.nil?) ? nil : (comp_max * max_occ)
          if existing = children[child_name]?
            children[child_name] = Schema::ChildSpec.new(child_name, Math.min(existing.min_occurs, eff_min), nil)
          else
            children[child_name] = Schema::ChildSpec.new(child_name, eff_min, eff_max)
            order << child_name
          end
          collect_element(item, complex_types, simple_types, elements) if item["name"]?
        when "sequence", "choice", "all"
          collect_compositor(item, local_name(item) == "choice" || choice_ctx, complex_types, simple_types, elements, children, order)
        end
      end
    end

    private def self.parse_attribute(node : XML::Node) : Schema::AttributeSpec
      name = node["name"]? || raise ParseError.new("<attribute> missing name", format: FORMAT)
      type = node["type"]?.try { |t| strip_prefix(t) } || "string"
      required = node["use"]? == "required"
      default_val = node["default"]? || node["fixed"]?
      Schema::AttributeSpec.new(name, type, required, default_val)
    end

    private def self.parse_occurs(value : String?, default : Int32) : Int32?
      return default unless value
      return nil if value == "unbounded"
      value.to_i? || raise ParseError.new("Invalid occurs value #{value.inspect}", format: FORMAT)
    end

    private def self.element_children(node : XML::Node) : Array(XML::Node)
      node.children.select(&.element?)
    end

    private def self.local_name(node : XML::Node) : String
      strip_prefix(node.name)
    end

    private def self.strip_prefix(name : String) : String
      if idx = name.index(':')
        name[idx + 1..]
      else
        name
      end
    end
  end

  # DTD/XSD-aware parser for Entrez XML responses.
  #
  # Uses a `Schema` (built-in for standard E-utilities or registered from any
  # local DTD/XSD file) to decode XML into typed `Value` trees without making
  # network calls (`XML::ParserOptions::NONET`). List containers declared in
  # the schema (such as `<IdList>` or `<eGQueryResult>`) always decode as
  # arrays even when only one child is present, and optional `validate: true`
  # enforces DTD/XSD structural rules.
  module EntrezXML
    FORMAT = "Entrez XML"

    # A decoded, schema-aware Entrez XML value.
    #
    # Depending on the element's schema kind, `#raw` holds:
    # - `nil` for empty elements,
    # - `String` for scalar `#PCDATA` / text elements,
    # - `Array(Value)` for list elements, or
    # - `Hash(String, Value)` for dictionary elements (where repeatable child
    #   elements are wrapped as an `Array(Value)` value under their tag name).
    struct Value
      alias Raw = Nil | String | Array(Value) | Hash(String, Value)

      getter tag : String
      getter raw : Raw
      getter attributes : Hash(String, String)

      def initialize(@tag : String, @raw : Raw, @attributes : Hash(String, String) = {} of String => String)
      end

      def empty? : Bool
        @raw.nil?
      end

      def string? : Bool
        @raw.is_a?(String)
      end

      def array? : Bool
        @raw.is_a?(Array(Value))
      end

      def hash? : Bool
        @raw.is_a?(Hash(String, Value))
      end

      def as_s : String
        case v = @raw
        when String then v
        else
          raise TypeCastError.new("Expected String in <#{@tag}>, got #{v.class}")
        end
      end

      def as_s? : String?
        @raw.as?(String)
      end

      def as_i : Int32
        as_s.to_i
      end

      def as_i64 : Int64
        as_s.to_i64
      end

      def as_a : Array(Value)
        case v = @raw
        when Array(Value) then v
        else
          raise TypeCastError.new("Expected Array in <#{@tag}>, got #{v.class}")
        end
      end

      def as_a? : Array(Value)?
        @raw.as?(Array(Value))
      end

      def as_h : Hash(String, Value)
        case v = @raw
        when Hash(String, Value) then v
        else
          raise TypeCastError.new("Expected Hash in <#{@tag}>, got #{v.class}")
        end
      end

      def as_h? : Hash(String, Value)?
        @raw.as?(Hash(String, Value))
      end

      def [](key : String) : Value
        as_h[key]
      end

      def []?(key : String) : Value?
        as_h?.try(&.[key]?)
      end

      def [](index : Int32) : Value
        as_a[index]
      end

      def attr(name : String) : String?
        @attributes[name]?
      end

      def ==(other : Value) : Bool
        @tag == other.tag && @raw == other.raw && @attributes == other.attributes
      end
    end

    # Registry of DTD and XSD schemas keyed by root element name and/or DTD
    # system identifier basename (such as `"eSpell.dtd"` or `"egquery.dtd"`).
    class Registry
      @by_root = {} of String => Schema
      @by_id = {} of String => Schema

      def initialize
      end

      def register(schema : Schema, *, ids : Enumerable(String) = [] of String) : self
        schema.root_elements.each { |root| @by_root[root] = schema }
        @by_id[schema.name] = schema
        ids.each { |id| @by_id[id] = schema }
        self
      end

      def register_dtd(text : String, *, name : String, ids : Enumerable(String) = [] of String) : Schema
        schema = DTD.parse(text, name: name)
        register(schema, ids: ids)
        schema
      end

      def register_xsd(text : String, *, name : String, ids : Enumerable(String) = [] of String) : Schema
        schema = XSD.parse(text, name: name)
        register(schema, ids: ids)
        schema
      end

      # Loads all `.dtd` and `.xsd` files from a local directory.
      def load_directory(dir : Path | String) : self
        Dir.glob(File.join(dir.to_s, "*.dtd")).sort!.each do |path|
          register_dtd(File.read(path), name: File.basename(path))
        end
        Dir.glob(File.join(dir.to_s, "*.xsd")).sort!.each do |path|
          register_xsd(File.read(path), name: File.basename(path))
        end
        self
      end

      # Resolves a schema by DTD system ID / schemaLocation basename first,
      # then by root element name.
      def resolve(root_name : String, *, system_id : String? = nil) : Schema?
        if sys = system_id
          base = File.basename(sys.split.last)
          if found = @by_id[base]?
            return found
          end
        end
        @by_root[root_name]?
      end

      # Builds a registry pre-populated with built-in DTD schemas for standard
      # NCBI E-utilities responses (`eSearchResult`, `eInfoResult`,
      # `eSummaryResult`, `eLinkResult`, `ePostResult`, `Result`/`eGQueryResult`,
      # `eSpellResult`).
      def self.default : Registry
        reg = new
        reg.register_dtd(BUILTIN_ESPELL_DTD, name: "eSpell.dtd")
        reg.register_dtd(BUILTIN_EGQUERY_DTD, name: "egquery.dtd")
        reg.register_dtd(BUILTIN_ESEARCH_DTD, name: "esearch.dtd")
        reg.register_dtd(BUILTIN_EINFO_DTD, name: "einfo.dtd")
        reg.register_dtd(BUILTIN_ESUMMARY_DTD, name: "esummary.dtd")
        reg.register_dtd(BUILTIN_ELINK_DTD, name: "elink.dtd")
        reg.register_dtd(BUILTIN_EPOST_DTD, name: "epost.dtd")
        reg
      end
    end

    # Default schema registry with built-in E-utilities DTD definitions.
    def self.default_registry : Registry
      @@default_registry ||= Registry.default
    end

    # Parses an Entrez XML document into a schema-aware `Value`.
    #
    # If *schema* is `nil`, resolves one from *registry* using the document's
    # `<!DOCTYPE>` system identifier or `xsi:schemaLocation` and root element
    # name. When *validate* is `true`, validates elements and attributes
    # against the active schema and raises `Bio::ParseError` on violations.
    def self.read(xml : String | IO, *, schema : Schema? = nil, registry : Registry = default_registry,
                  validate : Bool = false) : Value
      text = xml.is_a?(IO) ? xml.gets_to_end : xml
      doc = parse_xml(text)
      root = doc.root || raise ParseError.new("Empty Entrez XML document", format: FORMAT)

      system_id = extract_schema_hint(text, root)
      active_schema = schema || registry.resolve(root.name, system_id: system_id)

      if validate && active_schema.nil?
        raise ParseError.new("No DTD/XSD schema found to validate <#{root.name}>", format: FORMAT)
      end

      decode_node(root, active_schema, validate: validate)
    end

    # Parses an Entrez XML document and yields each top-level record element
    # (for example, each `ResultItem`, `DocSum`, or `PubmedArticle`). If
    # *record_tag* is omitted, yields each child of the root list container.
    def self.parse(xml : String | IO, *, record_tag : String? = nil, schema : Schema? = nil,
                   registry : Registry = default_registry, validate : Bool = false, & : Value ->) : Nil
      text = xml.is_a?(IO) ? xml.gets_to_end : xml
      doc = parse_xml(text)
      root = doc.root || raise ParseError.new("Empty Entrez XML document", format: FORMAT)
      system_id = extract_schema_hint(text, root)
      active_schema = schema || registry.resolve(root.name, system_id: system_id)

      if validate && active_schema.nil?
        raise ParseError.new("No DTD/XSD schema found to validate <#{root.name}>", format: FORMAT)
      end

      if record_tag
        yield_matching(root, record_tag, active_schema, validate) { |val| yield val }
      else
        root.children.each do |child|
          next unless child.element?
          yield decode_node(child, active_schema, validate: validate)
        end
      end
    end

    # Non-block overload returning all parsed records as an array.
    def self.parse(xml : String | IO, *, record_tag : String? = nil, schema : Schema? = nil,
                   registry : Registry = default_registry, validate : Bool = false) : Array(Value)
      records = [] of Value
      parse(xml, record_tag: record_tag, schema: schema, registry: registry, validate: validate) do |rec|
        records << rec
      end
      records
    end

    private def self.yield_matching(root : XML::Node, target_tag : String, schema : Schema?,
                                    validate : Bool, & : Value ->) : Nil
      stack = [root]
      while node = stack.pop?
        if node.name == target_tag
          yield decode_node(node, schema, validate: validate)
          next
        end
        children = node.children.select(&.element?)
        children.reverse_each { |child| stack << child }
      end
    end

    private def self.parse_xml(text : String) : XML::Node
      trimmed = text.lstrip
      raise ParseError.new("Empty Entrez XML input", format: FORMAT) if trimmed.empty?
      XML.parse(trimmed, XML::ParserOptions::NONET | XML::ParserOptions::NOERROR | XML::ParserOptions::NOWARNING)
    rescue ex : XML::Error
      raise ParseError.new("Malformed Entrez XML: #{ex.message}", format: FORMAT)
    end

    private def self.extract_schema_hint(text : String, root : XML::Node) : String?
      if match = text.match(/<!DOCTYPE\s+\S+\s+(?:PUBLIC\s+"[^"]*"\s+"([^"]+)"|SYSTEM\s+"([^"]+)")/m)
        return match[1]? || match[2]?
      end
      root.attributes.each do |attr|
        if attr.name == "schemaLocation" || attr.name == "noNamespaceSchemaLocation"
          return attr.content
        end
      end
      nil
    end

    private def self.decode_node(node : XML::Node, schema : Schema?, *, validate : Bool) : Value
      attrs = {} of String => String
      node.attributes.each { |attr| attrs[attr.name] = attr.content }

      spec = schema.try(&.[node.name])
      validate_attributes(node, spec, attrs) if validate && spec

      elem_children = node.children.select(&.element?)

      if spec
        validate_children(node, spec, elem_children) if validate
        case spec.kind
        when Schema::Kind::Empty
          return Value.new(node.name, nil, attrs)
        when Schema::Kind::Text
          return Value.new(node.name, node.content.strip, attrs)
        when Schema::Kind::List
          items = elem_children.map { |child| decode_node(child, schema, validate: validate) }
          return Value.new(node.name, items, attrs)
        when Schema::Kind::Mixed
          if elem_children.empty?
            return Value.new(node.name, node.content.strip, attrs)
          else
            return decode_dict(node, elem_children, spec, schema, attrs, validate)
          end
        else
          return decode_dict(node, elem_children, spec, schema, attrs, validate)
        end
      end

      # Schema-less fallback: infer scalar vs list vs dictionary cleanly.
      if elem_children.empty?
        content = node.content.strip
        return Value.new(node.name, content.empty? ? nil : content, attrs)
      end

      decode_dict(node, elem_children, nil, schema, attrs, validate)
    end

    private def self.decode_dict(node : XML::Node, elem_children : Array(XML::Node), spec : Schema::ElementSpec?,
                                 schema : Schema?, attrs : Hash(String, String), validate : Bool) : Value
      grouped = {} of String => Array(Value)
      elem_children.each do |child|
        val = decode_node(child, schema, validate: validate)
        (grouped[child.name] ||= [] of Value) << val
      end

      map = {} of String => Value
      grouped.each do |child_name, values|
        repeatable = spec.try(&.repeatable_child?(child_name)) || false
        if repeatable || values.size > 1
          map[child_name] = Value.new(child_name, values)
        else
          map[child_name] = values.first
        end
      end
      Value.new(node.name, map, attrs)
    end

    private def self.validate_attributes(node : XML::Node, spec : Schema::ElementSpec,
                                         attrs : Hash(String, String)) : Nil
      spec.attributes.each do |attr_name, attr_spec|
        if attr_spec.required? && !attrs.has_key?(attr_name)
          raise ParseError.new("Missing required attribute #{attr_name.inspect} on <#{node.name}>", format: FORMAT)
        end
        if (val = attrs[attr_name]?) && (allowed = attr_spec.allowed_values)
          unless allowed.includes?(val)
            raise ParseError.new("Invalid value #{val.inspect} for attribute #{attr_name.inspect} on <#{node.name}>",
              format: FORMAT)
          end
        end
      end
    end

    private def self.validate_children(node : XML::Node, spec : Schema::ElementSpec,
                                       elem_children : Array(XML::Node)) : Nil
      case spec.kind
      when Schema::Kind::Empty
        unless elem_children.empty? && node.content.strip.empty?
          raise ParseError.new("Element <#{node.name}> must be empty according to schema", format: FORMAT)
        end
        return
      when Schema::Kind::Text
        unless elem_children.empty?
          raise ParseError.new("Element <#{node.name}> must contain only text, found <#{elem_children.first.name}>",
            format: FORMAT)
        end
        return
      when Schema::Kind::Any
        return
      end

      counts = Hash(String, Int32).new(0)
      elem_children.each do |child|
        unless spec.children.has_key?(child.name)
          raise ParseError.new("Unexpected child <#{child.name}> in <#{node.name}>", format: FORMAT)
        end
        counts[child.name] += 1
      end

      spec.children.each do |child_name, child_spec|
        count = counts[child_name]
        if count < child_spec.min_occurs
          raise ParseError.new("Missing required child <#{child_name}> in <#{node.name}>", format: FORMAT)
        end
        if (max = child_spec.max_occurs) && count > max
          raise ParseError.new("Too many <#{child_name}> children in <#{node.name}> (expected at most #{max}, found #{count})",
            format: FORMAT)
        end
      end
    end

    # Built-in DTDs matching NCBI's published E-utilities DTD definitions.
    private BUILTIN_ESPELL_DTD = <<-DTD
      <!ELEMENT Original (#PCDATA)>
      <!ELEMENT Replaced (#PCDATA)>
      <!ELEMENT Database (#PCDATA)>
      <!ELEMENT Query (#PCDATA)>
      <!ELEMENT CorrectedQuery (#PCDATA)>
      <!ELEMENT SpelledQuery (Replaced|Original)*>
      <!ELEMENT ERROR (#PCDATA)>
      <!ELEMENT eSpellResult (Database, Query, CorrectedQuery, SpelledQuery, ERROR)>
    DTD

    private BUILTIN_EGQUERY_DTD = <<-DTD
      <!ELEMENT DbName (#PCDATA)>
      <!ELEMENT MenuName (#PCDATA)>
      <!ELEMENT Count (#PCDATA)>
      <!ELEMENT Status (#PCDATA)>
      <!ELEMENT Term (#PCDATA)>
      <!ELEMENT ResultItem (DbName, MenuName, Count, Status)>
      <!ELEMENT eGQueryResult (ResultItem+)>
      <!ELEMENT Result (Term, eGQueryResult)>
    DTD

    private BUILTIN_ESEARCH_DTD = <<-DTD
      <!ELEMENT Count (#PCDATA)>
      <!ELEMENT RetMax (#PCDATA)>
      <!ELEMENT RetStart (#PCDATA)>
      <!ELEMENT QueryKey (#PCDATA)>
      <!ELEMENT WebEnv (#PCDATA)>
      <!ELEMENT Id (#PCDATA)>
      <!ELEMENT IdList (Id*)>
      <!ELEMENT From (#PCDATA)>
      <!ELEMENT To (#PCDATA)>
      <!ELEMENT Translation (From, To)>
      <!ELEMENT TranslationSet (Translation*)>
      <!ELEMENT Term (#PCDATA)>
      <!ELEMENT Field (#PCDATA)>
      <!ELEMENT Explode (#PCDATA)>
      <!ELEMENT TermSet (Term, Field, Count, Explode)>
      <!ELEMENT OP (#PCDATA)>
      <!ELEMENT TranslationStack ((TermSet|OP)*)>
      <!ELEMENT QueryTranslation (#PCDATA)>
      <!ELEMENT PhraseNotFound (#PCDATA)>
      <!ELEMENT FieldNotFound (#PCDATA)>
      <!ELEMENT ErrorList (PhraseNotFound*, FieldNotFound*)>
      <!ELEMENT PhraseIgnored (#PCDATA)>
      <!ELEMENT QuotedPhraseNotFound (#PCDATA)>
      <!ELEMENT OutputMessage (#PCDATA)>
      <!ELEMENT WarningList (PhraseIgnored*, QuotedPhraseNotFound*, OutputMessage*)>
      <!ELEMENT ERROR (#PCDATA)>
      <!ELEMENT eSearchResult (ERROR? | (Count, RetMax?, RetStart?, QueryKey?, WebEnv?, IdList?, TranslationSet?, TranslationStack?, QueryTranslation?, ErrorList?, WarningList?))>
    DTD

    private BUILTIN_EINFO_DTD = <<-DTD
      <!ELEMENT DbName (#PCDATA)>
      <!ELEMENT MenuName (#PCDATA)>
      <!ELEMENT Description (#PCDATA)>
      <!ELEMENT DbBuild (#PCDATA)>
      <!ELEMENT Count (#PCDATA)>
      <!ELEMENT LastUpdate (#PCDATA)>
      <!ELEMENT Name (#PCDATA)>
      <!ELEMENT FullName (#PCDATA)>
      <!ELEMENT TermCount (#PCDATA)>
      <!ELEMENT IsDate (#PCDATA)>
      <!ELEMENT IsNumerical (#PCDATA)>
      <!ELEMENT SingleToken (#PCDATA)>
      <!ELEMENT Hierarchy (#PCDATA)>
      <!ELEMENT IsHidden (#PCDATA)>
      <!ELEMENT Field (Name, FullName, Description, TermCount?, IsDate?, IsNumerical?, SingleToken?, Hierarchy?, IsHidden?)>
      <!ELEMENT FieldList (Field*)>
      <!ELEMENT Menu (#PCDATA)>
      <!ELEMENT DbTo (#PCDATA)>
      <!ELEMENT Link (Name, Menu, Description, DbTo)>
      <!ELEMENT LinkList (Link*)>
      <!ELEMENT DbList (DbName*)>
      <!ELEMENT DbInfo (DbName, MenuName?, Description?, DbBuild?, Count?, LastUpdate?, FieldList?, LinkList?)>
      <!ELEMENT ERROR (#PCDATA)>
      <!ELEMENT eInfoResult (DbList | DbInfo | ERROR)>
    DTD

    private BUILTIN_ESUMMARY_DTD = <<-DTD
      <!ELEMENT Id (#PCDATA)>
      <!ELEMENT Item (#PCDATA | Item)*>
      <!ATTLIST Item Name CDATA #REQUIRED Type CDATA #REQUIRED>
      <!ELEMENT DocSum (Id, Item*)>
      <!ELEMENT ERROR (#PCDATA)>
      <!ELEMENT eSummaryResult (DocSum*, ERROR*)>
    DTD

    private BUILTIN_ELINK_DTD = <<-DTD
      <!ELEMENT DbFrom (#PCDATA)>
      <!ELEMENT DbTo (#PCDATA)>
      <!ELEMENT LinkName (#PCDATA)>
      <!ELEMENT Id (#PCDATA)>
      <!ELEMENT IdList (Id*)>
      <!ELEMENT Score (#PCDATA)>
      <!ELEMENT Link (Id, Score?)>
      <!ELEMENT LinkSetDb (DbTo, LinkName?, Link*)>
      <!ELEMENT WebEnv (#PCDATA)>
      <!ELEMENT QueryKey (#PCDATA)>
      <!ELEMENT LinkSetDbHistory (DbTo, LinkName?, QueryKey)>
      <!ELEMENT LinkSet (DbFrom, IdList?, LinkSetDb*, LinkSetDbHistory*, WebEnv?)>
      <!ELEMENT ERROR (#PCDATA)>
      <!ELEMENT eLinkResult (LinkSet*, ERROR*)>
    DTD

    private BUILTIN_EPOST_DTD = <<-DTD
      <!ELEMENT QueryKey (#PCDATA)>
      <!ELEMENT WebEnv (#PCDATA)>
      <!ELEMENT InvalidIdList (Id*)>
      <!ELEMENT Id (#PCDATA)>
      <!ELEMENT ERROR (#PCDATA)>
      <!ELEMENT ePostResult (InvalidIdList?, QueryKey?, WebEnv?, ERROR?)>
    DTD
  end
end
