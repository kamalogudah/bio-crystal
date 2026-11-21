require "xml"
require "../../errors"

# :nodoc:
lib LibXML
  fun xmlGetLineNo(node : Node*) : LibC::Long
end

module Bio::KEGG
  # A KEGG pathway in KGML, KEGG's pathway XML: its entries (the boxes and
  # circles on the map), the relations between them, and its reactions.
  #
  # This file is not part of `require "bio-crystal"`, because requiring
  # `xml` links libxml2 into every program:
  #
  # ```
  # require "bio-crystal"
  # require "bio-crystal/bio/db/kegg/kgml"
  #
  # kgml = Bio::KEGG::KGML.new(File.read("hsa00010.xml"))
  # kgml.title                                  # => "Glycolysis / Gluconeogenesis"
  # kgml.entries.first.names                    # => ["hsa:3101", "hsa:3098", ...]
  # kgml.entries.first.graphics.first.x         # => 483
  # kgml.relations.first.subtypes               # => [Bio::KEGG::KGML::Subtype(@name="compound", @value="1")]
  # kgml.reactions.first.substrates.map(&.name) # => ["cpd:C00267"]
  # ```
  #
  # The document is read with libxml2's streaming `XML::Reader`, one node at
  # a time, into immutable records; no DOM is built. The parser never loads
  # the DTD or external entities (a reference to one is malformed XML). Malformed XML, a root other than
  # `<pathway>`, a missing required attribute (`id`, `name`, and `type` of an
  # `<entry>`; `entry1`, `entry2`, and `type` of a `<relation>`; `name` and
  # `type` of a `<reaction>`; `name` of a `<substrate>`, `<product>`, or
  # `<alt>`), and an attribute that should be an integer but is not raise
  # `Bio::ParseError` with format `KGML`, the element's line, and the entry
  # or reaction ID. Unknown elements and attributes are ignored.
  #
  # ## Differences from BioRuby
  #
  # Records are immutable: there are no setters, and a pathway is built only
  # by parsing (BioRuby's `TestKGML*Setter` cases do not apply). Integer
  # attributes that are absent are `nil` (BioRuby: `0`). A relation keeps all
  # of its `<subtype>`s; `Relation#name` and `#value` are those of the last,
  # as in BioRuby. Missing attributes and bad numbers raise instead of
  # becoming `nil` or `0`.
  class KGML
    # Name used for `Bio::ParseError#format`.
    FORMAT_NAME = "KGML"

    private OPTIONS = ::XML::ParserOptions::NONET | ::XML::ParserOptions::NOWARNING

    # One drawing of an entry on the map.
    struct Graphics
      # The label drawn, such as a gene or compound name.
      getter name : String?
      # The shape: `"rectangle"`, `"circle"`, `"roundrectangle"`, or `"line"`.
      getter type : String?
      getter x : Int32?
      getter y : Int32?
      # Points of a `"line"`, as `{x, y}` pairs.
      getter coords : Array({Int32, Int32})?
      getter width : Int32?
      getter height : Int32?
      # Colors as written, such as `"#000000"`.
      getter fgcolor : String?
      getter bgcolor : String?

      def initialize(*, @name : String? = nil, @type : String? = nil, @x : Int32? = nil, @y : Int32? = nil,
                     @coords : Array({Int32, Int32})? = nil, @width : Int32? = nil, @height : Int32? = nil,
                     @fgcolor : String? = nil, @bgcolor : String? = nil)
      end

      def_equals_and_hash @name, @type, @x, @y, @coords, @width, @height, @fgcolor, @bgcolor
    end

    # A node of the map: a gene product, ortholog, enzyme, compound, linked
    # map, or group of other entries.
    struct Entry
      # The ID that relations and reactions refer to.
      getter id : Int32
      # KEGG IDs separated by spaces (`"hsa:3101 hsa:3098"`), or
      # `"undefined"` for a group.
      getter name : String
      # `"ortholog"`, `"enzyme"`, `"gene"`, `"compound"`, `"map"`, `"group"`, ...
      getter type : String
      getter link : String?
      # The reactions the entry catalyzes, as written (`"rn:R01070"`).
      getter reaction : String?
      # The `map` attribute: the map this entry links to.
      getter pathway : String?
      getter graphics : Array(Graphics)
      # IDs of the entries in a group.
      getter components : Array(Int32)

      def initialize(*, @id : Int32, @name : String, @type : String, @link : String? = nil,
                     @reaction : String? = nil, @pathway : String? = nil,
                     @graphics = [] of Graphics, @components = [] of Int32)
      end

      def_equals_and_hash @id, @name, @type, @link, @reaction, @pathway, @graphics, @components

      # The KEGG IDs in `#name`.
      def names : Array(String)
        @name.split
      end

      # The same as `#id` (BioRuby's former name).
      def entry_id : Int32
        @id
      end

      # The same as `#type` (BioRuby's former name).
      def category : String
        @type
      end

      # `name` of the last `#graphics`.
      def label : String?
        @graphics.last?.try(&.name)
      end

      # `type` of the last `#graphics`.
      def shape : String?
        @graphics.last?.try(&.type)
      end

      {% for attr in %w[x y width height] %}
        # `{{ attr.id }}` of the last `#graphics`.
        def {{ attr.id }} : Int32?
          @graphics.last?.try(&.{{ attr.id }})
        end
      {% end %}

      {% for attr in %w[fgcolor bgcolor] %}
        # `{{ attr.id }}` of the last `#graphics`.
        def {{ attr.id }} : String?
          @graphics.last?.try(&.{{ attr.id }})
        end
      {% end %}
    end

    # A `<subtype>` of a relation, such as `compound` with the ID of the
    # compound between two enzymes, or `activation` with `"-->"`.
    record Subtype, name : String?, value : String?

    # A relation between two entries.
    struct Relation
      getter entry1 : Int32
      getter entry2 : Int32
      # `"ECrel"`, `"PPrel"`, `"GErel"`, `"PCrel"`, or `"maplink"`.
      getter type : String
      getter subtypes : Array(Subtype)

      def initialize(*, @entry1 : Int32, @entry2 : Int32, @type : String, @subtypes = [] of Subtype)
      end

      def_equals_and_hash @entry1, @entry2, @type, @subtypes

      # The name of the last subtype.
      def name : String?
        @subtypes.last?.try(&.name)
      end

      # The value of the last subtype.
      def value : String?
        @subtypes.last?.try(&.value)
      end

      # The same as `#entry1` (BioRuby's former name).
      def node1 : Int32
        @entry1
      end

      # The same as `#entry2` (BioRuby's former name).
      def node2 : Int32
        @entry2
      end

      # The same as `#type` (BioRuby's former name).
      def rel : String
        @type
      end

      # `#value` as an integer, or `nil` if it is not one (a compound ID
      # between enzymes is the entry ID of the compound).
      def edge : Int32?
        value.try(&.to_i?)
      end
    end

    # A substrate of a reaction.
    record Substrate, id : Int32?, name : String, alts : Array(String) = [] of String

    # A product of a reaction.
    record Product, id : Int32?, name : String, alts : Array(String) = [] of String

    # A reaction on the map.
    struct Reaction
      getter id : Int32?
      # KEGG reaction IDs separated by spaces (`"rn:R01070 rn:R01071"`).
      getter name : String
      # `"reversible"` or `"irreversible"`.
      getter type : String
      getter substrates : Array(Substrate)
      getter products : Array(Product)

      def initialize(*, @id : Int32?, @name : String, @type : String,
                     @substrates = [] of Substrate, @products = [] of Product)
      end

      def_equals_and_hash @id, @name, @type, @substrates, @products

      # The KEGG IDs in `#name`.
      def names : Array(String)
        @name.split
      end

      # The same as `#name` (BioRuby's former name).
      def entry_id : String
        @name
      end

      # The same as `#type` (BioRuby's former name).
      def direction : String
        @type
      end

      # Alternative names of each substrate and product that has some, by its
      # name.
      def alt : Hash(String, Array(String))
        hash = {} of String => Array(String)
        @substrates.each { |substrate| hash[substrate.name] = substrate.alts unless substrate.alts.empty? }
        @products.each { |product| (hash[product.name] ||= [] of String).concat(product.alts) unless product.alts.empty? }
        hash
      end
    end

    # The map's ID, such as `"path:hsa00010"`.
    getter name : String?
    # The organism code, such as `"hsa"` or `"ko"`.
    getter org : String?
    # The map number, such as `"00010"`.
    getter number : String?
    getter title : String?
    # URL of the map image.
    getter image : String?
    # URL of the map page.
    getter link : String?
    getter entries : Array(Entry)
    getter relations : Array(Relation)
    getter reactions : Array(Reaction)

    # Parses the KGML document *input*.
    def initialize(input : String | IO)
      @entries = [] of Entry
      @relations = [] of Relation
      @reactions = [] of Reaction
      if input.is_a?(String) && input.blank?
        raise ParseError.new("Empty KGML document", format: FORMAT_NAME)
      end
      reader = ::XML::Reader.new(input, OPTIONS)
      Parser.new(self, reader).run
    end

    # :nodoc:
    protected def set_root(@name, @org, @number, @title, @image, @link) : Nil
    end

    # :nodoc:
    #
    # Builds one pathway from the reader's nodes.
    private class Parser
      @root_seen = false
      # The element being built and its children so far.
      @entry : Hash(String, String)? = nil
      @graphics = [] of Graphics
      @components = [] of Int32
      @relation : Hash(String, String)? = nil
      @subtypes = [] of Subtype
      @reaction : Hash(String, String)? = nil
      @substrates = [] of Substrate
      @products = [] of Product
      # The substrate or product whose `<alt>`s are being read.
      @compound : {Symbol, Int32?, String}? = nil
      @alts = [] of String

      def initialize(@kgml : KGML, @xml : ::XML::Reader)
      end

      def run : Nil
        while @xml.read
          case @xml.node_type
          when .element?
            name = @xml.name
            start_element(name)
            end_element(name) if @xml.empty_element?
          when .end_element?
            end_element(@xml.name)
          end
        end
        unless @xml.errors.empty?
          first = @xml.errors.first
          raise ParseError.new("Malformed XML: #{first.message}", format: FORMAT_NAME,
            line_number: first.line_number.to_i64, entry_id: current_id)
        end
        raise ParseError.new("Empty KGML document", format: FORMAT_NAME) unless @root_seen
      end

      private def start_element(name : String) : Nil
        return start_root(name) unless @root_seen
        case name
        when "entry", "relation", "reaction" then start_container(name)
        when "graphics", "component"
          start_entry_child(name) if @entry
        when "subtype"
          @subtypes << Subtype.new(@xml["name"]?, @xml["value"]?) if @relation
        when "substrate", "product"
          start_compound(name) if @reaction
        when "alt"
          @alts << required("name") if @compound
        end
      end

      private def start_root(name : String) : Nil
        @root_seen = true
        raise error("Expected <pathway>, found <#{name}>") unless name == "pathway"
        @kgml.set_root(@xml["name"]?, @xml["org"]?, @xml["number"]?, @xml["title"]?, @xml["image"]?, @xml["link"]?)
      end

      # Starts an `<entry>`, `<relation>`, or `<reaction>`.
      private def start_container(name : String) : Nil
        case name
        when "entry"
          @entry = attributes
          @graphics = [] of Graphics
          @components = [] of Int32
        when "relation"
          @relation = attributes
          @subtypes = [] of Subtype
        else
          @reaction = attributes
          @substrates = [] of Substrate
          @products = [] of Product
        end
      end

      private def start_entry_child(name : String) : Nil
        if name == "graphics"
          @graphics << graphics
        else
          @components << int!("id")
        end
      end

      private def start_compound(name : String) : Nil
        @compound = {name == "substrate" ? :substrate : :product, int?("id"), required("name")}
        @alts = [] of String
      end

      private def end_element(name : String) : Nil
        case name
        when "entry"
          attrs = @entry || return
          @kgml.entries << Entry.new(id: int!(attrs, "id"), name: required(attrs, "name"),
            type: required(attrs, "type"), link: attrs["link"]?, reaction: attrs["reaction"]?,
            pathway: attrs["map"]?, graphics: @graphics, components: @components)
          @entry = nil
        when "relation"
          attrs = @relation || return
          @kgml.relations << Relation.new(entry1: int!(attrs, "entry1"), entry2: int!(attrs, "entry2"),
            type: required(attrs, "type"), subtypes: @subtypes)
          @relation = nil
        when "substrate", "product"
          kind, id, compound_name = @compound || return
          if kind == :substrate
            @substrates << Substrate.new(id, compound_name, @alts)
          else
            @products << Product.new(id, compound_name, @alts)
          end
          @compound = nil
        when "reaction"
          attrs = @reaction || return
          @kgml.reactions << Reaction.new(id: int?(attrs, "id"), name: required(attrs, "name"),
            type: required(attrs, "type"), substrates: @substrates, products: @products)
          @reaction = nil
        end
      end

      private def graphics : Graphics
        coords = @xml["coords"]?.try do |text|
          numbers = text.split(',').map { |number| integer(number, "coords") }
          raise error("coords has an odd number of values: #{text.inspect}") if numbers.size.odd?
          numbers.each_slice(2).map { |(x, y)| {x, y} }.to_a
        end
        Graphics.new(name: @xml["name"]?, type: @xml["type"]?, x: int?("x"), y: int?("y"), coords: coords,
          width: int?("width"), height: int?("height"), fgcolor: @xml["fgcolor"]?, bgcolor: @xml["bgcolor"]?)
      end

      # Every attribute of the current element, with the line it starts on.
      private def attributes : Hash(String, String)
        hash = {} of String => String
        hash["\0line"] = node_line.to_s
        if @xml.move_to_first_attribute
          loop do
            hash[@xml.name] = @xml.value
            break unless @xml.move_to_next_attribute
          end
          @xml.move_to_element
        end
        hash
      end

      private def required(name : String) : String
        @xml[name]? || raise error("<#{@xml.name}> has no #{name} attribute")
      end

      private def required(attrs : Hash(String, String), name : String) : String
        attrs[name]? || raise error("Missing #{name} attribute", attrs)
      end

      private def int?(name : String) : Int32?
        @xml[name]?.try { |text| integer(text, name) }
      end

      private def int!(name : String) : Int32
        integer(required(name), name)
      end

      private def int?(attrs : Hash(String, String), name : String) : Int32?
        attrs[name]?.try { |text| text.to_i? || raise error("#{name} is not an integer: #{text.inspect}", attrs) }
      end

      private def int!(attrs : Hash(String, String), name : String) : Int32
        int?(attrs, name) || raise error("Missing #{name} attribute", attrs)
      end

      private def integer(text : String, name : String) : Int32
        text.strip.to_i? || raise error("#{name} is not an integer: #{text.inspect}")
      end

      private def current_id : String?
        (@entry || @reaction).try { |attrs| attrs["id"]? || attrs["name"]? }
      end

      private def node_line : Int64?
        node = LibXML.xmlTextReaderCurrentNode(@xml.to_unsafe)
        number = node ? LibXML.xmlGetLineNo(node).to_i64 : 0_i64
        number if number > 0
      end

      private def error(message : String) : ParseError
        ParseError.new(message, format: FORMAT_NAME, line_number: node_line, entry_id: current_id)
      end

      # An error about the element whose *attrs* these are, at its start line.
      private def error(message : String, attrs : Hash(String, String)) : ParseError
        ParseError.new(message, format: FORMAT_NAME, line_number: attrs["\0line"]?.try(&.to_i64?),
          entry_id: attrs["id"]? || attrs["name"]?)
      end
    end
  end
end
