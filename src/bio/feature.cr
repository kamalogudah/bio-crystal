require "./read_only"
require "./location"
require "./sequence/dblink"

module Bio
  # An annotated region of a sequence, such as a gene or a CDS, as listed in
  # a GenBank or EMBL feature table.
  #
  # ```
  # cds = Bio::Feature.new("CDS", "join(12..78,134..202)", [
  #   Bio::Feature::Qualifier.new("gene", "mraY"),
  #   Bio::Feature::Qualifier.new("codon_start", "1"),
  #   Bio::Feature::Qualifier.new("db_xref", "GeneID:944771"),
  #   Bio::Feature::Qualifier.new("note", "first"),
  #   Bio::Feature::Qualifier.new("note", "second"),
  #   Bio::Feature::Qualifier.new("pseudo"),
  # ])
  # cds.feature                         # => "CDS"
  # cds["gene"]                         # => "mraY"
  # cds.values("note")                  # => ["first", "second"]
  # cds.has_qualifier?("pseudo")        # => true
  # cds["pseudo"]?                      # => nil
  # cds.db_xrefs.first.database         # => "GeneID"
  # cds.locations.spans.map(&.to_range) # => [11...78, 133...202]
  # ```
  #
  # This is the record that `Bio::Sequence#features` holds.
  #
  # ## Location
  #
  # `position` is the INSDC location text, kept as written (or as
  # `Bio::Locations#to_s` writes it when the feature is built from a
  # `Bio::Locations`). `#locations` parses it into zero-based spans each time
  # it is called, with fuzzy ends, remote accessions, and strands; see
  # `Bio::Locations.parse`. Text that the parser does not support, such as
  # `one-of(...)`, is kept: the feature can still be held and written, and
  # only `#locations` raises `Bio::LocationError`.
  #
  # ## Qualifiers
  #
  # `qualifiers` keeps every qualifier in file order, repeats included:
  # INSDC repeats `/db_xref`, `/note`, `/EC_number`, `/inference`, and others,
  # and their order can matter, so nothing is merged. `#[]?` gives the first
  # value of a name and `#values` all of them. A qualifier without a value
  # (`/pseudo`) has a `nil` value; one with an empty quoted value (`/note=""`)
  # has `""`.
  #
  # A `Feature` is immutable, and `qualifiers` is a read-only `Slice`; the
  # constructor copies the list it is given. `#copy_with` and
  # `#with_qualifier` return changed copies.
  #
  # ## Differences from BioRuby
  #
  # BioRuby's `Feature` has setters and `append` changes it in place; here
  # `#with_qualifier` returns a copy. Its `to_hash` and `[]` are `#to_h` and
  # `#values`, and `#[]?` returns the first value instead of the list.
  # `assoc` (last value wins) is not ported. `locations` parses the position
  # as BioRuby's does. The deprecated `Bio::Features` container is not
  # ported; `Bio::Sequence#features` is a `Slice(Feature)`.
  class Feature
    # A `/name=value` qualifier of a feature.
    #
    # `value` is `nil` for a qualifier without one, such as `/pseudo`, and
    # otherwise the value as INSDC means it: without the surrounding quotes,
    # with `""` inside a quoted value read as one `"`, and with line breaks
    # as the reader leaves them (GenBank and EMBL readers join continuation
    # lines).
    #
    # `quoted?` says whether the value is written in quotes. INSDC fixes it
    # for each qualifier: most values are quoted text, but some are bare
    # numbers, tokens, or parenthesized structures (`/codon_start=1`,
    # `/rpt_type=tandem`, `/anticodon=(pos:34..36,aa:Phe)`, `/citation=[1]`).
    # By default it follows `UNQUOTED`; a reader passes what it read, so a
    # record that differs from the convention is written back as it was.
    #
    # ```
    # Bio::Feature::Qualifier.new("gene", "mraY").to_s             # => "/gene=\"mraY\""
    # Bio::Feature::Qualifier.new("codon_start", "1").to_s         # => "/codon_start=1"
    # Bio::Feature::Qualifier.new("note", %(a "b" c)).to_s         # => "/note=\"a \"\"b\"\" c\""
    # Bio::Feature::Qualifier.new("pseudo").to_s                   # => "/pseudo"
    # Bio::Feature::Qualifier.new("note", "x", quoted: false).to_s # => "/note=x"
    # ```
    struct Qualifier
      # Qualifiers whose values INSDC writes without quotes, from the value
      # formats in the INSDC Feature Table Definition Document: integers
      # (`/codon_start`, `/transl_table`, `/number`, `/estimated_length`),
      # citations (`/citation=[1]`), tokens (`/direction`, `/rpt_type`,
      # `/mod_base`, `/compare`), and locations or parenthesized structures
      # (`/anticodon`, `/transl_except`, `/rpt_unit_range`, `/tag_peptide`,
      # `/codon`).
      UNQUOTED = Set{
        "anticodon", "citation", "codon", "codon_start", "compare", "direction",
        "estimated_length", "mod_base", "number", "rpt_type", "rpt_unit_range",
        "tag_peptide", "transl_except", "transl_table",
      }

      # The qualifier name, without the `/`, for example `"gene"`.
      getter qualifier : String

      # The value, or `nil` for a qualifier without one.
      getter value : String?

      # Whether the value is written in quotes. Always `false` without a value.
      getter? quoted : Bool

      # Creates the qualifier `/qualifier=value`, or `/qualifier` when *value*
      # is `nil`. *quoted* defaults to whether `UNQUOTED` lacks *qualifier*.
      def initialize(@qualifier : String, @value : String? = nil, *,
                     quoted : Bool = !UNQUOTED.includes?(qualifier))
        @quoted = quoted && !@value.nil?
      end

      def_equals_and_hash @qualifier, @value, @quoted

      # The same as `qualifier`.
      def name : String
        @qualifier
      end

      # Returns `true` for a qualifier written without a value, like `/pseudo`.
      def flag? : Bool
        @value.nil?
      end

      # Writes the qualifier as one line of INSDC text: `/name`, `/name=value`,
      # or `/name="value"` with each `"` in the value doubled. Writers that
      # wrap lines start from this text.
      def to_s(io : IO) : Nil
        io << '/' << @qualifier
        value = @value || return
        io << '='
        if @quoted
          io << '"'
          value.each_char { |char| char == '"' ? io << %("") : io << char }
          io << '"'
        else
          io << value
        end
      end
    end

    # The feature key, for example `"gene"`, `"CDS"`, or `"source"`.
    getter feature : String

    # The INSDC location text, for example `"complement(<1..>300)"`.
    getter position : String

    # The qualifiers, in file order.
    getter qualifiers : Slice(Qualifier)

    # Creates a feature with the location text *position*. The text is not
    # parsed here; `#locations` parses it.
    def initialize(@feature : String, @position : String,
                   qualifiers : Enumerable(Qualifier) = Slice(Qualifier).empty)
      @qualifiers = Bio.read_only(qualifiers)
    end

    # Creates a feature at *locations*, whose INSDC text becomes `position`.
    #
    # ```
    # gene = Bio::Feature.new("gene", Bio::Locations.new(Bio::Location.new(Bio::Span.new(0, 9))))
    # gene.position # => "1..9"
    # ```
    def initialize(feature : String, locations : Locations,
                   qualifiers : Enumerable(Qualifier) = Slice(Qualifier).empty)
      initialize(feature, locations.to_s, qualifiers)
    end

    def_equals_and_hash @feature, @position, @qualifiers

    # Returns a copy with the given fields replaced.
    def copy_with(feature : String = @feature, position : String | Locations = @position,
                  qualifiers : Enumerable(Qualifier) = @qualifiers) : Feature
      Feature.new(feature, position.to_s, qualifiers)
    end

    # Returns a copy with *qualifier* added after the existing qualifiers.
    def with_qualifier(qualifier : Qualifier) : Feature
      copy_with(qualifiers: @qualifiers.to_a << qualifier)
    end

    # :ditto:
    def with_qualifier(name : String, value : String? = nil) : Feature
      with_qualifier(Qualifier.new(name, value))
    end

    # Parses `position`. See `Bio::Locations.parse` for *topology* and
    # *sequence_length*; `Bio::Sequence#locations_of` passes the record's.
    #
    # Raises `Bio::LocationError` if `position` is malformed or uses syntax
    # the parser does not support.
    def locations(*, topology : Topology = Topology::Linear, sequence_length : Int? = nil) : Locations
      Locations.parse(@position, topology: topology, sequence_length: sequence_length)
    end

    # Yields each qualifier in order.
    def each(& : Qualifier ->) : Nil
      @qualifiers.each { |qualifier| yield qualifier }
    end

    # Yields each qualifier named *name*, in order.
    def each(name : String, & : Qualifier ->) : Nil
      @qualifiers.each { |qualifier| yield qualifier if qualifier.qualifier == name }
    end

    # Returns `true` if a qualifier named *name* is present, with or without a
    # value.
    def has_qualifier?(name : String) : Bool
      @qualifiers.any? { |qualifier| qualifier.qualifier == name }
    end

    # Returns the value of the first qualifier named *name*, or `nil` if there
    # is none or it has no value. Use `#has_qualifier?` to tell them apart.
    def []?(name : String) : String?
      @qualifiers.find { |qualifier| qualifier.qualifier == name }.try(&.value)
    end

    # Returns the value of the first qualifier named *name*.
    #
    # Raises `KeyError` if there is no such qualifier or it has no value.
    def [](name : String) : String
      self[name]? || raise KeyError.new("Feature #{@feature} has no value for qualifier /#{name}")
    end

    # Returns the values of every qualifier named *name*, in order, without
    # the `nil` of qualifiers that have none. Empty if there are none.
    def values(name : String) : Array(String)
      values = [] of String
      each(name) { |qualifier| qualifier.value.try { |value| values << value } }
      values
    end

    # Groups the values by qualifier name: names in order of first appearance,
    # values in file order, `nil` for a qualifier without a value.
    #
    # ```
    # Bio::Feature.new("gene", "1..9", [
    #   Bio::Feature::Qualifier.new("note", "a"),
    #   Bio::Feature::Qualifier.new("pseudo"),
    #   Bio::Feature::Qualifier.new("note", "b"),
    # ]).to_h # => {"note" => ["a", "b"], "pseudo" => [nil]}
    # ```
    def to_h : Hash(String, Array(String?))
      hash = {} of String => Array(String?)
      @qualifiers.each { |qualifier| (hash[qualifier.qualifier] ||= [] of String?) << qualifier.value }
      hash
    end

    # The `/db_xref` qualifiers as database links, in order: `"taxon:9606"`
    # is `DBLink.new("taxon", "9606")`. See `Bio::Sequence::DBLink.from_db_xref`.
    #
    # Raises `ArgumentError` for a `/db_xref` without a value or without a
    # `database:identifier` value.
    def db_xrefs : Array(Sequence::DBLink)
      links = [] of Sequence::DBLink
      each("db_xref") do |qualifier|
        value = qualifier.value || raise ArgumentError.new("Feature #{@feature} has a /db_xref without a value")
        links << Sequence::DBLink.from_db_xref(value)
      end
      links
    end
  end
end
