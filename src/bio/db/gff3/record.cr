module Bio::GFF3
  # One `tag=value` pair of a feature line's attribute column, unescaped.
  #
  # `values` holds the comma-separated values in order, so `Parent=a,b` is
  # one attribute with two values. A tag repeated on a line
  # (`Parent=a;Parent=b`) is two attributes; `Record#values` reads both
  # forms the same.
  #
  # ```
  # attribute = Bio::GFF3::Attribute.new("Alias", ["CEN1", "test;0001"])
  # attribute.value # => "CEN1"
  # ```
  struct Attribute
    # The tag, for example `"ID"` or `"Parent"`.
    getter tag : String

    # The values in order; never empty. `Note=` has the one value `""`.
    getter values : Slice(String)

    # Raises `ArgumentError` if *tag* or *values* is empty.
    def initialize(@tag : String, values : Enumerable(String))
      raise ArgumentError.new("A GFF3 attribute needs a tag") if @tag.empty?
      @values = Bio.read_only(values)
      raise ArgumentError.new("GFF3 attribute #{@tag} needs at least one value") if @values.empty?
    end

    # Creates an attribute with the single *value*.
    def self.new(tag : String, value : String) : Attribute
      new(tag, [value])
    end

    def_equals_and_hash @tag, @values

    # The first value.
    def value : String
      @values.first
    end
  end

  # One value of a `Target` attribute: the region of another sequence that a
  # feature (typically an alignment) matches.
  #
  # GFF3 writes it as `target_id start end [strand]`, one-based and closed;
  # `span` holds it zero-based and half-open. A `Target` without a strand
  # has `Bio::Strand::Unstranded`.
  #
  # ```
  # target = Bio::GFF3::Target.parse("EST 23 1 21 -")
  # target.target_id     # => "EST 23"
  # target.span.to_range # => 0...21
  # target.span.strand   # => Bio::Strand::Reverse
  # ```
  struct Target
    # The identifier of the target sequence, unescaped.
    getter target_id : String

    # The matched region of the target, in zero-based, half-open coordinates.
    getter span : Span

    # Raises `ArgumentError` if *target_id* is empty or *span* is empty or
    # remote.
    def initialize(@target_id : String, @span : Span)
      raise ArgumentError.new("A GFF3 Target needs an identifier") if @target_id.empty?
      raise ArgumentError.new("A GFF3 Target cannot be empty") if @span.empty?
      raise ArgumentError.new("A GFF3 Target cannot have an accession") if @span.remote?
    end

    def_equals_and_hash @target_id, @span

    # Parses one unescaped `Target` value, `target_id start end [strand]`.
    #
    # The fields are taken from the end, so a *target_id* with spaces (escaped
    # as `%20` in the file) reads whole. The strand is `+` or `-`.
    #
    # Raises `ArgumentError` if the value is malformed or start is after end.
    def self.parse(value : String) : Target
      parse?(value) || raise ArgumentError.new(
        "Expected a GFF3 Target of the form \"target_id start end [strand]\", got #{value.inspect}")
    end

    # Like `.parse`, but returns `nil` for a malformed value.
    def self.parse?(value : String) : Target?
      words = value.split(' ', remove_empty: true)
      strand = case words.last?
               when "+" then Strand::Forward
               when "-" then Strand::Reverse
               end
      words.pop if strand
      return if words.size < 3

      last = GFF3.parse_position(words.pop.to_slice) || return
      first = GFF3.parse_position(words.pop.to_slice) || return
      return if first > last
      new(words.join(' '), Span.from_one_based(first, last, strand: strand || Strand::Unstranded))
    end
  end

  # One GFF3 feature line.
  #
  # ```
  # line = "ctg123\tsrc\tCDS\t456\t788\t1e-10\t-\t2\tID=cds1;Parent=mrna1,mrna2;Note=a%3Bb"
  # record = Bio::GFF3::Reader.new(IO::Memory.new("##gff-version 3\n#{line}\n")).first
  # record.seqid               # => "ctg123"
  # record.span.to_range       # => 455...788
  # record.strand              # => Bio::Strand::Reverse
  # record.score               # => 1.0e-10
  # record.phase               # => 2
  # record.id                  # => "cds1"
  # record.parent_ids          # => ["mrna1", "mrna2"]
  # record["Note"]?            # => "a;b"
  # record.to_feature.position # => "complement(456..788)"
  # ```
  #
  # Columns and attributes are unescaped (see `Bio::GFF3`), and `.` columns
  # are `nil`. The start and end columns are held as `span`, zero-based and
  # half-open, with the strand column as its strand. `line_number` and
  # `byte_offset` say where a reader found the line, for errors that
  # `Block` raises later.
  #
  # A `Record` is immutable: `attributes` and `targets` are read-only
  # `Slice`s, and it owns its strings.
  #
  # ## Differences from BioRuby
  #
  # BioRuby's `Bio::GFF::GFF3::Record` has setters, one-based `start` and
  # `end`, a strand `String`, and attributes as `[tag, value]` pairs with
  # one pair per comma-separated value. Here a record is immutable, the
  # coordinates are a `Bio::Span`, the strand a `Bio::Strand`, and a
  # comma-separated list is one `Attribute`. `Target` values are parsed into
  # `#targets`, and `Gap` stays text.
  class Record
    # The landmark the coordinates refer to, for example a chromosome.
    getter seqid : String

    # The program or database that made the feature, or `nil` for `.`.
    getter source : String?

    # The feature type, a Sequence Ontology term or accession such as `"gene"`.
    getter type : String

    # The start and end columns, zero-based and half-open, with the strand.
    getter span : Span

    # The score, or `nil` for `.`.
    getter score : Float64?

    # The phase, `0` to `2`, or `nil` for `.`.
    getter phase : Int32?

    # The attributes, in line order.
    getter attributes : Slice(Attribute)

    # The `Target` values, parsed.
    getter targets : Slice(Target)

    # The 1-based line the record was read from, or `nil` if it was built.
    getter line_number : Int64?

    # The 0-based offset of the line's first byte in the input, or `nil`.
    getter byte_offset : Int64?

    delegate start, stop, strand, size, to: @span

    # Creates a record. `Target` values among *attributes* are parsed into
    # `#targets`.
    #
    # Raises `ArgumentError` if *seqid* or *type* is empty, *span* is empty
    # or remote, *phase* is not `0` to `2`, or a `Target` value is malformed.
    def initialize(@seqid : String, @type : String, @span : Span, *, @source : String? = nil,
                   @score : Float64? = nil, @phase : Int32? = nil,
                   attributes : Enumerable(Attribute) = Slice(Attribute).empty,
                   @line_number : Int64? = nil, @byte_offset : Int64? = nil)
      raise ArgumentError.new("A GFF3 record needs a seqid") if @seqid.empty?
      raise ArgumentError.new("A GFF3 record needs a type") if @type.empty?
      raise ArgumentError.new("A GFF3 record cannot be empty") if @span.empty?
      raise ArgumentError.new("A GFF3 record cannot have an accession") if @span.remote?
      if (phase = @phase) && !(0 <= phase <= 2)
        raise ArgumentError.new("Invalid GFF3 phase #{phase}: must be 0, 1, or 2")
      end
      @attributes = Bio.read_only(attributes)
      targets = [] of Target
      each_value("Target") { |value| targets << Target.parse(value) }
      @targets = Bio.read_only(targets)
    end

    # :nodoc:
    #
    # Creates a record from fields the reader has already checked.
    def initialize(@seqid : String, @source : String?, @type : String, @span : Span, @score : Float64?,
                   @phase : Int32?, @attributes : Slice(Attribute), @targets : Slice(Target),
                   @line_number : Int64?, @byte_offset : Int64?)
    end

    # Records are equal when their columns are; where they were read is not
    # compared.
    def_equals_and_hash @seqid, @source, @type, @span, @score, @phase, @attributes

    # Yields every value of every attribute tagged *tag*, in order.
    def each_value(tag : String, & : String ->) : Nil
      @attributes.each do |attribute|
        attribute.values.each { |value| yield value } if attribute.tag == tag
      end
    end

    # Returns every value of the attributes tagged *tag*, in order; empty if
    # there are none.
    def values(tag : String) : Array(String)
      values = [] of String
      each_value(tag) { |value| values << value }
      values
    end

    # Returns the first value tagged *tag*, or `nil`.
    def []?(tag : String) : String?
      each_value(tag) { |value| return value }
      nil
    end

    # Returns the first value tagged *tag*.
    #
    # Raises `KeyError` if there is none.
    def [](tag : String) : String
      self[tag]? || raise KeyError.new("GFF3 record has no #{tag} attribute")
    end

    # Returns `true` if an attribute is tagged *tag*.
    def has_attribute?(tag : String) : Bool
      @attributes.any? { |attribute| attribute.tag == tag }
    end

    # Groups the values by tag: tags in order of first appearance, values in
    # order.
    def to_h : Hash(String, Array(String))
      hash = {} of String => Array(String)
      @attributes.each { |attribute| (hash[attribute.tag] ||= [] of String).concat(attribute.values) }
      hash
    end

    # The `ID`, or `nil`. Lines sharing it are one `Feature`.
    def id : String?
      self["ID"]?
    end

    # The `Name`, or `nil`.
    def name : String?
      self["Name"]?
    end

    # The `Parent` IDs, in order.
    def parent_ids : Array(String)
      values("Parent")
    end

    # The `Derives_from` IDs, in order.
    def derives_from_ids : Array(String)
      values("Derives_from")
    end

    # Returns `true` if `Is_circular` is `true`.
    def circular? : Bool
      self["Is_circular"]? == "true"
    end

    # The INSDC location of this line alone: `a..b`, a single base `a`, and
    # `complement(...)` on the reverse strand.
    def locations : Locations
      Locations.new(Record.location(@span))
    end

    # Converts the line to a `Bio::Feature`: the type as key, `#locations` as
    # position, and one quoted qualifier per attribute value. See
    # "Conversion" in `Bio::GFF3`.
    def to_feature : Bio::Feature
      Bio::Feature.new(@type, locations, Record.qualifiers(@attributes))
    end

    # :nodoc:
    def self.location(span : Span) : Location
      strand = span.strand.reverse? ? Strand::Reverse : Strand::Forward
      span = span.copy_with(strand: strand) unless strand == span.strand
      Location.new(span, span.size == 1 ? Location::Kind::Base : Location::Kind::Range)
    end

    # :nodoc:
    def self.qualifiers(attributes : Enumerable(Attribute)) : Array(Bio::Feature::Qualifier)
      qualifiers = [] of Bio::Feature::Qualifier
      attributes.each do |attribute|
        attribute.values.each { |value| qualifiers << Bio::Feature::Qualifier.new(attribute.tag, value, quoted: true) }
      end
      qualifiers
    end

    def inspect(io : IO) : Nil
      io << "#<Bio::GFF3::Record " << @seqid << ' ' << @type << ' '
      first, last = @span.to_one_based
      io << first << ".." << last << ' ' << @span.strand.symbol
      if id = self.id
        io << " ID=" << id
      end
      io << '>'
    end
  end
end
