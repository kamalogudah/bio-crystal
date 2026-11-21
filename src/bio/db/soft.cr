require "../errors"
require "../io/flat_file"

module Bio
  # GEO SOFT (Simple Omnibus in Text Format) files from NCBI's Gene
  # Expression Omnibus: platform (`GPL`), series (`GSE`) family, sample
  # (`GSM`), and dataset (`GDS`) files.
  #
  # ```
  # soft = Bio::SOFT.read("GSE3457_family.soft.gz")
  # soft.platform["geo_accession"]       # => "GPL2092"
  # soft.platform.values("contributor")  # => ["Jingyi,,Li", "Olga,,Shevchenko", ...]
  # soft.series.values("sample_id").size # => 74
  # sample = soft.samples["GSM77600"]
  # sample["title"]               # => "jst2b2"
  # sample.table.header           # => ["ID_REF", "VALUE"]
  # sample.table.rows[5]["value"] # => "8.19"
  #
  # gds = Bio::SOFT.read("GDS100.soft")
  # gds.subsets["GDS100_7"]["sample_id"] # => "GSM548,GSM543"
  # gds.dataset.table.rows[5]["GSM549"]  # => "0.097"
  #
  # # Large files, one entity at a time:
  # File.open("GSE3457_family.soft") { |file| Bio::SOFT.each_entity(file) { |entity| puts entity.id } }
  # ```
  #
  # ## Layout
  #
  # A SOFT file is a sequence of entities. Each starts with an indicator
  # line `^KIND = id` (`DATABASE`, `PLATFORM`, `SERIES`, `SAMPLE`,
  # `DATASET`, `SUBSET`, or `ANNOTATION`; any upper-case kind is accepted)
  # and holds:
  #
  # * attribute lines `!Kind_key = value`. The key is the text after the
  #   first `_` (`!Platform_contact_zip/postal_code` is
  #   `"contact_zip/postal_code"`); a key that occurs on several lines has
  #   several values, in order (`#values`). Values are single lines; SOFT has
  #   no continuation lines.
  # * column descriptions `#COLUMN = description`;
  # * at most one data table, from `!kind_table_begin` to
  #   `!kind_table_end`: its first line is the tab-separated header and each
  #   following line a row. Cells are split at every tab and kept as written,
  #   so empty cells, including trailing ones, are `""`. A table without
  #   `_table_end` ends at the next entity or the end of the input. Without
  #   `_table_begin`, the first line after the column descriptions starts
  #   the table, as in some older files.
  #
  # An indicator line that repeats an earlier entity's kind and ID starts
  # another section of it, as GDS files repeat `^DATASET` before the table:
  # `SOFT.new` merges the sections (values of a key are appended, and a
  # second table raises), while `.each_entity` yields each section.
  #
  # Blank lines are ignored, as is a UTF-8 byte-order mark. LF and CRLF line
  # endings are accepted, and gzip input is decompressed. Malformed input
  # raises `Bio::ParseError` (format `"SOFT"`) with the line number and the
  # entity: text before the first entity, a line without ` = ` where one is
  # needed, a data row outside a table, or a second table in one entity.
  #
  # ## Unsupported variants
  #
  # MINiML (XML) and the tab-delimited series matrix files
  # (`*_series_matrix.txt`, whose `!Series_*` lines have no `=`) are other
  # formats and raise `Bio::ParseError`. Values are not unquoted or typed:
  # counts, dates, and table cells are `String`s, and `null` cells are
  # `"null"`. SOFT submission files that use the full attribute names
  # without an entity prefix are read, but their keys are the text after the
  # first `_`, as for downloaded files.
  #
  # ## Differences from BioRuby
  #
  # Entities are `Entity` objects rather than hashes with symbol keys; keys
  # are `String`s. `entity[key]` is the first value, and `#values` all of
  # them (BioRuby: a `String` or an `Array`). `#platform`, `#series`,
  # `#database`, `#dataset`, and `Entity#table` raise `KeyError` when
  # absent; their `?` forms give `nil`. `Row#[](name)` ignores case
  # like BioRuby's but raises `KeyError` for an unknown column, and
  # `Row#[]?` gives `nil`. A file can hold several platforms or databases
  # (`#platforms`, `#databases`; BioRuby merged them into one hash). Lines
  # are not stripped, so leading and trailing empty cells are kept. Tables
  # need no `#` description lines. `#each_entity` streams.
  class SOFT
    # Name used for `Bio::ParseError#format`.
    FORMAT_NAME = "SOFT"

    # The data table of an entity.
    class Table
      # The column names, as written.
      getter header : Array(String)
      # The `#` description of each column, by column name.
      getter header_description : Hash(String, String)
      # The data rows.
      getter rows : Array(Row)

      @column_index : Hash(String, Int32)

      def initialize(@header : Array(String), @header_description : Hash(String, String) = {} of String => String,
                     @rows : Array(Row) = [] of Row)
        @column_index = {} of String => Int32
        @header.each_with_index { |name, index| @column_index.put_if_absent(name.downcase, index) }
      end

      # The index of the column named *name*, ignoring case, or `nil`.
      def column_index(name : String) : Int32?
        @column_index[name.downcase]?
      end

      # The cells of the column named *name* (ignoring case), `nil` in rows
      # that are too short. Raises `KeyError` for an unknown column.
      def column(name : String) : Array(String?)
        index = column_index(name) || raise KeyError.new("Unknown column #{name.inspect}")
        @rows.map(&.[index]?)
      end

      # :nodoc:
      def add_row(cells : Array(String)) : Nil
        @rows << Row.new(cells, self)
      end
    end

    # One row of a `Table`.
    struct Row
      include Indexable(String)

      # The cells, as written.
      getter cells : Array(String)

      def initialize(@cells : Array(String), @table : Table)
      end

      # The number of cells.
      def size : Int32
        @cells.size
      end

      def unsafe_fetch(index : Int) : String
        @cells.unsafe_fetch(index)
      end

      # The cell in the column named *name*, ignoring case. Raises
      # `KeyError` for an unknown column or `IndexError` if the row is too
      # short.
      def [](name : String) : String
        index = @table.column_index(name) || raise KeyError.new("Unknown column #{name.inspect}")
        @cells[index]
      end

      # The cell in the column named *name*, ignoring case, or `nil`.
      def []?(name : String) : String?
        @table.column_index(name).try { |index| @cells[index]? }
      end

      # The cells by column name.
      def to_h : Hash(String, String)
        @table.header.zip?(@cells).each_with_object({} of String => String) do |(name, cell), hash|
          hash[name] = cell if cell
        end
      end

      def to_a : Array(String)
        @cells.dup
      end

      def ==(other : Row) : Bool
        @cells == other.cells
      end

      def ==(other : Array) : Bool
        @cells == other
      end
    end

    # One entity: its kind, ID, attributes, and table.
    class Entity
      # The entity kind, such as `"SAMPLE"`.
      getter kind : String
      # The ID on the indicator line, such as `"GSM77600"`.
      getter id : String
      # The attributes, each with its values in order.
      getter attributes : Hash(String, Array(String))
      # The `#` column descriptions, by column name.
      getter column_descriptions : Hash(String, String)
      @table : Table?

      # The data table. Raises `KeyError` if there is none.
      def table : Table
        @table || raise KeyError.new("No table in #{@kind} #{@id}")
      end

      # The data table, or `nil` if there is none.
      def table? : Table?
        @table
      end

      # The line number of the indicator line.
      getter line_number : Int64

      def initialize(@kind : String, @id : String,
                     @attributes : Hash(String, Array(String)) = {} of String => Array(String),
                     @column_descriptions : Hash(String, String) = {} of String => String,
                     @table : Table? = nil, @line_number : Int64 = 1_i64)
      end

      # The first value of *key*. Raises `KeyError` if there is none.
      def [](key : String) : String
        self[key]? || raise KeyError.new("Missing attribute #{key.inspect} in #{@kind} #{@id}")
      end

      # The first value of *key*, or `nil`.
      def []?(key : String) : String?
        @attributes[key]?.try(&.first?)
      end

      # Every value of *key*, in order; empty if there is none.
      def values(key : String) : Array(String)
        @attributes[key]?.try(&.dup) || [] of String
      end

      # Returns `true` if the entity has the attribute *key*.
      def has_key?(key : String) : Bool
        @attributes.has_key?(key)
      end

      # The attribute keys, in order of first appearance.
      def keys : Array(String)
        @attributes.keys
      end

      # :nodoc:
      def table=(@table : Table)
      end

      # :nodoc:
      #
      # Adds the attributes, descriptions, and table of *other*, a later
      # section of the same entity. Raises `Bio::ParseError` if both have a
      # table.
      def merge(other : Entity) : Nil
        other.attributes.each { |key, values| (@attributes[key] ||= [] of String).concat(values) }
        @column_descriptions.merge!(other.column_descriptions)
        if table = other.table?
          if @table
            raise ParseError.new("Second table in one entity", format: FORMAT_NAME,
              line_number: other.line_number, entry_id: @id)
          end
          @table = table
        end
      end
    end

    # Every entity, in file order.
    getter entities : Array(Entity)

    # Reads every entity of *input*, a SOFT text or an `IO` (gzip is
    # decompressed).
    def initialize(input : String | IO)
      @entities = [] of Entity
      seen = {} of {String, String} => Entity
      SOFT.each_entity(input) do |entity|
        if earlier = seen[{entity.kind, entity.id}]?
          earlier.merge(entity)
        else
          seen[{entity.kind, entity.id}] = entity
          @entities << entity
        end
      end
    end

    # Reads the SOFT file at *path*, which may be gzip-compressed.
    def self.read(path : Path | String) : SOFT
      File.open(path, "rb") { |file| new(file) }
    end

    # Yields each entity of *input* as soon as it is complete, holding only
    # that one in memory.
    def self.each_entity(input : String | IO, & : Entity ->) : Nil
      parser = Parser.new
      number = 0_i64
      if input.is_a?(String)
        input.each_line do |line|
          number += 1
          parser.line(line, number).try { |done| yield done }
        end
      else
        io = FlatFile.uncompressed(input)
        begin
          io.each_line do |line|
            number += 1
            parser.line(line, number).try { |done| yield done }
          end
        ensure
          io.close unless io.same?(input)
        end
      end
      parser.finish.try { |done| yield done }
    end

    # The entities of *kind*, by ID.
    def by_kind(kind : String) : Hash(String, Entity)
      @entities.each_with_object({} of String => Entity) do |entity, hash|
        hash[entity.id] = entity if entity.kind == kind
      end
    end

    # The `DATABASE` entities, by ID.
    def databases : Hash(String, Entity)
      by_kind("DATABASE")
    end

    # The first `DATABASE` entity. Raises `KeyError` if there is none.
    def database : Entity
      first("DATABASE")
    end

    # The first `DATABASE` entity, or `nil`.
    def database? : Entity?
      first?("DATABASE")
    end

    # The `PLATFORM` entities, by ID.
    def platforms : Hash(String, Entity)
      by_kind("PLATFORM")
    end

    # The first `PLATFORM` entity. Raises `KeyError` if there is none.
    def platform : Entity
      first("PLATFORM")
    end

    # The first `PLATFORM` entity, or `nil`.
    def platform? : Entity?
      first?("PLATFORM")
    end

    # The first `SERIES` entity. Raises `KeyError` if there is none.
    def series : Entity
      first("SERIES")
    end

    # The first `SERIES` entity, or `nil`.
    def series? : Entity?
      first?("SERIES")
    end

    # The `SAMPLE` entities, by ID.
    def samples : Hash(String, Entity)
      by_kind("SAMPLE")
    end

    # The first `DATASET` entity. Raises `KeyError` if there is none.
    def dataset : Entity
      first("DATASET")
    end

    # The first `DATASET` entity, or `nil`.
    def dataset? : Entity?
      first?("DATASET")
    end

    # The `SUBSET` entities, by ID.
    def subsets : Hash(String, Entity)
      by_kind("SUBSET")
    end

    private def first(kind : String) : Entity
      first?(kind) || raise KeyError.new("No #{kind} entity")
    end

    private def first?(kind : String) : Entity?
      @entities.find(&.kind.==(kind))
    end

    # :nodoc:
    #
    # Line-by-line state of the reader.
    class Parser
      enum State
        Attributes
        Header
        Rows
        Closed
      end

      @entity : Entity? = nil
      @state = State::Attributes

      # Takes one line; returns the previous entity when *line* starts a new
      # one.
      def line(line : String, number : Int64) : Entity?
        line = line.chomp
        line = line.lchop('﻿') if number == 1
        return if line.blank?

        if (@state.header? || @state.rows?) && !line.starts_with?('!') && !line.starts_with?('^')
          return add_row(line)
        end

        case line[0]
        when '^'
          done = finish
          kind, id = split(line[1..], number)
          unless kind.matches?(/\A[A-Z]+\z/)
            raise error("Invalid entity indicator #{kind.inspect}", number)
          end
          @entity = Entity.new(kind, id, line_number: number)
          done
        when '!'
          entity = current(number)
          if table_marker?(line, "_table_begin")
            start_table(entity, number)
          elsif table_marker?(line, "_table_end")
            raise error("Table end without a table", number) unless @state.header? || @state.rows?
            @state = State::Closed
          elsif @state.rows? || @state.header?
            raise error("Attribute line inside a table", number)
          else
            key, value = split(line[1..], number)
            key = key.partition('_')[2] if key.includes?('_')
            (entity.attributes[key] ||= [] of String) << value
          end
          nil
        when '#'
          entity = current(number)
          name, description = split(line[1..], number)
          entity.column_descriptions[name] = description
          nil
        else
          entity = current(number)
          unless @state.attributes? && !entity.column_descriptions.empty?
            raise error("Data row outside a table", number)
          end
          start_table(entity, number)
          add_row(line)
        end
      end

      # Adds *line* to the table as its header or a row.
      private def add_row(line : String) : Nil
        entity = @entity || return
        if table = entity.table?
          table.add_row(line.split('\t'))
        else
          entity.table = Table.new(line.split('\t'), entity.column_descriptions.dup)
          @state = State::Rows
        end
      end

      # Returns the entity being read, if any, and resets.
      def finish : Entity?
        done = @entity
        @entity = nil
        @state = State::Attributes
        done
      end

      private def current(number : Int64) : Entity
        @entity || raise error("Expected an entity indicator line (^KIND = id) first", number)
      end

      private def start_table(entity : Entity, number : Int64) : Nil
        raise error("Second table in one entity", number) unless @state.attributes?
        @state = State::Header
      end

      private def table_marker?(line : String, suffix : String) : Bool
        line.rstrip.downcase.ends_with?(suffix) && !line.includes?('=')
      end

      private def split(text : String, number : Int64) : {String, String}
        key, separator, value = text.partition('=')
        key = key.strip
        if separator.empty? || key.empty?
          raise error("Expected \"key = value\"", number)
        end
        {key, value.strip}
      end

      private def error(message : String, number : Int64) : ParseError
        ParseError.new(message, format: FORMAT_NAME, line_number: number, entry_id: @entity.try(&.id))
      end
    end
  end
end
