require "../../errors"
require "../../read_only"
require "./coordinate"

module Bio
  class PDB
    # The name used for `Bio::ParseError#format`.
    FORMAT_NAME = "PDB"

    # One record of a PDB file: a line, or a line and its continuation
    # lines, read by the column layout of its record type.
    #
    # ```
    # header = Bio::PDB::Record.parse_line("HEADER    PLANT PROTEIN                           30-APR-81   1CRN").as(Bio::PDB::Record::HEADER)
    # header.classification # => "PLANT PROTEIN"
    # header.dep_date       # => "30-APR-81"
    # header.id_code        # => "1CRN"
    # ```
    #
    # Each record type is a subclass named after it (`Record::HEADER`,
    # `Record::SEQRES`, ...), with a getter for each field. The fields and
    # columns are those of BioRuby's `Bio::PDB::Record` definitions (PDB
    # format 2.3), except that text and lists run to the columns of format
    # 3.3, which current files use: `TITLE` and `COMPND` to column 80;
    # `SOURCE`, `KEYWDS`, `EXPDTA`, `AUTHOR`, `CAVEAT`, `JRNL`, and remark text
    # to 79; and `OBSLTE` and `SPRSDE` with a ninth ID code. (BioRuby stops at
    # column 70, so it cuts 1CRN's title to `"...AT ATOMIC RESOLUTIO"`.) The
    # format 2.3 identification columns 73-80 are not supported. Getters are
    # the BioRuby field names in snake case (`idCode` is `id_code`,
    # `initSeqNum` is `init_seq_num`, `iCode` and `ICode` are `i_code`, `U11`
    # is `u11`).
    # `JRNL` sub-records are `Record::Jrnl::AUTH`, `::TITL`, `::EDIT`,
    # `::REF`, `::PUBL`, `::REFN`, and `::Default` (any other, such as
    # `PMID` and `DOI`); `REMARK 1` sub-records are `Record::Remark1::*`,
    # `REMARK 2` lines `Record::Remark2::ANGSTROMS`, `::NOT_APPLICABLE`, or
    # `::Default`, and other remarks `Record::RemarkN`. `END` is
    # `Record::End`, and any unknown record `Record::Default`.
    #
    # Field values are typed:
    #
    # * integers are `Int32?` and reals `Float64?`, `nil` when the columns
    #   are blank;
    # * text is `String?`, stripped, `nil` when blank;
    # * a field given in several column ranges (the residue names of
    #   `SEQRES`, the serial numbers of `CONECT`) is an `Array` of its
    #   non-blank values;
    # * lists are `Array(String)`: `KEYWDS` and `AUTHOR` split at commas,
    #   `EXPDTA` at semicolons, and `COMPND` and `SOURCE` as
    #   `{token, value}` pairs split at semicolons and then at the first
    #   colon.
    #
    # Records with a continuation column (`TITLE`, `COMPND`, `HETNAM`, ...)
    # absorb the lines that follow with the same record type and a
    # continuation number of 2 or more, as BioRuby does. Text continues by
    # appending each line's text with trailing blanks removed (a leading
    # blank on a continuation line keeps the words apart), and a value
    # equal to the text so far is not appended again, so a `HETNAM`
    # continuation does not repeat its `het_id`. The `JRNL` and `REMARK 1`
    # title, editor, publication, and journal name fields, whose
    # continuation lines start without a blank, are joined with one space,
    # or with none after a line ending in `-` (BioRuby joins them with the
    # padding of each line). Lists are split after the text is joined. A
    # field in several ranges collects the values of every line. Other
    # numeric fields keep the first line's value.
    #
    # A non-blank numeric field that is not a number raises
    # `Bio::ParseError` with format `PDB`, the line number, and the entry ID
    # (the `HEADER` ID code) once known.
    abstract class Record
      # The record name: columns 1-6, stripped (`"HEADER"`, `"REMARK"`).
      getter record_name : String

      # The lines of the record: its first line and any continuation lines.
      getter lines : Slice(String)

      # The line number of each of `lines`.
      getter line_numbers : Slice(Int64)

      def initialize(@record_name : String, lines : Enumerable(String), line_numbers : Enumerable(Int64))
        @lines = Bio.read_only(lines)
        @line_numbers = Bio.read_only(line_numbers)
      end

      # The same as `#lines`.
      def original_data : Slice(String)
        @lines
      end

      # The same as `#record_name`.
      def record_type : String
        @record_name
      end

      # The line number of the record's first line.
      def line_number : Int64
        @line_numbers.first? || 0_i64
      end

      # The columns (0-based) holding the continuation number of this
      # record type, or `nil` if it does not continue.
      def self.continuation : Range(Int32, Int32)?
        nil
      end

      # Returns `true` if records of this type can continue on more lines.
      def continue? : Bool
        !self.class.continuation.nil?
      end

      # :nodoc:
      def self.parse(record_name : String, lines : Array(String), line_numbers : Array(Int64), entry_id : String?) : Record
        raise NotImplementedError.new("#{self}.parse")
      end

      def ==(other : Record) : Bool
        self.class == other.class && @lines == other.lines
      end

      def hash(hasher)
        hasher = self.class.hash(hasher)
        @lines.hash(hasher)
      end

      def inspect(io : IO) : Nil
        io << "#<" << self.class << ' ' << @lines.first?.inspect << '>'
      end

      # The record name of *line*: columns 1-6, stripped.
      def self.record_name_of(line : String) : String
        line[0, Math.min(6, line.size)].strip
      end

      # Reads *line* as one record of the type it names (see
      # `.record_class`), without continuation lines.
      def self.parse_line(line : String, line_number : Int64 = 1_i64, entry_id : String? = nil) : Record
        record_class(line).parse(record_name_of(line), [line], [line_number], entry_id)
      end

      # The record type of *line*, chosen as BioRuby chooses it: by record
      # name; `JRNL` by sub-record (columns 13-16); `REMARK` by remark number
      # (columns 8-10) and, for `REMARK 1`, sub-record, and for `REMARK 2`, by
      # whether it gives a resolution in angstroms.
      def self.record_class(line : String) : Record.class
        name = record_name_of(line)
        DEFINITIONS[name]?.try { |klass| return klass }
        case name
        when "JRNL"
          Jrnl::DEFINITIONS[Fields.column(line, 13, 16).to_s.strip]? || Jrnl::Default
        when "REMARK"
          case Fields.lenient_int(Fields.column(line, 8, 10))
          when 1
            Remark1::DEFINITIONS[Fields.column(line, 13, 16).to_s.strip]? || Remark1::Default
          when 2
            if Fields.column(line, 29, 38) == "ANGSTROMS." || Fields.column(line, 32, 41) == "ANGSTROMS."
              Remark2::ANGSTROMS
            elsif Fields.column(line, 23, 38) == " NOT APPLICABLE."
              Remark2::NOT_APPLICABLE
            else
              Remark2::Default
            end
          else
            RemarkN
          end
        else
          Default
        end
      end

      # :nodoc:
      #
      # Column extraction and typed field values shared by the record types.
      # Columns are 1-based and inclusive, as the PDB format documents them.
      module Fields
        extend self

        # Columns *from* to *to* of *line*, or `nil` if the line ends before
        # *from*. Shorter at the end of a short line.
        def column(line : String, from : Int32, to : Int32) : String?
          return nil if line.size < from
          line[from - 1, to - from + 1]
        end

        # The leading integer of *text*, 0 if there is none, as Ruby's
        # `String#to_i` reads it. Only used to choose record types.
        def lenient_int(text : String?) : Int32
          text.try(&.strip.match(/\A[-+]?\d+/)).try(&.[0].to_i?) || 0
        end

        def text(lines : Array(String), spans : Array({Int32, Int32}), line_numbers : Array(Int64), entry_id : String?) : String?
          from, to = spans[0]
          value = column(lines[0], from, to).try(&.rstrip) || ""
          lines.each(within: 1..) do |line|
            piece = column(line, from, to)
            next if piece.nil? || piece.blank?
            piece = piece.rstrip
            value += piece unless piece == value
          end
          value.strip.presence
        end

        # Text whose continuation lines start without a blank (`JRNL TITL`):
        # each line's text is joined with one space, or with none after a
        # line ending in `-`.
        def ltext(lines : Array(String), spans : Array({Int32, Int32}), line_numbers : Array(Int64), entry_id : String?) : String?
          from, to = spans[0]
          value = ""
          lines.each do |line|
            piece = column(line, from, to).try(&.strip)
            next if piece.nil? || piece.empty?
            value = value.empty? || value.ends_with?('-') ? value + piece : "#{value} #{piece}"
          end
          value.presence
        end

        def texts(lines : Array(String), spans : Array({Int32, Int32}), line_numbers : Array(Int64), entry_id : String?) : Array(String)
          lines.flat_map do |line|
            spans.compact_map { |(from, to)| column(line, from, to).try(&.strip).presence }
          end
        end

        def int(lines : Array(String), spans : Array({Int32, Int32}), line_numbers : Array(Int64), entry_id : String?) : Int32?
          from, to = spans[0]
          number(column(lines[0], from, to), from, to, line_numbers[0], entry_id, &.to_i?)
        end

        def ints(lines : Array(String), spans : Array({Int32, Int32}), line_numbers : Array(Int64), entry_id : String?) : Array(Int32)
          lines.each_with_index.flat_map do |line, i|
            spans.compact_map { |(from, to)| number(column(line, from, to), from, to, line_numbers[i], entry_id, &.to_i?) }
          end.to_a
        end

        def real(lines : Array(String), spans : Array({Int32, Int32}), line_numbers : Array(Int64), entry_id : String?) : Float64?
          from, to = spans[0]
          number(column(lines[0], from, to), from, to, line_numbers[0], entry_id, &.to_f?)
        end

        def reals(lines : Array(String), spans : Array({Int32, Int32}), line_numbers : Array(Int64), entry_id : String?) : Array(Float64)
          lines.each_with_index.flat_map do |line, i|
            spans.compact_map { |(from, to)| number(column(line, from, to), from, to, line_numbers[i], entry_id, &.to_f?) }
          end.to_a
        end

        def list(lines : Array(String), spans : Array({Int32, Int32}), line_numbers : Array(Int64), entry_id : String?) : Array(String)
          split(joined(lines, spans), ',')
        end

        def slist(lines : Array(String), spans : Array({Int32, Int32}), line_numbers : Array(Int64), entry_id : String?) : Array(String)
          split(joined(lines, spans), ';')
        end

        def spec(lines : Array(String), spans : Array({Int32, Int32}), line_numbers : Array(Int64), entry_id : String?) : Array({String, String?})
          split(joined(lines, spans), ';').map do |item|
            token, colon, value = item.partition(':')
            {token.strip, colon.empty? ? nil : value.strip}
          end
        end

        # The text of every line in the first span, trailing blanks removed,
        # joined.
        private def joined(lines : Array(String), spans : Array({Int32, Int32})) : String
          from, to = spans[0]
          lines.join { |line| column(line, from, to).try(&.rstrip) }
        end

        private def split(text : String, separator : Char) : Array(String)
          text.split(separator).map(&.strip).reject(&.empty?)
        end

        # :nodoc:
        def number(text : String?, from : Int32, to : Int32, line_number : Int64, entry_id : String?, & : String -> T?) : T? forall T
          return nil if text.nil? || text.blank?
          yield(text.strip) || raise ParseError.new("Expected a number in columns #{from}-#{to}, found #{text.strip.inspect}",
            format: FORMAT_NAME, line_number: line_number, entry_id: entry_id)
        end
      end

      # Defines the record type *name* with *fields*, each
      # `{first_column, last_column, kind, :name}`. Kinds are `:int`,
      # `:real`, `:text`, `:ltext` (text joined with spaces), `:list` (comma-separated), `:slist`
      # (semicolon-separated), and `:spec` (`token: value` pairs). A name
      # given in several ranges is an array of the values. *continuation*
      # is the 0-based range of the continuation number, if any.
      macro define(name, *fields, continuation = nil, parent = ::Bio::PDB::Record)
        class {{name.id}} < {{parent}}
          {% names = [] of Nil %}
          {% kinds = {} of Nil => Nil %}
          {% spans = {} of Nil => Nil %}
          {% for field in fields %}
            {% key = field[3].id.stringify %}
            {% if spans[key] %}
              {% spans[key] << {field[0], field[1]} %}
            {% else %}
              {% names << key %}
              {% kinds[key] = field[2] %}
              {% spans[key] = [{field[0], field[1]}] %}
            {% end %}
          {% end %}

          {% if continuation %}
            def self.continuation : Range(Int32, Int32)?
              {{continuation}}
            end
          {% end %}

          {% for key in names %}
            {% kind = kinds[key] %}
            {% multi = spans[key].size > 1 %}
            {% if kind == :int %}
              getter {{key.id}} : {{multi ? "Array(Int32)".id : "Int32?".id}}
            {% elsif kind == :real %}
              getter {{key.id}} : {{multi ? "Array(Float64)".id : "Float64?".id}}
            {% elsif kind == :text || kind == :ltext %}
              getter {{key.id}} : {{multi ? "Array(String)".id : "String?".id}}
            {% elsif kind == :spec %}
              getter {{key.id}} : Array({String, String?})
            {% else %}
              getter {{key.id}} : Array(String)
            {% end %}
          {% end %}

          def initialize(record_name : String, lines : Array(String), line_numbers : Array(Int64), entry_id : String?)
            super(record_name, lines, line_numbers)
            {% for key in names %}
              {% kind = kinds[key] %}
              {% multi = spans[key].size > 1 %}
              {% reader = kind.id.stringify %}
              {% if multi && (kind == :int || kind == :real || kind == :text) %}
                {% reader = reader + "s" %}
              {% end %}
              @{{key.id}} = ::Bio::PDB::Record::Fields.{{reader.id}}(lines, {{spans[key]}} of {Int32, Int32}, line_numbers, entry_id)
            {% end %}
          end

          def self.parse(record_name : String, lines : Array(String), line_numbers : Array(Int64), entry_id : String?) : ::Bio::PDB::Record
            new(record_name, lines, line_numbers, entry_id)
          end
        end
      end

      define HEADER,
        {11, 50, :text, :classification},
        {51, 59, :text, :dep_date},
        {63, 66, :text, :id_code}

      define OBSLTE,
        {12, 20, :text, :rep_date},
        {22, 25, :text, :id_code},
        {32, 35, :text, :r_id_code}, {37, 40, :text, :r_id_code}, {42, 45, :text, :r_id_code},
        {47, 50, :text, :r_id_code}, {52, 55, :text, :r_id_code}, {57, 60, :text, :r_id_code},
        {62, 65, :text, :r_id_code}, {67, 70, :text, :r_id_code}, {72, 75, :text, :r_id_code},
        continuation: 8..9

      define TITLE, {11, 80, :text, :title}, continuation: 8..9

      define CAVEAT,
        {12, 15, :text, :id_code},
        {20, 79, :text, :comment},
        continuation: 8..9

      define COMPND, {11, 80, :spec, :compound}, continuation: 8..9

      define SOURCE, {11, 79, :spec, :src_name}, continuation: 8..9

      define KEYWDS, {11, 79, :list, :keywds}, continuation: 8..9

      define EXPDTA, {11, 79, :slist, :technique}, continuation: 8..9

      define AUTHOR, {11, 79, :list, :author_list}, continuation: 8..9

      define REVDAT,
        {8, 10, :int, :mod_num},
        {14, 22, :text, :mod_date},
        {24, 28, :text, :mod_id},
        {32, 32, :int, :mod_type},
        {40, 45, :text, :record}, {47, 52, :text, :record}, {54, 59, :text, :record}, {61, 66, :text, :record},
        continuation: 10..11

      define SPRSDE,
        {12, 20, :text, :sprsde_date},
        {22, 25, :text, :id_code},
        {32, 35, :text, :s_id_code}, {37, 40, :text, :s_id_code}, {42, 45, :text, :s_id_code},
        {47, 50, :text, :s_id_code}, {52, 55, :text, :s_id_code}, {57, 60, :text, :s_id_code},
        {62, 65, :text, :s_id_code}, {67, 70, :text, :s_id_code}, {72, 75, :text, :s_id_code},
        continuation: 8..9

      define DBREF,
        {8, 11, :text, :id_code},
        {13, 13, :text, :chain_id},
        {15, 18, :int, :seq_begin},
        {19, 19, :text, :insert_begin},
        {21, 24, :int, :seq_end},
        {25, 25, :text, :insert_end},
        {27, 32, :text, :database},
        {34, 41, :text, :db_accession},
        {43, 54, :text, :db_id_code},
        {56, 60, :int, :dbseq_begin},
        {61, 61, :text, :idbns_beg},
        {63, 67, :int, :dbseq_end},
        {68, 68, :text, :dbins_end}

      define SEQADV,
        {8, 11, :text, :id_code},
        {13, 15, :text, :res_name},
        {17, 17, :text, :chain_id},
        {19, 22, :int, :seq_num},
        {23, 23, :text, :i_code},
        {25, 28, :text, :database},
        {30, 38, :text, :db_id_code},
        {40, 42, :text, :db_res},
        {44, 48, :int, :db_seq},
        {50, 70, :text, :conflict}

      define SEQRES,
        {12, 12, :text, :chain_id},
        {14, 17, :int, :num_res},
        {20, 22, :text, :res_name}, {24, 26, :text, :res_name}, {28, 30, :text, :res_name},
        {32, 34, :text, :res_name}, {36, 38, :text, :res_name}, {40, 42, :text, :res_name},
        {44, 46, :text, :res_name}, {48, 50, :text, :res_name}, {52, 54, :text, :res_name},
        {56, 58, :text, :res_name}, {60, 62, :text, :res_name}, {64, 66, :text, :res_name},
        {68, 70, :text, :res_name},
        continuation: 7..9

      define MODRES,
        {8, 11, :text, :id_code},
        {13, 15, :text, :res_name},
        {17, 17, :text, :chain_id},
        {19, 22, :int, :seq_num},
        {23, 23, :text, :i_code},
        {25, 27, :text, :std_res},
        {30, 70, :text, :comment}

      define HET,
        {8, 10, :text, :het_id},
        {13, 13, :text, :chain_id},
        {14, 17, :int, :seq_num},
        {18, 18, :text, :i_code},
        {21, 25, :int, :num_het_atoms},
        {31, 70, :text, :text}

      define HETNAM,
        {12, 14, :text, :het_id},
        {16, 70, :text, :text},
        continuation: 8..9

      define HETSYN,
        {12, 14, :text, :het_id},
        {16, 70, :slist, :het_synonyms},
        continuation: 8..9

      define FORMUL,
        {9, 10, :int, :comp_num},
        {13, 15, :text, :het_id},
        {17, 18, :int, :continuation},
        {19, 19, :text, :asterisk},
        {20, 70, :text, :text}

      define HELIX,
        {8, 10, :int, :ser_num},
        {12, 14, :text, :helix_id},
        {16, 18, :text, :init_res_name},
        {20, 20, :text, :init_chain_id},
        {22, 25, :int, :init_seq_num},
        {26, 26, :text, :init_i_code},
        {28, 30, :text, :end_res_name},
        {32, 32, :text, :end_chain_id},
        {34, 37, :int, :end_seq_num},
        {38, 38, :text, :end_i_code},
        {39, 40, :int, :helix_class},
        {41, 70, :text, :comment},
        {72, 76, :int, :length}

      define SHEET,
        {8, 10, :int, :strand},
        {12, 14, :text, :sheet_id},
        {15, 16, :int, :num_strands},
        {18, 20, :text, :init_res_name},
        {22, 22, :text, :init_chain_id},
        {23, 26, :int, :init_seq_num},
        {27, 27, :text, :init_i_code},
        {29, 31, :text, :end_res_name},
        {33, 33, :text, :end_chain_id},
        {34, 37, :int, :end_seq_num},
        {38, 38, :text, :end_i_code},
        {39, 40, :int, :sense},
        {42, 45, :text, :cur_atom},
        {46, 48, :text, :cur_res_name},
        {50, 50, :text, :cur_chain_id},
        {51, 54, :int, :cur_res_seq},
        {55, 55, :text, :cur_i_code},
        {57, 60, :text, :prev_atom},
        {61, 63, :text, :prev_res_name},
        {65, 65, :text, :prev_chain_id},
        {66, 69, :int, :prev_res_seq},
        {70, 70, :text, :prev_i_code}

      define TURN,
        {8, 10, :int, :seq},
        {12, 14, :text, :turn_id},
        {16, 18, :text, :init_res_name},
        {20, 20, :text, :init_chain_id},
        {21, 24, :int, :init_seq_num},
        {25, 25, :text, :init_i_code},
        {27, 29, :text, :end_res_name},
        {31, 31, :text, :end_chain_id},
        {32, 35, :int, :end_seq_num},
        {36, 36, :text, :end_i_code},
        {41, 70, :text, :comment}

      define SSBOND,
        {8, 10, :int, :ser_num},
        {12, 14, :text, :pep1},
        {16, 16, :text, :chain_id1},
        {18, 21, :int, :seq_num1},
        {22, 22, :text, :i_code1},
        {26, 28, :text, :pep2},
        {30, 30, :text, :chain_id2},
        {32, 35, :int, :seq_num2},
        {36, 36, :text, :i_code2},
        {60, 65, :text, :sym1},
        {67, 72, :text, :sym2}

      define LINK,
        {13, 16, :text, :name1},
        {17, 17, :text, :alt_loc1},
        {18, 20, :text, :res_name1},
        {22, 22, :text, :chain_id1},
        {23, 26, :int, :res_seq1},
        {27, 27, :text, :i_code1},
        {43, 46, :text, :name2},
        {47, 47, :text, :alt_loc2},
        {48, 50, :text, :res_name2},
        {52, 52, :text, :chain_id2},
        {53, 56, :int, :res_seq2},
        {57, 57, :text, :i_code2},
        {60, 65, :text, :sym1},
        {67, 72, :text, :sym2}

      define HYDBND,
        {13, 16, :text, :name1},
        {17, 17, :text, :alt_loc1},
        {18, 20, :text, :res_name1},
        {22, 22, :text, :chain1},
        {23, 27, :int, :res_seq1},
        {28, 28, :text, :i_code1},
        {30, 33, :text, :name_h},
        {34, 34, :text, :alt_loc_h},
        {36, 36, :text, :chain_h},
        {37, 41, :int, :res_seq_h},
        {42, 42, :text, :i_code_h},
        {44, 47, :text, :name2},
        {48, 48, :text, :alt_loc2},
        {49, 51, :text, :res_name2},
        {53, 53, :text, :chain_id2},
        {54, 58, :int, :res_seq2},
        {59, 59, :text, :i_code2},
        {60, 65, :text, :sym1},
        {67, 72, :text, :sym2}

      define SLTBRG,
        {13, 16, :text, :atom1},
        {17, 17, :text, :alt_loc1},
        {18, 20, :text, :res_name1},
        {22, 22, :text, :chain_id1},
        {23, 26, :int, :res_seq1},
        {27, 27, :text, :i_code1},
        {43, 46, :text, :atom2},
        {47, 47, :text, :alt_loc2},
        {48, 50, :text, :res_name2},
        {52, 52, :text, :chain_id2},
        {53, 56, :int, :res_seq2},
        {57, 57, :text, :i_code2},
        {60, 65, :text, :sym1},
        {67, 72, :text, :sym2}

      define CISPEP,
        {8, 10, :int, :ser_num},
        {12, 14, :text, :pep1},
        {16, 16, :text, :chain_id1},
        {18, 21, :int, :seq_num1},
        {22, 22, :text, :i_code1},
        {26, 28, :text, :pep2},
        {30, 30, :text, :chain_id2},
        {32, 35, :int, :seq_num2},
        {36, 36, :text, :i_code2},
        {44, 46, :int, :mod_num},
        {54, 59, :real, :measure}

      define SITE,
        {8, 10, :int, :seq_num},
        {12, 14, :text, :site_id},
        {16, 17, :int, :num_res},
        {19, 21, :text, :res_name1},
        {23, 23, :text, :chain_id1},
        {24, 27, :int, :seq1},
        {28, 28, :text, :i_code1},
        {30, 32, :text, :res_name2},
        {34, 34, :text, :chain_id2},
        {35, 38, :int, :seq2},
        {39, 39, :text, :i_code2},
        {41, 43, :text, :res_name3},
        {45, 45, :text, :chain_id3},
        {46, 49, :int, :seq3},
        {50, 50, :text, :i_code3},
        {52, 54, :text, :res_name4},
        {56, 56, :text, :chain_id4},
        {57, 60, :int, :seq4},
        {61, 61, :text, :i_code4}

      define CRYST1,
        {7, 15, :real, :a},
        {16, 24, :real, :b},
        {25, 33, :real, :c},
        {34, 40, :real, :alpha},
        {41, 47, :real, :beta},
        {48, 54, :real, :gamma},
        {56, 66, :text, :s_group},
        {67, 70, :int, :z}

      define ORIGX1,
        {11, 20, :real, :on1},
        {21, 30, :real, :on2},
        {31, 40, :real, :on3},
        {46, 55, :real, :tn}

      class ORIGX2 < ORIGX1
      end

      class ORIGX3 < ORIGX1
      end

      define SCALE1,
        {11, 20, :real, :sn1},
        {21, 30, :real, :sn2},
        {31, 40, :real, :sn3},
        {46, 55, :real, :un}

      class SCALE2 < SCALE1
      end

      class SCALE3 < SCALE1
      end

      define MTRIX1,
        {8, 10, :int, :serial},
        {11, 20, :real, :mn1},
        {21, 30, :real, :mn2},
        {31, 40, :real, :mn3},
        {46, 55, :real, :vn},
        {60, 60, :int, :i_given}

      class MTRIX2 < MTRIX1
      end

      class MTRIX3 < MTRIX1
      end

      define TVECT,
        {8, 10, :int, :serial},
        {11, 20, :real, :t1},
        {21, 30, :real, :t2},
        {31, 40, :real, :t3},
        {41, 70, :text, :text}

      define MODEL, {11, 14, :int, :serial}

      define SIGATM,
        {7, 11, :int, :serial},
        {13, 16, :text, :name},
        {17, 17, :text, :alt_loc},
        {18, 20, :text, :res_name},
        {22, 22, :text, :chain_id},
        {23, 26, :int, :res_seq},
        {27, 27, :text, :i_code},
        {31, 38, :real, :sig_x},
        {39, 46, :real, :sig_y},
        {47, 54, :real, :sig_z},
        {55, 60, :real, :sig_occ},
        {61, 66, :real, :sig_temp},
        {73, 76, :text, :seg_id},
        {77, 78, :text, :element},
        {79, 80, :text, :charge}

      define ANISOU,
        {7, 11, :int, :serial},
        {13, 16, :text, :name},
        {17, 17, :text, :alt_loc},
        {18, 20, :text, :res_name},
        {22, 22, :text, :chain_id},
        {23, 26, :int, :res_seq},
        {27, 27, :text, :i_code},
        {29, 35, :int, :u11},
        {36, 42, :int, :u22},
        {43, 49, :int, :u33},
        {50, 56, :int, :u12},
        {57, 63, :int, :u13},
        {64, 70, :int, :u23},
        {73, 76, :text, :seg_id},
        {77, 78, :text, :element},
        {79, 80, :text, :charge}

      define SIGUIJ,
        {7, 11, :int, :serial},
        {13, 16, :text, :name},
        {17, 17, :text, :alt_loc},
        {18, 20, :text, :res_name},
        {22, 22, :text, :chain_id},
        {23, 26, :int, :res_seq},
        {27, 27, :text, :i_code},
        {29, 35, :int, :sigma_u11},
        {36, 42, :int, :sigma_u22},
        {43, 49, :int, :sigma_u33},
        {50, 56, :int, :sigma_u12},
        {57, 63, :int, :sigma_u13},
        {64, 70, :int, :sigma_u23},
        {73, 76, :text, :seg_id},
        {77, 78, :text, :element},
        {79, 80, :text, :charge}

      define TER,
        {7, 11, :int, :serial},
        {18, 20, :text, :res_name},
        {22, 22, :text, :chain_id},
        {23, 26, :int, :res_seq},
        {27, 27, :text, :i_code}

      define ENDMDL

      define CONECT,
        {7, 11, :int, :serial}, {12, 16, :int, :serial}, {17, 21, :int, :serial}, {22, 26, :int, :serial},
        {27, 31, :int, :serial}, {32, 36, :int, :serial}, {37, 41, :int, :serial}, {42, 46, :int, :serial},
        {47, 51, :int, :serial}, {52, 56, :int, :serial}, {57, 61, :int, :serial}

      define MASTER,
        {11, 15, :int, :num_remark},
        {21, 25, :int, :num_het},
        {26, 30, :int, :num_helix},
        {31, 35, :int, :num_sheet},
        {36, 40, :int, :num_turn},
        {41, 45, :int, :num_site},
        {46, 50, :int, :num_xform},
        {51, 55, :int, :num_coord},
        {56, 60, :int, :num_ter},
        {61, 65, :int, :num_conect},
        {66, 70, :int, :num_seq}

      # `JRNL` sub-records, by the sub-record name in columns 13-16.
      module Jrnl
        ::Bio::PDB::Record.define AUTH,
          {13, 16, :text, :sub_record},
          {20, 79, :list, :author_list},
          continuation: 16..17

        ::Bio::PDB::Record.define TITL,
          {13, 16, :text, :sub_record},
          {20, 79, :ltext, :title},
          continuation: 16..17

        ::Bio::PDB::Record.define EDIT,
          {13, 16, :text, :sub_record},
          {20, 79, :list, :editor_list},
          continuation: 16..17

        ::Bio::PDB::Record.define REF,
          {13, 16, :text, :sub_record},
          {20, 47, :ltext, :pub_name},
          {52, 55, :text, :volume},
          {57, 61, :text, :page},
          {63, 66, :int, :year},
          continuation: 16..17

        ::Bio::PDB::Record.define PUBL,
          {13, 16, :text, :sub_record},
          {20, 79, :ltext, :pub},
          continuation: 16..17

        ::Bio::PDB::Record.define REFN,
          {13, 16, :text, :sub_record},
          {25, 30, :text, :astm},
          {33, 34, :text, :country},
          {36, 39, :text, :b_or_s},
          {41, 65, :text, :isbn},
          {67, 70, :text, :coden}

        # Any other sub-record, such as `PMID` or `DOI`. `text` (columns
        # 20-79) is not in BioRuby's definition.
        ::Bio::PDB::Record.define Default,
          {13, 16, :text, :sub_record},
          {20, 79, :text, :text}

        DEFINITIONS = {"AUTH" => AUTH, "TITL" => TITL, "EDIT" => EDIT, "REF" => REF, "PUBL" => PUBL,
                       "REFN" => REFN} of String => ::Bio::PDB::Record.class
      end

      # `REMARK 1` sub-records, by the sub-record name in columns 13-16
      # (`EFER` is the `REFERENCE` line, as BioRuby reads it).
      module Remark1
        ::Bio::PDB::Record.define EFER,
          {8, 10, :int, :remark_num},
          {12, 20, :text, :sub_record},
          {22, 70, :int, :ref_num}

        ::Bio::PDB::Record.define AUTH,
          {8, 10, :int, :remark_num},
          {13, 16, :text, :sub_record},
          {20, 79, :list, :author_list},
          continuation: 16..17

        ::Bio::PDB::Record.define TITL,
          {8, 10, :int, :remark_num},
          {13, 16, :text, :sub_record},
          {20, 79, :ltext, :title},
          continuation: 16..17

        ::Bio::PDB::Record.define EDIT,
          {8, 10, :int, :remark_num},
          {13, 16, :text, :sub_record},
          {20, 79, :ltext, :editor_list},
          continuation: 16..17

        ::Bio::PDB::Record.define REF,
          {8, 10, :int, :remark_num},
          {13, 16, :text, :sub_record},
          {20, 47, :ltext, :pub_name},
          {52, 55, :text, :volume},
          {57, 61, :text, :page},
          {63, 66, :int, :year},
          continuation: 16..17

        ::Bio::PDB::Record.define PUBL,
          {8, 10, :int, :remark_num},
          {13, 16, :text, :sub_record},
          {20, 79, :ltext, :pub},
          continuation: 16..17

        ::Bio::PDB::Record.define REFN,
          {8, 10, :int, :remark_num},
          {13, 16, :text, :sub_record},
          {25, 30, :text, :astm},
          {33, 34, :text, :country},
          {36, 39, :text, :b_or_s},
          {41, 65, :text, :isbn},
          {68, 70, :text, :coden}

        ::Bio::PDB::Record.define Default,
          {8, 10, :int, :remark_num},
          {13, 16, :text, :sub_record}

        DEFINITIONS = {"EFER" => EFER, "AUTH" => AUTH, "TITL" => TITL, "EDIT" => EDIT, "REF" => REF,
                       "PUBL" => PUBL, "REFN" => REFN} of String => ::Bio::PDB::Record.class
      end

      # `REMARK 2` lines.
      module Remark2
        # `RESOLUTION. <value> ANGSTROMS.`, with the value in columns 23-27
        # (format 2.3) or 24-30 (format 3.x): whatever lies between
        # column 23 and `ANGSTROMS.`.
        class ANGSTROMS < ::Bio::PDB::Record
          getter remark_num : Int32?
          getter sub_record : String?
          getter resolution : Float64?

          def initialize(record_name : String, lines : Array(String), line_numbers : Array(Int64), entry_id : String?)
            super(record_name, lines, line_numbers)
            @remark_num = Fields.int(lines, [{8, 10}], line_numbers, entry_id)
            @sub_record = Fields.text(lines, [{12, 22}], line_numbers, entry_id)
            stop = (lines[0].index("ANGSTROMS.") || 27) # 0-based start of the word
            @resolution = Fields.number(Fields.column(lines[0], 23, stop), 23, stop, line_numbers[0], entry_id, &.to_f?)
          end

          def self.parse(record_name : String, lines : Array(String), line_numbers : Array(Int64), entry_id : String?) : ::Bio::PDB::Record
            new(record_name, lines, line_numbers, entry_id)
          end
        end

        ::Bio::PDB::Record.define NOT_APPLICABLE,
          {8, 10, :int, :remark_num},
          {12, 22, :text, :sub_record},
          {23, 38, :text, :resolution},
          {41, 70, :text, :comment}

        ::Bio::PDB::Record.define Default,
          {8, 10, :int, :remark_num},
          {12, 22, :text, :sub_record},
          {24, 70, :text, :comment}
      end

      define RemarkN,
        {8, 10, :int, :remark_num},
        {12, 79, :text, :text}

      define Default, {8, 80, :text, :text}

      define End
    end
  end
end

require "./atom"

module Bio
  class PDB
    abstract class Record
      DEFINITIONS = {
        "HEADER" => HEADER, "OBSLTE" => OBSLTE, "TITLE" => TITLE, "CAVEAT" => CAVEAT, "COMPND" => COMPND,
        "SOURCE" => SOURCE, "KEYWDS" => KEYWDS, "EXPDTA" => EXPDTA, "AUTHOR" => AUTHOR, "REVDAT" => REVDAT,
        "SPRSDE" => SPRSDE, "DBREF" => DBREF, "SEQADV" => SEQADV, "SEQRES" => SEQRES, "MODRES" => MODRES,
        "HET" => HET, "HETNAM" => HETNAM, "HETSYN" => HETSYN, "FORMUL" => FORMUL, "HELIX" => HELIX,
        "SHEET" => SHEET, "TURN" => TURN, "SSBOND" => SSBOND, "LINK" => LINK, "HYDBND" => HYDBND,
        "SLTBRG" => SLTBRG, "CISPEP" => CISPEP, "SITE" => SITE, "CRYST1" => CRYST1, "ORIGX1" => ORIGX1,
        "ORIGX2" => ORIGX2, "ORIGX3" => ORIGX3, "SCALE1" => SCALE1, "SCALE2" => SCALE2, "SCALE3" => SCALE3,
        "MTRIX1" => MTRIX1, "MTRIX2" => MTRIX2, "MTRIX3" => MTRIX3, "TVECT" => TVECT, "MODEL" => MODEL,
        "ATOM" => ATOM, "SIGATM" => SIGATM, "ANISOU" => ANISOU, "SIGUIJ" => SIGUIJ, "TER" => TER,
        "HETATM" => HETATM, "ENDMDL" => ENDMDL, "CONECT" => CONECT, "MASTER" => MASTER, "END" => End,
      } of String => Record.class
    end
  end
end
