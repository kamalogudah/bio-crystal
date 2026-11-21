require "./entities"
require "../errors"

module Bio::Structure
  # A tokenizer and in-memory model for CIF 1.1 text (mmCIF), and the table
  # type BinaryCIF and PDBML are read into.
  module CIF
    # One category: a table of string values with named columns. A
    # non-looped group of `_name.item value` lines is a one-row category.
    # Names are kept lower-case (CIF tags are case-insensitive).
    #
    # `.` (not applicable) and `?` (unknown) are kept as given; use
    # `#present?` to test for a real value.
    class Category
      getter name : String
      getter columns : Array(String)
      getter data : Array(String)
      @lookup : Hash(String, Int32)

      def initialize(@name : String, @columns : Array(String), @data : Array(String) = [] of String)
        @lookup = {} of String => Int32
        @columns.each_with_index { |c, i| @lookup[c] = i }
        raise ArgumentError.new("Category #{@name}: #{@data.size} values do not fill #{@columns.size} columns") if !@columns.empty? && @data.size % @columns.size != 0
      end

      def size : Int32
        @columns.empty? ? 0 : @data.size // @columns.size
      end

      def index?(column : String) : Int32?
        @lookup[column.downcase]?
      end

      def has_column?(column : String) : Bool
        @lookup.has_key?(column.downcase)
      end

      # The value at *row* of *column*. Raises `KeyError` for an unknown
      # column, `IndexError` for a bad row.
      def [](row : Int32, column : String) : String
        i = @lookup[column.downcase]? || raise KeyError.new("Category #{@name} has no column #{column}")
        raise IndexError.new("Row #{row} out of range") unless 0 <= row < size
        @data.unsafe_fetch(row * @columns.size + i)
      end

      def []?(row : Int32, column : String) : String?
        i = @lookup[column.downcase]? || return
        return unless 0 <= row < size
        @data.unsafe_fetch(row * @columns.size + i)
      end

      # The value as text, or `nil` for `.` and `?`.
      def present(row : Int32, column : String) : String?
        v = self[row, column]?
        v.nil? || v == "." || v == "?" ? nil : v
      end

      def column(name : String) : Array(String)
        i = @lookup[name.downcase]? || raise KeyError.new("Category #{@name} has no column #{name}")
        Array.new(size) { |r| @data.unsafe_fetch(r * @columns.size + i) }
      end
    end

    # One `data_` block.
    class DataBlock
      getter name : String
      getter categories : Hash(String, Category) = {} of String => Category

      def initialize(@name : String)
      end

      def [](category : String) : Category
        @categories[category.downcase.lchop('_')]? || raise KeyError.new("Data block #{@name} has no category #{category}")
      end

      def []?(category : String) : Category?
        @categories[category.downcase.lchop('_')]?
      end

      def add(category : Category) : Nil
        @categories[category.name] = category
      end

      # The single value of `_category.item`, or `nil` if absent or `.`/`?`.
      def value(tag : String) : String?
        cat, _, item = tag.lchop('_').partition('.')
        c = @categories[cat.downcase]? || return
        c.present(0, item)
      end
    end

    # Parses CIF text into data blocks. Raises `Bio::ParseError` (with a line
    # number) for an unterminated text field or quote, a loop whose values do
    # not fill its rows, or a value with no tag.
    def self.parse(text : String) : Array(DataBlock)
      Parser.new(text).run
    end

    # Double-quotes or text-field-quotes *value* where CIF requires, and
    # writes `?` for an empty one.
    def self.quote(value : String) : String
      return "?" if value.empty?
      needs = value.each_char.any? { |c| c.ascii_whitespace? || c == '\'' || c == '"' } || value[0].in?('\'', '"', '_', '#', '$', ';', '[', ']') ||
              value == "." || value == "?" ||
              value.downcase.starts_with?("data_") || value.downcase.starts_with?("loop_") || value.downcase.starts_with?("save_") ||
              value.downcase == "global_" || value.downcase == "stop_"
      return value unless needs
      raise ArgumentError.new("Cannot quote a value with a line break: #{value.inspect}") if value.includes?('\n')
      return "'#{value}'" unless value.includes?('\'')
      return "\"#{value}\"" unless value.includes?('"')
      raise ArgumentError.new("Cannot quote a value with both quote kinds: #{value.inspect}")
    end

    # `.` and `?` as the same literal values were read.
    # :nodoc:
    private struct Token
      getter kind : Symbol
      getter text : String
      getter line : Int64

      def initialize(@kind : Symbol, @text : String, @line : Int64)
      end
    end

    private class Parser
      def initialize(@text : String)
        @pos = 0
        @line = 1_i64
        @at_line_start = true
      end

      @block : DataBlock?
      @pending = {} of String => Array({String, String})

      private def flush : Nil
        if b = @block
          @pending.each do |cat, items|
            b.add(Category.new(cat, items.map(&.[0]), items.map(&.[1])))
          end
        end
        @pending = {} of String => Array({String, String})
      end

      def run : Array(DataBlock)
        blocks = [] of DataBlock
        tok = next_token
        while tok
          case tok.kind
          when :data
            flush
            nb = DataBlock.new(tok.text)
            @block = nb
            blocks << nb
            tok = next_token
          when :loop
            b = @block || raise err("loop_ outside a data block", tok.line)
            tags = [] of String
            tok = next_token
            while tok && tok.kind == :tag
              tags << tok.text
              tok = next_token
            end
            raise err("loop_ with no tags", tok.try(&.line) || @line) if tags.empty?
            values = [] of String
            while tok && (tok.kind == :value)
              values << tok.text
              tok = next_token
            end
            raise err("loop_ values do not fill #{tags.size} columns", @line) if values.size % tags.size != 0
            cat_name = category_of(tags[0])
            cols = tags.map { |t| item_of(t) }
            b.add(Category.new(cat_name, cols, values))
          when :tag
            @block || raise err("item outside a data block", tok.line)
            tag = tok.text
            val = next_token
            raise err("Tag #{tag} has no value", tok.line) unless val && val.kind == :value
            (@pending[category_of(tag)] ||= [] of {String, String}) << {item_of(tag), val.text}
            tok = next_token
          when :value
            raise err("Value #{tok.text.inspect} with no tag", tok.line)
          else
            tok = next_token # save_, global_, stop_: skipped
          end
        end
        flush
        blocks
      end

      private def err(msg : String, line : Int64) : Bio::ParseError
        Bio::ParseError.new(msg, format: "CIF", line_number: line)
      end

      private def category_of(tag : String) : String
        tag.lchop('_').partition('.')[0].downcase
      end

      private def item_of(tag : String) : String
        tag.lchop('_').partition('.')[2].downcase
      end

      private def next_token : Token?
        loop do
          return if @pos >= @text.bytesize
          c = @text.to_unsafe[@pos].chr
          if c == '\n'
            @pos += 1
            @line += 1
            @at_line_start = true
            next
          end
          if c == ' ' || c == '\t' || c == '\r'
            @pos += 1
            @at_line_start = false if c != '\r'
            next
          end
          if c == '#'
            while @pos < @text.bytesize && @text.to_unsafe[@pos] != '\n'.ord
              @pos += 1
            end
            next
          end
          if c == ';' && @at_line_start
            return text_field
          end
          @at_line_start = false
          if c == '\'' || c == '"'
            return quoted(c)
          end
          return bare
        end
      end

      private def text_field : Token
        start_line = @line
        @pos += 1
        io = String::Builder.new
        # first line is the remainder after ';'
        loop do
          nl = @text.byte_index('\n'.ord.to_u8, @pos)
          raise err("Unterminated text field", start_line) unless nl
          io << @text.byte_slice(@pos, nl - @pos)
          @pos = nl + 1
          @line += 1
          if @pos < @text.bytesize && @text.to_unsafe[@pos] == ';'.ord
            @pos += 1
            @at_line_start = false
            break
          end
          io << '\n'
          raise err("Unterminated text field", start_line) if @pos >= @text.bytesize
        end
        Token.new(:value, io.to_s.rstrip('\r'), start_line)
      end

      private def quoted(q : Char) : Token
        start = @pos + 1
        i = start
        n = @text.bytesize
        while i < n
          b = @text.to_unsafe[i]
          raise err("Unterminated quoted string", @line) if b == '\n'.ord
          if b == q.ord
            nxt = i + 1 < n ? @text.to_unsafe[i + 1] : '\n'.ord.to_u8
            if nxt == ' '.ord || nxt == '\t'.ord || nxt == '\n'.ord || nxt == '\r'.ord
              @pos = i + 1
              return Token.new(:value, @text.byte_slice(start, i - start), @line)
            end
          end
          i += 1
        end
        raise err("Unterminated quoted string", @line)
      end

      private def bare : Token
        start = @pos
        n = @text.bytesize
        while @pos < n
          b = @text.to_unsafe[@pos]
          break if b == ' '.ord || b == '\t'.ord || b == '\n'.ord || b == '\r'.ord
          @pos += 1
        end
        word = @text.byte_slice(start, @pos - start)
        low = word.downcase
        if word[0] == '_'
          Token.new(:tag, word, @line)
        elsif low.starts_with?("data_")
          Token.new(:data, word[5..], @line)
        elsif low == "loop_"
          Token.new(:loop, word, @line)
        elsif low.starts_with?("save_") || low == "global_" || low == "stop_"
          Token.new(:skip, word, @line)
        else
          Token.new(:value, word, @line)
        end
      end
    end
  end
end
