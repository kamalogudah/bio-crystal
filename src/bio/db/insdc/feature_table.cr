module Bio
  # :nodoc:
  #
  # Feature-table reading and writing shared by the INSDC formats
  # (`Bio::GenBank`, `Bio::EMBL`) and `Bio::UniProtKB`.
  module INSDC
    # :nodoc:
    #
    # Reads the lines of an INSDC feature table, after the `FEATURES` header,
    # into `Bio::Feature`s. Malformed input is passed to the report proc
    # (message, line number, byte offset, lenient recovery), which raises in
    # strict mode; when it returns, the parser recovers as the recovery says.
    # See "Feature table" in `Bio::GenBank` for the rules.
    #
    # Its errors name the columns of the GenBank layout, which EMBL and
    # UniProtKB `FT` lines share once their line code is blanked.
    class FeatureTableParser
      # Columns before a feature key and before a location or qualifier.
      KEY_INDENT       =  5
      QUALIFIER_INDENT = 21

      alias Report = Proc(String, Int64, Int64, String, Nil)

      @features = [] of Feature
      @key : String? = nil
      @key_line = 0_i64
      @key_offset = 0_i64
      @location = String::Builder.new
      @qualifiers = [] of Feature::Qualifier

      # The qualifier being read: its name, value so far, and state.
      @name : String? = nil
      @value = String::Builder.new
      @has_value = false
      @quoted = false
      @in_quote = false
      @unquoted_open = false
      @translation = false
      @discarding = false
      @name_line = 0_i64
      @name_offset = 0_i64

      def initialize(@report : Report)
      end

      # Parses the text of a feature table whose first line is at
      # *line_number* and *byte_offset*. With *header* (GenBank's `FEATURES`
      # line) the first line is skipped. EMBL passes its `FT` lines with the
      # line code blanked, which leaves the same columns.
      def parse(text : String, line_number : Int64, byte_offset : Int64, crlf : Bool,
                header : Bool = true) : Array(Feature)
        ending = crlf ? 2 : 1
        text.each_line(chomp: true) do |line|
          feed(line, line_number, byte_offset) unless header
          header = false
          line_number += 1
          byte_offset += line.bytesize + ending
        end
        finish_feature
        @features
      end

      private def feed(line : String, line_number : Int64, byte_offset : Int64) : Nil
        content = line.strip
        return if content.empty?

        indent = 0
        while indent < line.bytesize && line.byte_at(indent) == ' '.ord
          indent += 1
        end
        if indent == KEY_INDENT
          start_feature(content, line_number, byte_offset)
        elsif @in_quote
          @value << ' ' unless @translation
          scan_quoted(content, line_number, byte_offset + indent)
        else
          if indent < QUALIFIER_INDENT
            @report.call("Expected a feature key at column #{KEY_INDENT + 1} or a location or qualifier " \
                         "at column #{QUALIFIER_INDENT + 1}", line_number, byte_offset, "read the line as a continuation")
          end
          continue_feature(content, line_number, byte_offset + indent)
        end
      end

      private def start_feature(content : String, line_number : Int64, byte_offset : Int64) : Nil
        finish_feature
        split = content.each_char.index(&.ascii_whitespace?)
        @key = split ? content[0, split] : content
        @key_line = line_number
        @key_offset = byte_offset + KEY_INDENT
        @location = String::Builder.new
        append_location(split ? content[split..] : "")
      end

      private def continue_feature(content : String, line_number : Int64, byte_offset : Int64) : Nil
        if @key.nil?
          @report.call("Location or qualifier before the first feature key", line_number, byte_offset, "skipped the line")
        elsif content.starts_with?('/')
          finish_qualifier
          start_qualifier(content, line_number, byte_offset)
        elsif @discarding
          # Continuation of a qualifier skipped in lenient mode.
        elsif @unquoted_open
          @value << content
        elsif @name.nil? && @qualifiers.empty?
          append_location(content)
        else
          @report.call("Expected a qualifier starting with '/'", line_number, byte_offset, "skipped the line")
        end
      end

      # Location text is joined without whitespace, as INSDC wraps it.
      private def append_location(text : String) : Nil
        text.each_char { |char| @location << char unless char.ascii_whitespace? }
      end

      private def start_qualifier(content : String, line_number : Int64, byte_offset : Int64) : Nil
        body = content[1..]
        equals = body.index('=')
        name = equals ? body[0, equals] : body
        if name.empty? || name.each_char.any?(&.ascii_whitespace?)
          @report.call("Invalid qualifier name #{name.inspect}", line_number, byte_offset, "skipped the qualifier")
          @discarding = true
          return
        end

        @name = name
        @name_line = line_number
        @name_offset = byte_offset
        @translation = name == "translation"
        return unless equals

        @has_value = true
        raw = body[equals + 1..]
        if raw.starts_with?('"')
          @quoted = true
          @in_quote = true
          scan_quoted(raw[1..], line_number, byte_offset + 1 + equals + 2)
        else
          @value << raw
          @unquoted_open = true
        end
      end

      # Appends quoted text up to the closing quote, reading `""` as `"`.
      private def scan_quoted(text : String, line_number : Int64, byte_offset : Int64) : Nil
        bytes = text.to_slice
        start = index = 0
        while index < bytes.size
          if bytes[index] == '"'.ord
            @value.write(bytes[start, index - start])
            if index + 1 < bytes.size && bytes[index + 1] == '"'.ord
              @value << '"'
              index += 2
              start = index
              next
            end
            @in_quote = false
            unless bytes[index + 1..].all?(&.unsafe_chr.ascii_whitespace?)
              @report.call("Unexpected text after the closing quote of /#{@name}", line_number,
                byte_offset + index + 1, "ignored the text")
            end
            return
          end
          index += 1
        end
        @value.write(bytes[start, bytes.size - start])
      end

      private def finish_qualifier : Nil
        @discarding = false
        name = @name || return
        if @in_quote
          @report.call("Unterminated quoted value of /#{name}", @name_line, @name_offset, "ended the value at the end of its feature")
        end
        @qualifiers << Feature::Qualifier.new(name, @has_value ? @value.to_s : nil, quoted: @quoted)
        @name = nil
        @value = String::Builder.new
        @has_value = @quoted = @in_quote = @unquoted_open = @translation = false
      end

      private def finish_feature : Nil
        finish_qualifier
        key = @key || return
        location = @location.to_s
        if location.empty?
          @report.call("Feature #{key} has no location", @key_line, @key_offset, "skipped the feature")
        else
          @features << Feature.new(key, location, @qualifiers)
        end
        @key = nil
        @qualifiers.clear
      end
    end
  end
end
