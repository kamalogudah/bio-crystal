require "../errors"

module Bio
  # :nodoc:
  #
  # Lines read from an `IO` on demand, with any number of lines of
  # lookahead, for parsers of program output that can hold many records
  # (PHYLIP data sets and matrices). Line endings (`\n` or `\r\n`) are
  # removed; each line keeps its 1-based line number and 0-based byte
  # offset. A line longer than *max_line_size* bytes raises `ParseError`.
  class ReportLines
    getter format : String

    @buffer = Deque({String, Int64, Int64}).new
    @line_number = 0_i64
    @byte_offset = 0_i64
    @last : {String, Int64, Int64}? = nil

    def initialize(@io : IO, @format : String, @max_line_size : Int32? = nil)
    end

    # The next line, or `nil` at the end.
    def gets : String?
      fill(1) || return
      @last = @buffer.shift
      @last.try(&.[0])
    end

    # The line *ahead* lines after the next one (0 is the next), without
    # consuming it, or `nil` past the end.
    def peek(ahead : Int32 = 0) : String?
      fill(ahead + 1) ? @buffer[ahead][0] : nil
    end

    # Drops the next *count* lines.
    def skip(count : Int32) : Nil
      count.times { gets }
    end

    # A `ParseError` at the line last returned by `#gets`, or at the line
    # *ahead* lines after it when given.
    def error(message : String, ahead : Int32? = nil, entry_id : String? = nil) : ParseError
      line = ahead ? (fill(ahead + 1) ? @buffer[ahead] : nil) : @last
      if line
        ParseError.new(message, format: @format, line_number: line[1], byte_offset: line[2], entry_id: entry_id)
      else
        ParseError.new(message, format: @format, line_number: @line_number, entry_id: entry_id)
      end
    end

    private def fill(count : Int32) : Bool
      while @buffer.size < count
        line = @max_line_size.try { |limit| @io.gets(limit + 1, chomp: false) } || @io.gets(chomp: false)
        return false unless line
        @line_number += 1
        if (limit = @max_line_size) && line.bytesize > limit && !line.ends_with?('\n')
          raise ParseError.new("Line longer than #{limit} bytes", format: @format, line_number: @line_number,
            byte_offset: @byte_offset)
        end
        unless line.valid_encoding?
          raise ParseError.new("Line is not valid UTF-8", format: @format, line_number: @line_number,
            byte_offset: @byte_offset)
        end
        @buffer << {line.chomp, @line_number, @byte_offset}
        @byte_offset += line.bytesize
      end
      true
    end
  end

  # :nodoc:
  #
  # The lines of a program report held in memory, for the parsers of reports
  # that programs write whole (PAML, PHYLIP, MEME, MAST, EMBOSS). Each line
  # keeps its 1-based line number and 0-based byte offset, so a parser can
  # raise a `ParseError` that points at it. Line endings (`\n` or `\r\n`) are
  # removed.
  class ReportText
    # The report's lines, without their line endings.
    getter lines : Array(String)

    # The format named in errors.
    getter format : String

    # Index of the next line `#gets` returns.
    property index : Int32 = 0

    @offsets : Array(Int64)

    def initialize(text : String, @format : String)
      @lines = [] of String
      @offsets = [] of Int64
      offset = 0_i64
      text.each_line(chomp: false) do |line|
        @lines << line.chomp
        @offsets << offset
        offset += line.bytesize
      end
    end

    # Reads all of *input*. Raises `ParseError` if it is not valid UTF-8.
    def self.read(input : String | IO, format : String) : self
      text = input.is_a?(IO) ? input.gets_to_end : input
      unless text.valid_encoding?
        raise ParseError.new("Input is not valid UTF-8", format: format)
      end
      new(text, format)
    end

    def size : Int32
      @lines.size
    end

    # The next line, or `nil` at the end.
    def gets : String?
      return if @index >= @lines.size
      @index += 1
      @lines[@index - 1]
    end

    # The next line without consuming it, or `nil` at the end.
    def peek : String?
      @lines[@index]?
    end

    def eof? : Bool
      @index >= @lines.size
    end

    # Skips blank lines.
    def skip_blank : Nil
      while (line = peek) && line.blank?
        @index += 1
      end
    end

    # Index of the first line at or after *from* for which the block is
    # truthy, or `nil`.
    def find(from : Int32 = @index, & : String -> _) : Int32?
      (from...@lines.size).find { |i| yield @lines[i] }
    end

    # A `ParseError` at the line *index* (the line last returned by `#gets`
    # by default).
    def error(message : String, index : Int32 = @index - 1, entry_id : String? = nil) : ParseError
      if index >= 0 && index < @lines.size
        ParseError.new(message, format: @format, line_number: index.to_i64 + 1,
          byte_offset: @offsets[index], entry_id: entry_id)
      else
        ParseError.new(message, format: @format, entry_id: entry_id)
      end
    end

    # A float as programs print it: decimal or exponent notation, or `nan`,
    # `-nan`, `inf`, and `-inf` in any case. Returns `nil` for other text.
    def self.float?(text : String) : Float64?
      text = text.strip
      case text.downcase
      when "nan", "-nan", "+nan" then return Float64::NAN
      when "inf", "+inf"         then return Float64::INFINITY
      when "-inf"                then return -Float64::INFINITY
      end
      return unless text.matches?(/\A[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?\z/)
      text.to_f64?
    end

    # An integer, or `nil` for other text.
    def self.int?(text : String) : Int32?
      text = text.strip
      return unless text.matches?(/\A[-+]?\d+\z/)
      text.to_i32?
    end

    # `.float?` of *text*, or raises `#error` at *index* naming *what*.
    def float(text : String, what : String, index : Int32 = @index - 1) : Float64
      ReportText.float?(text) || raise error("Invalid #{what} #{text.inspect}", index)
    end

    # `.int?` of *text*, or raises `#error` at *index* naming *what*.
    def int(text : String, what : String, index : Int32 = @index - 1) : Int32
      ReportText.int?(text) || raise error("Invalid #{what} #{text.inspect}", index)
    end
  end
end
