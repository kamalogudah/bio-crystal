module Bio::FlatFile
  # The text of one entry as a splitter cut it from the input, before parsing.
  #
  # `bytes` is a read-only view of the splitter's scratch buffer, which is
  # reused for the next entry: it is valid only until the next entry is read.
  # Parsers copy what they keep (`#to_s` copies the whole entry), so parsed
  # entries never refer to it.
  struct RawEntry
    # The entry's bytes, including line breaks. Borrowed; see above.
    getter bytes : Bytes

    # The 1-based line number of the entry's first line in the input.
    getter line_number : Int64

    # The 0-based offset of the entry's first byte in the (decompressed) input.
    getter byte_offset : Int64

    # The name of the format the entry was split for, for error messages.
    getter format : String?

    def initialize(@bytes : Bytes, @line_number : Int64 = 1_i64, @byte_offset : Int64 = 0_i64,
                   @format : String? = nil)
    end

    # Creates an entry over a copy of *text*, for parsing text that did not
    # come from a splitter.
    def self.new(text : String, line_number : Int64 = 1_i64, byte_offset : Int64 = 0_i64,
                 format : String? = nil) : RawEntry
      new(text.to_slice, line_number, byte_offset, format)
    end

    # The number of bytes in the entry.
    def byte_size : Int32
      @bytes.size
    end

    # The offset just past the entry's last byte.
    def end_offset : Int64
      @byte_offset + @bytes.size
    end

    # A copy of the entry's text. Invalid UTF-8 is kept as is.
    def to_s : String
      String.new(@bytes)
    end

    # :ditto:
    def to_s(io : IO) : Nil
      io.write(@bytes)
    end

    # An `IO` over the entry's bytes that does not copy them. Like `bytes`,
    # it is valid only until the next entry is read.
    def to_io : IO::Memory
      IO::Memory.new(@bytes, writable: false)
    end
  end

  # Cuts an input into the raw text of successive entries.
  #
  # A splitter reads lines from a `Buffer` and returns each entry as a
  # `RawEntry` borrowed from its own scratch buffer, which it reuses: it keeps
  # only the entry being cut, so memory stays bounded by the largest entry
  # (or by *max_entry_size*), not by the input.
  #
  # `Delimited` handles formats whose entries start with a header line, end
  # with a terminator line, or both. A format whose boundaries cannot be found
  # from line prefixes (FASTQ quality lines can start with `@`, binary formats
  # have none) subclasses `Splitter` and implements `#next_entry`.
  abstract class Splitter
    # The format name used in errors.
    getter format : String

    # The largest entry, in bytes, the splitter accepts, or `nil` for no limit.
    getter max_entry_size : Int64?

    # Where lenient-mode warnings go.
    getter log : ::Log

    def initialize(@format : String, *, max_entry_size : Int? = nil, @log : ::Log = FlatFile::Log)
      if max_entry_size && max_entry_size <= 0
        raise ArgumentError.new("max_entry_size must be positive")
      end
      @max_entry_size = max_entry_size.try(&.to_i64)
    end

    # Returns the next entry from *input*, or `nil` at the end of the input.
    #
    # In strict mode malformed input raises `Bio::ParseError`; with *lenient*
    # the splitter logs a warning to `#log` and recovers as its documentation
    # says. An entry larger than `#max_entry_size` raises in both modes.
    abstract def next_entry(input : Buffer, lenient : Bool = false) : RawEntry?

    # Raises *error* in strict mode; logs it with the recovery *action* in
    # lenient mode.
    protected def recover(error : Bio::ParseError, action : String, lenient : Bool) : Nil
      raise error unless lenient
      @log.warn(exception: error) { "#{error.message}; #{action}" }
    end

    protected def parse_error(message : String, input : Buffer) : Bio::ParseError
      parse_error(message, input.line_number, input.byte_offset)
    end

    protected def parse_error(message : String, line_number : Int64, byte_offset : Int64) : Bio::ParseError
      Bio::ParseError.new(message, format: @format, line_number: line_number, byte_offset: byte_offset)
    end

    # Reads the next line of *input* into *into*, enforcing `#max_entry_size`.
    # The entry being cut started at *line_number* and *byte_offset*.
    protected def read_line(input : Buffer, into : IO::Memory, line_number : Int64, byte_offset : Int64) : Bool
      input.read_line(into, @max_entry_size)
    rescue error : Buffer::LimitError
      raise parse_error("Entry exceeds max_entry_size (#{error.limit} bytes)", line_number, byte_offset)
    end
  end

  # Splits line-oriented text at header lines, at terminator lines, or both.
  #
  # * With a *header* only (FASTA's `>`), an entry starts at a line beginning
  #   with *header* and runs up to the next such line or the end of the input.
  # * With a *terminator* only, an entry runs from its first non-blank line
  #   through a line that is *terminator* followed by nothing but whitespace
  #   (GenBank and EMBL's `//`).
  # * With both, entries must also start with *header* (GenBank's `LOCUS`).
  #
  # Blank lines between entries are skipped; with a header only, blank lines
  # after an entry belong to it. LF and CRLF line endings are accepted, and the
  # last line need not end with a line break. Entries keep their bytes as read.
  #
  # | Malformed input | Strict | Lenient |
  # | --- | --- | --- |
  # | Non-blank line where an entry should start with *header* | raises | skips the line |
  # | A *terminator* line with no entry before it | raises | skips the line |
  # | Input ends inside an entry before its *terminator* | raises | returns the entry |
  # | A *header* line inside an entry before its *terminator* | raises | ends the entry there |
  #
  # ```
  # splitter = Bio::FlatFile::Delimited.new("demo", terminator: "//")
  # input = Bio::FlatFile::Buffer.new(IO::Memory.new("A 1\n//\n\nA 2\n//\n"))
  # splitter.next_entry(input).try(&.to_s) # => "A 1\n//\n"
  # splitter.next_entry(input).try(&.to_s) # => "A 2\n//\n"
  # splitter.next_entry(input)             # => nil
  # ```
  class Delimited < Splitter
    # The prefix of an entry's first line, if entries have one.
    getter header : String?

    # The line that ends each entry, if entries have one.
    getter terminator : String?

    @scratch = IO::Memory.new

    def initialize(format : String, *, @header : String? = nil, @terminator : String? = nil,
                   max_entry_size : Int? = nil, log : ::Log = FlatFile::Log)
      super(format, max_entry_size: max_entry_size, log: log)
      raise ArgumentError.new("A delimited splitter needs a header, a terminator, or both") unless @header || @terminator
      raise ArgumentError.new("header must not be empty") if @header.try(&.empty?)
      raise ArgumentError.new("terminator must not be empty") if @terminator.try(&.empty?)
      if (header = @header) && header.includes?('\n')
        raise ArgumentError.new("header must not contain a line break")
      end
      if (terminator = @terminator) && terminator.each_char.any?(&.ascii_whitespace?)
        raise ArgumentError.new("terminator must not contain whitespace")
      end
    end

    def next_entry(input : Buffer, lenient : Bool = false) : RawEntry?
      header = @header.try(&.to_slice)
      line_number, byte_offset = start_entry(input, header, lenient) || return
      return entry(line_number, byte_offset) if terminator_line?(@scratch.to_slice)

      loop do
        if input.eof?
          if terminator = @terminator
            recover parse_error("Entry ends without its terminator #{terminator.inspect}", input),
              "kept the entry", lenient
          end
          return entry(line_number, byte_offset)
        end

        if header && input.line_starts_with?(header)
          if terminator = @terminator
            recover parse_error("Entry starts before the previous one ends with #{terminator.inspect}", input),
              "ended the previous entry there", lenient
          end
          return entry(line_number, byte_offset)
        end

        line_start = @scratch.size
        read_line(input, @scratch, line_number, byte_offset)
        return entry(line_number, byte_offset) if terminator_line?(@scratch.to_slice[line_start..])
      end
    end

    # Reads the first line of the next entry into the scratch buffer, skipping
    # blank lines, lone terminators, and (lenient mode only) lines that should
    # start with *header* but do not. Returns the line's position, or `nil` at
    # the end of the input.
    private def start_entry(input : Buffer, header : Bytes?, lenient : Bool) : {Int64, Int64}?
      until input.eof?
        @scratch.clear
        line_number = input.line_number
        byte_offset = input.byte_offset
        read_line(input, @scratch, line_number, byte_offset)
        line = @scratch.to_slice
        next if line.all?(&.unsafe_chr.ascii_whitespace?)

        if terminator_line?(line)
          recover parse_error("Terminator #{@terminator.inspect} without an entry", line_number, byte_offset),
            "skipped the line", lenient
        elsif header.nil? || (line.size >= header.size && line[0, header.size] == header)
          return {line_number, byte_offset}
        else
          recover parse_error("Expected #{@header.inspect} at the start of an entry", line_number, byte_offset),
            "skipped the line", lenient
        end
      end
      @scratch.clear
      nil
    end

    private def terminator_line?(line : Bytes) : Bool
      terminator = @terminator.try(&.to_slice)
      return false unless terminator && line.size >= terminator.size && line[0, terminator.size] == terminator
      line[terminator.size..].all?(&.unsafe_chr.ascii_whitespace?)
    end

    private def entry(line_number : Int64, byte_offset : Int64) : RawEntry
      slice = @scratch.to_slice
      RawEntry.new(Slice.new(slice.to_unsafe, slice.size, read_only: true), line_number, byte_offset, @format)
    end
  end
end
