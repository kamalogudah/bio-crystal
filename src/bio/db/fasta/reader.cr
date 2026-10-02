module Bio::Fasta
  # Lazily parses FASTA records from an `IO`.
  #
  # Records are produced one at a time with `#next` or `#each`. The reader keeps
  # only a fixed-size input buffer and the record being built, so memory use is
  # bounded by the largest record, not by the input size. It never seeks, so
  # pipes, sockets, `STDIN`, and decompressing streams work as input.
  #
  # ```
  # Bio::Fasta::Reader.new(IO::Memory.new(">a first\nAC\nGT\n>b\n")).each do |record|
  #   puts "#{record.entry_id}: #{record.seq}" # => "a: ACGT", then "b: "
  # end
  # ```
  #
  # Malformed input raises `Bio::ParseError` with the format, the 1-based line
  # number, the 0-based byte offset, and the entry ID of the current record.
  # With `lenient: true` the reader logs those errors as warnings and recovers
  # instead. See `Bio::Fasta` for the accepted syntax and the recovery rules.
  #
  # ```
  # input = IO::Memory.new(">a\nAC1GT\n")
  # Bio::Fasta::Reader.new(input, lenient: true).first.seq # => "ACGT"
  # ```
  #
  # Each record owns its strings. The reader reuses its input buffer and
  # scratch buffers for the next record, but records it already returned never
  # change, so they can be collected or kept after reading continues.
  #
  # The reader does not close *io*; use `.open` to read a file by path.
  class Reader
    include Iterator(Bio::Sequence)

    # Bytes read from the underlying `IO` per call.
    BUFFER_SIZE = 64 * 1024

    # 1-based line number of the next unread byte.
    getter line_number : Int64 = 1_i64

    @buffer : Bytes
    @pos = 0
    @limit = 0
    # Absolute byte offset of `@buffer[0]` in the input.
    @buffer_offset = 0_i64
    @eof = false
    @header = IO::Memory.new
    @residues = IO::Memory.new
    # Lenient mode: the first invalid byte on the current line, and how many.
    @invalid : Bio::ParseError? = nil
    @invalid_count = 0

    # Returns `true` if malformed input is logged and skipped instead of raised.
    getter? lenient : Bool

    # *line_number* and *byte_offset* give the position of *io*'s first byte
    # in a larger input, so errors point into that input (as when parsing one
    # entry cut by `Bio::FlatFile`).
    def initialize(@io : IO, buffer_size : Int32 = BUFFER_SIZE, *, @lenient : Bool = false,
                   @line_number : Int64 = 1_i64, byte_offset : Int64 = 0_i64)
      raise ArgumentError.new("buffer_size must be positive") unless buffer_size > 0
      @buffer = Bytes.new(buffer_size)
      @buffer_offset = byte_offset
    end

    # Opens the file at *path*, yields a reader over it, and closes the file
    # when the block returns.
    def self.open(path : Path | String, *, lenient : Bool = false, & : Reader -> T) : T forall T
      File.open(path, "rb") { |file| yield new(file, lenient: lenient) }
    end

    # Parses and returns the next record, or `Iterator::Stop::INSTANCE` at the
    # end of the input.
    def next : Bio::Sequence | Iterator::Stop
      return stop unless skip_to_header

      definition = read_definition
      entry_id = definition.try { |text| Fasta.first_word(text) }
      Bio::Sequence.new(read_residues(entry_id), entry_id: entry_id, definition: definition)
    end

    # Skips blank lines up to the next `>`. Returns `false` at end of input.
    private def skip_to_header : Bool
      while byte = peek_byte
        return true if byte == HEADER_START

        case BYTE_CLASS.unsafe_fetch(byte)
        when BYTE_SPACE
          @pos += 1
        when BYTE_NEWLINE
          @pos += 1
          @line_number += 1
        else
          recover parse_error("Expected '>' at the start of a record, found #{Fasta.describe_byte(byte)}", nil),
            "skipped the line"
          skip_line
        end
      end
      false
    end

    # Consumes the rest of the current line, including its newline.
    private def skip_line : Nil
      while fill
        window = @buffer[@pos, @limit - @pos]
        if newline = window.index('\n'.ord.to_u8)
          @pos += newline + 1
          @line_number += 1
          return
        end
        @pos = @limit
      end
    end

    # Consumes a header line, starting at its `>`, and returns its stripped text.
    private def read_definition : String?
      header_line = @line_number
      header_offset = offset
      @pos += 1
      @header.clear

      while fill
        window = @buffer[@pos, @limit - @pos]
        if newline = window.index('\n'.ord.to_u8)
          @header.write(window[0, newline])
          @pos += newline + 1
          @line_number += 1
          break
        end
        @header.write(window)
        @pos = @limit
      end

      text = Fasta.strip_ascii(@header.to_slice)
      return if text.empty?

      definition = String.new(text)
      unless definition.valid_encoding?
        entry_id = Fasta.first_word(definition)
        recover Bio::ParseError.new("Header is not valid UTF-8", format: FORMAT_NAME,
          line_number: header_line, byte_offset: header_offset,
          entry_id: entry_id.valid_encoding? ? entry_id : nil), "replaced invalid bytes with U+FFFD"
        definition = definition.scrub
      end
      definition
    end

    # Consumes sequence lines up to the next header or end of input.
    private def read_residues(entry_id : String?) : String
      @residues.clear
      while byte = peek_byte
        break if byte == HEADER_START
        read_residue_line(entry_id)
      end
      String.new(@residues.to_slice)
    end

    # Consumes one sequence line, including its newline, keeping only residues.
    # In lenient mode, invalid bytes are dropped and reported once per line.
    private def read_residue_line(entry_id : String?) : Nil
      while fill
        buffer = @buffer
        limit = @limit
        index = run_start = @pos

        while index < limit
          byte = buffer.unsafe_fetch(index)
          case BYTE_CLASS.unsafe_fetch(byte)
          when BYTE_RESIDUE
            index += 1
          when BYTE_SPACE
            @residues.write(buffer[run_start, index - run_start]) if index > run_start
            index += 1
            run_start = index
          when BYTE_NEWLINE
            @residues.write(buffer[run_start, index - run_start]) if index > run_start
            @pos = index + 1
            report_invalid if @invalid
            @line_number += 1
            return
          else
            invalid_byte(index, entry_id)
            @residues.write(buffer[run_start, index - run_start]) if index > run_start
            index += 1
            run_start = index
          end
        end

        @residues.write(buffer[run_start, limit - run_start]) if limit > run_start
        @pos = limit
      end
      report_invalid if @invalid
    end

    # Handles the invalid byte at buffer *index*: raises in strict mode, counts
    # it in lenient mode. Kept out of the scanning loop.
    @[NoInline]
    private def invalid_byte(index : Int32, entry_id : String?) : Nil
      unless @invalid
        @pos = index
        error = parse_error("Invalid sequence character #{Fasta.describe_byte(@buffer[index])}", entry_id)
        raise error unless @lenient
        @invalid = error
      end
      @invalid_count += 1
    end

    # Logs the invalid bytes counted on the line just finished.
    private def report_invalid : Nil
      if error = @invalid
        count = @invalid_count
        Log.warn(exception: error) { "#{error.message}; dropped #{count} invalid byte#{count == 1 ? "" : "s"} on this line" }
      end
      @invalid = nil
      @invalid_count = 0
    end

    # Raises *error* in strict mode; logs it with the recovery *action* in
    # lenient mode.
    private def recover(error : Bio::ParseError, action : String) : Nil
      raise error unless @lenient
      Log.warn(exception: error) { "#{error.message}; #{action}" }
    end

    private def peek_byte : UInt8?
      @buffer.unsafe_fetch(@pos) if fill
    end

    # Ensures at least one unread byte is buffered. Returns `false` at end of input.
    private def fill : Bool
      return true if @pos < @limit
      return false if @eof

      @buffer_offset += @limit
      @pos = 0
      @limit = @io.read(@buffer)
      @eof = @limit == 0
      !@eof
    end

    private def offset : Int64
      @buffer_offset + @pos
    end

    private def parse_error(message : String, entry_id : String?) : Bio::ParseError
      Bio::ParseError.new(message, format: FORMAT_NAME, line_number: @line_number,
        byte_offset: offset, entry_id: entry_id)
    end
  end
end
