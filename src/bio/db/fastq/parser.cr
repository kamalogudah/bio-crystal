class Bio::Fastq < Bio::DB
  # :nodoc:
  #
  # Cuts one FASTQ record at a time from a `Bio::FlatFile::Buffer` and checks
  # its fields. `Reader`, `Splitter`, and `Bio::Fastq.from_flat_file` share
  # it, so they find the same boundaries and raise the same errors.
  #
  # `#scan` only finds the record's lines, by structure: the title line, the
  # sequence lines up to the `+` line, then quality lines until there is one
  # quality character per residue. The methods after it check the fields of
  # the scanned record. Every buffer is reused by the next `#scan`.
  class Parser
    # Where a sequence or quality line starts: its first byte's index in the
    # joined field, and its position in the input.
    record LineStart, index : Int32, line_number : Int64, byte_offset : Int64

    # The title line after `@`, without its line break.
    getter title = IO::Memory.new
    # The `+` line after `+`, without its line break.
    getter plus = IO::Memory.new
    # The sequence lines joined, without line breaks.
    getter sequence = IO::Memory.new
    # The quality lines joined, without line breaks.
    getter quality = IO::Memory.new

    # Position of the record's `@` line.
    getter line_number = 1_i64
    getter byte_offset = 0_i64

    # Added to the buffer's positions, for a buffer over part of an input.
    property line_base = 0_i64
    property offset_base = 0_i64

    @plus_line_number = 1_i64
    @plus_byte_offset = 0_i64
    @sequence_lines = [] of LineStart
    @quality_lines = [] of LineStart
    @line = IO::Memory.new

    def initialize(@format : String = FORMAT_NAME, @log : ::Log = Fastq::Log)
    end

    # Scans the next record. Returns `false` if only blank lines are left.
    #
    # Lines before a record's `@` raise, or are skipped with a warning when
    # *lenient*. Structural errors (no `+` line, a quality field longer or
    # shorter than the sequence) raise in both modes, since the record's end
    # is then unknown. Each line of the record, from its `@` on, is appended to
    # *tee*; *max_size* limits the size of *tee*.
    def scan(input : FlatFile::Buffer, lenient : Bool, tee : IO::Memory? = nil, max_size : Int64? = nil) : Bool
      {@title, @plus, @sequence, @quality}.each(&.clear)
      @sequence_lines.clear
      @quality_lines.clear
      return false unless scan_title(input, lenient, tee, max_size)

      loop do
        if input.eof?
          raise error("Record ends before its '+' line", input)
        end
        line_number, byte_offset = position(input)
        content = read_line(input, tee, max_size)
        if content[0]? == PLUS_START
          @plus.write(content + 1)
          @plus_line_number, @plus_byte_offset = line_number, byte_offset
          break
        elsif content[0]? == TITLE_START
          raise error("Expected a '+' line before the next record", line_number, byte_offset)
        end
        @sequence_lines << LineStart.new(@sequence.size.to_i32, line_number, byte_offset)
        @sequence.write(content)
      end

      residues = @sequence.size
      while @quality.size < residues
        if input.eof?
          raise error("Record ends with #{@quality.size} quality characters for #{residues} residues", input)
        end
        line_number, byte_offset = position(input)
        content = read_line(input, tee, max_size)
        @quality_lines << LineStart.new(@quality.size.to_i32, line_number, byte_offset)
        @quality.write(content)
        if @quality.size > residues
          raise error("#{@quality.size} quality characters for #{residues} residues", line_number, byte_offset)
        end
      end
      true
    end

    # Skips blank lines up to the record's `@` line and reads it.
    private def scan_title(input : FlatFile::Buffer, lenient : Bool, tee : IO::Memory?, max_size : Int64?) : Bool
      until input.eof?
        line_number, byte_offset = position(input)
        content = read_line(input, nil, max_size)
        next if content.all?(&.unsafe_chr.ascii_whitespace?)

        if content[0] == TITLE_START
          @line_number, @byte_offset = line_number, byte_offset
          @title.write(content + 1)
          tee.try(&.write(@line.to_slice))
          return true
        end
        recover error("Expected '@' at the start of a record, found #{Fasta.describe_byte(content[0])}",
          line_number, byte_offset, nil), "skipped the line", lenient
      end
      false
    end

    # Returns `true` if only blank lines are left in *input*.
    def blank_rest?(input : FlatFile::Buffer) : Bool
      until input.eof?
        return false unless read_line(input, nil, nil).all?(&.unsafe_chr.ascii_whitespace?)
      end
      true
    end

    # The title without surrounding whitespace, or `nil` if that is empty.
    # Invalid UTF-8 raises, or is replaced with U+FFFD when *lenient*.
    def definition(lenient : Bool) : String?
      text = Fasta.strip_ascii(@title.to_slice)
      return if text.empty?

      definition = String.new(text)
      unless definition.valid_encoding?
        recover error("Title is not valid UTF-8", @line_number, @byte_offset, nil),
          "replaced invalid bytes with U+FFFD", lenient
        definition = definition.scrub
      end
      definition
    end

    # Checks that the `+` line is bare or repeats the title. A different
    # title raises, or is ignored with a warning when *lenient*.
    def check_plus(entry_id : String?, lenient : Bool) : Nil
      repeated = Fasta.strip_ascii(@plus.to_slice)
      return if repeated.empty? || repeated == Fasta.strip_ascii(@title.to_slice)

      recover error("'+' line #{String.new(repeated).scrub.inspect} does not repeat the title",
        @plus_line_number, @plus_byte_offset, entry_id), "ignored it", lenient
    end

    # The residues. A byte that is not a letter, `*`, `-`, or `.` raises in
    # both modes: dropping it would leave the quality field longer.
    def residues(entry_id : String?) : String
      bytes = @sequence.to_slice
      if invalid = bytes.index { |byte| Fasta::BYTE_CLASS.unsafe_fetch(byte) != Fasta::BYTE_RESIDUE }
        line_number, byte_offset = locate(@sequence_lines, invalid)
        raise error("Invalid sequence character #{Fasta.describe_byte(bytes[invalid])}",
          line_number, byte_offset, entry_id)
      end
      String.new(bytes)
    end

    # The quality characters. A byte outside `!` to `~` raises in both modes.
    # With an *encoding*, a character below its range raises, or is raised to
    # the encoding's lowest character with a warning (once per record) when
    # *lenient*.
    def quality_chars(entry_id : String?, encoding : Encoding?, lenient : Bool) : Bytes
      bytes = @quality.to_slice
      if invalid = bytes.index { |byte| !(MIN_QUALITY_CHAR <= byte <= MAX_QUALITY_CHAR) }
        raise quality_error("Invalid quality character #{Fasta.describe_byte(bytes[invalid])}", invalid, entry_id)
      end
      return bytes unless encoding

      min_char = encoding.min_char
      if low = bytes.index { |byte| byte < min_char }
        message = "Quality character #{Fasta.describe_byte(bytes[low])} is outside the #{encoding.label} range " \
                  "(#{Fasta.describe_byte(min_char)} to '~')"
        recover quality_error(message, low, entry_id),
          "raised #{bytes.count(&.<(min_char))} to #{Fasta.describe_byte(min_char)}", lenient
        bytes.map! { |byte| Math.max(byte, min_char) }
      end
      bytes
    end

    private def quality_error(message : String, index : Int32, entry_id : String?) : Bio::ParseError
      line_number, byte_offset = locate(@quality_lines, index)
      error(message, line_number, byte_offset, entry_id)
    end

    # The input position of byte *index* of a joined field.
    private def locate(lines : Array(LineStart), index : Int32) : {Int64, Int64}
      line = lines[(lines.bsearch_index { |start| start.index > index } || lines.size) - 1]
      {line.line_number, line.byte_offset + index - line.index}
    end

    # The first word of the title, for error messages.
    private def title_word : String?
      text = Fasta.strip_ascii(@title.to_slice)
      Fasta.first_word(String.new(text).scrub) unless text.empty?
    end

    # Reads the next line into the line buffer and *tee*, and returns its
    # content without `\n` and a `\r` before it.
    private def read_line(input : FlatFile::Buffer, tee : IO::Memory?, max_size : Int64?) : Bytes
      @line.clear
      limit = max_size.try { |size| size - (tee.try(&.size) || 0) }
      line_number, byte_offset = position(input)
      begin
        input.read_line(@line, limit)
      rescue FlatFile::Buffer::LimitError
        raise error("Entry exceeds max_entry_size (#{max_size} bytes)", line_number, byte_offset)
      end
      tee.try(&.write(@line.to_slice))

      content = @line.to_slice
      content = content[0, content.size - 1] if content[-1]? == '\n'.ord
      content = content[0, content.size - 1] if content[-1]? == '\r'.ord
      content
    end

    private def position(input : FlatFile::Buffer) : {Int64, Int64}
      {input.line_number + @line_base, input.byte_offset + @offset_base}
    end

    private def recover(error : Bio::ParseError, action : String, lenient : Bool) : Nil
      raise error unless lenient
      @log.warn(exception: error) { "#{error.message}; #{action}" }
    end

    private def error(message : String, input : FlatFile::Buffer) : Bio::ParseError
      line_number, byte_offset = position(input)
      error(message, line_number, byte_offset)
    end

    private def error(message : String, line_number : Int64, byte_offset : Int64,
                      entry_id : String? = title_word) : Bio::ParseError
      Bio::ParseError.new(message, format: @format, line_number: line_number, byte_offset: byte_offset,
        entry_id: entry_id)
    end
  end
end
