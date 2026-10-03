module Bio::FlatFile
  # A fixed-size read buffer over an `IO` that tracks the line number and byte
  # offset of the next unread byte.
  #
  # Splitters read input through a `Buffer` one line at a time. It never
  # seeks and never holds more than its capacity, so it works on pipes,
  # sockets, `STDIN`, and decompressing streams, and memory stays bounded no
  # matter how long the input or its lines are.
  #
  # ```
  # buffer = Bio::FlatFile::Buffer.new(IO::Memory.new("ID   a\n//\n"))
  # line = IO::Memory.new
  # buffer.read_line(line) # => true
  # line.to_s              # => "ID   a\n"
  # buffer.line_number     # => 2
  # buffer.byte_offset     # => 7
  # ```
  class Buffer
    # Raised by `#read_line` when a line would grow its target past the
    # requested size. Splitters turn it into a `Bio::ParseError`.
    class LimitError < Bio::Error
      # The size that would have been exceeded.
      getter limit : Int64

      def initialize(@limit : Int64)
        super("Entry exceeds #{@limit} bytes")
      end
    end

    # Default capacity in bytes. It must hold at least
    # `Bio::FormatDetector::HEAD_SIZE` bytes for detection.
    CAPACITY = 64 * 1024

    # The 1-based line number of the next unread byte.
    getter line_number : Int64 = 1_i64

    # The underlying input.
    getter io : IO

    @buffer : Bytes
    @pos = 0
    @limit = 0
    # Absolute byte offset of `@buffer[0]` in the input.
    @buffer_offset = 0_i64
    @eof = false

    def initialize(@io : IO, capacity : Int32 = CAPACITY)
      raise ArgumentError.new("capacity must be at least #{FormatDetector::HEAD_SIZE}") if capacity < FormatDetector::HEAD_SIZE
      @buffer = Bytes.new(capacity)
    end

    # The 0-based offset of the next unread byte in the input.
    def byte_offset : Int64
      @buffer_offset + @pos
    end

    # Returns `true` once every byte of the input has been consumed.
    def eof? : Bool
      !fill
    end

    # Returns up to *size* unread bytes without consuming them, reading more
    # input if fewer are buffered. The result is shorter only at the end of the
    # input. It is a view of the buffer and changes on the next read.
    #
    # Raises `ArgumentError` if *size* exceeds the capacity.
    def peek(size : Int32) : Bytes
      raise ArgumentError.new("Cannot peek #{size} bytes with a #{@buffer.size}-byte buffer") if size > @buffer.size
      until @limit - @pos >= size || @eof
        compact
        read = @io.read(@buffer[@limit, @buffer.size - @limit])
        if read == 0
          @eof = true
        else
          @limit += read
        end
      end
      @buffer[@pos, Math.min(size, @limit - @pos)]
    end

    # Returns `true` if the next unread line starts with *prefix*. Consumes
    # nothing.
    def line_starts_with?(prefix : Bytes) : Bool
      peek(prefix.size) == prefix
    end

    # Appends the next line, including its `\n` if it has one, to *into* and
    # consumes it. Returns `false`, appending nothing, at the end of the input.
    #
    # With *max_size*, raises `LimitError` once *into* would grow beyond
    # *max_size* bytes, before appending the chunk that crosses it, so a line
    # longer than the limit is never fully buffered.
    def read_line(into : IO::Memory, max_size : Int64? = nil) : Bool
      return false unless fill

      while fill
        window = @buffer[@pos, @limit - @pos]
        newline = window.index('\n'.ord.to_u8)
        chunk = newline ? window[0, newline + 1] : window
        if max_size && into.size + chunk.size > max_size
          raise LimitError.new(max_size)
        end
        into.write(chunk)
        @pos += chunk.size
        if newline
          @line_number += 1
          return true
        end
      end
      true
    end

    # Copies up to `slice.size` unread bytes into *slice* and consumes them.
    # Returns how many were copied, `0` only at the end of the input.
    # `#line_number` advances past every `\n` copied.
    #
    # A parser uses it to hand the rest of its input to another reader, as
    # `Bio::GFF3::Reader` does with an embedded FASTA section.
    def read(slice : Bytes) : Int32
      return 0 if slice.empty? || !fill

      count = Math.min(slice.size, @limit - @pos)
      chunk = @buffer[@pos, count]
      slice.copy_from(chunk.to_unsafe, count)
      @line_number += chunk.count('\n'.ord.to_u8)
      @pos += count
      count
    end

    # Consumes the next line without keeping it. Returns `false` at the end of
    # the input.
    def skip_line : Bool
      return false unless fill

      while fill
        window = @buffer[@pos, @limit - @pos]
        if newline = window.index('\n'.ord.to_u8)
          @pos += newline + 1
          @line_number += 1
          return true
        end
        @pos = @limit
      end
      true
    end

    # Ensures at least one unread byte is buffered. Returns `false` at the end
    # of the input.
    private def fill : Bool
      return true if @pos < @limit
      return false if @eof

      @buffer_offset += @limit
      @pos = 0
      @limit = @io.read(@buffer)
      @eof = @limit == 0
      !@eof
    end

    # Moves the unread bytes to the start of the buffer.
    private def compact : Nil
      return if @pos == 0
      unread = @limit - @pos
      @buffer.to_unsafe.move_from(@buffer.to_unsafe + @pos, unread) if unread > 0
      @buffer_offset += @pos
      @pos = 0
      @limit = unread
    end
  end
end
