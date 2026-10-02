module Bio::FlatFile
  # Streams parsed entries of type `T` from an input.
  #
  # A reader cuts the input into raw entries with a `Splitter` and parses each
  # with its parser block. It keeps one `Buffer` and the entry being parsed, so
  # memory is bounded by the largest entry. `Bio::FlatFile.open` and
  # `Bio::FlatFile.auto` create readers for registered entry classes; build
  # one directly for any other entry type:
  #
  # ```
  # splitter = Bio::FlatFile::Delimited.new("lines", terminator: "//")
  # reader = Bio::FlatFile::Reader(String).new(IO::Memory.new("a\n//\nb\n//\n"), splitter) do |raw, _lenient|
  #   raw.to_s.lines.first
  # end
  # reader.to_a # => ["a", "b"]
  # ```
  #
  # Entries are produced lazily with `#next` and `#each`; the reader never
  # seeks. Parsed entries own their data (the parser copies what it keeps), so
  # they stay valid after the reader moves on. `#next_raw` returns the next
  # entry unparsed, borrowed until the following read.
  class Reader(T)
    include Iterator(T)

    # The name of the format being read, from the splitter.
    getter format : String

    # The path the input was opened from, or `nil` for an `IO`.
    getter path : String?

    # Returns `true` if malformed input is logged and recovered from instead
    # of raised.
    getter? lenient : Bool

    # Returns `true` once `#close` has been called.
    getter? closed : Bool = false

    @last : RawEntry? = nil

    # Creates a reader over *io*, cutting it with *splitter* and parsing each
    # raw entry with the block, which receives the entry and *lenient*.
    #
    # Gzip input is decompressed transparently; see `Bio::FlatFile.uncompressed`
    # for *gzip*. `#close` closes *io* only with *sync_close*.
    def self.new(io : IO, splitter : Splitter, *, lenient : Bool = false, gzip : Bool? = nil,
                 sync_close : Bool = false, path : String? = nil, &parser : RawEntry, Bool -> T) : self
      input = FlatFile.uncompressed(io, gzip: gzip, sync_close: sync_close)
      closer = sync_close || !input.same?(io) ? input : nil
      new(Buffer.new(input), splitter, closer: closer, lenient: lenient, path: path, &parser)
    end

    # :nodoc:
    #
    # Reads from *input*, which may already hold buffered bytes (after
    # detection). `#close` closes *closer*.
    def initialize(@input : Buffer, @splitter : Splitter, *, @closer : IO?, @lenient : Bool, @path : String?,
                   &@parser : RawEntry, Bool -> T)
      @format = @splitter.format
    end

    # Parses and returns the next entry, or `Iterator::Stop::INSTANCE` at the
    # end of the input.
    def next : T | Iterator::Stop
      raw = next_raw || return stop
      @parser.call(raw, @lenient)
    end

    # Returns the next entry unparsed, or `nil` at the end of the input.
    #
    # The entry's bytes are borrowed from the splitter and are overwritten by
    # the next read; call `RawEntry#to_s` to keep a copy.
    def next_raw : RawEntry?
      raise IO::Error.new("Closed flat file") if @closed
      @last = @splitter.next_entry(@input, @lenient)
    end

    # A copy of the text of the entry read last, or `nil` before the first
    # entry and at the end of the input.
    def entry_raw : String?
      @last.try(&.to_s)
    end

    # The 0-based offset of the first byte of the entry read last.
    def entry_start_pos : Int64?
      @last.try(&.byte_offset)
    end

    # The offset just past the last byte of the entry read last.
    def entry_ended_pos : Int64?
      @last.try(&.end_offset)
    end

    # The 1-based line number of the first line of the entry read last.
    def entry_line_number : Int64?
      @last.try(&.line_number)
    end

    # The number of (decompressed) bytes consumed so far.
    def pos : Int64
      @input.byte_offset
    end

    # Returns `true` if no input is left.
    def eof? : Bool
      @input.eof?
    end

    # Stops reading and closes the input this reader owns: a decompressing
    # wrapper it created, and the original `IO` when opened from a path or
    # with `sync_close`. Closing twice does nothing.
    def close : Nil
      return if @closed
      @closed = true
      @closer.try(&.close)
    end
  end
end
