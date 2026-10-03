class Bio::Fastq < Bio::DB
  # Lazily parses FASTQ records from an `IO` as `Bio::Sequence`, decoding
  # quality characters with an explicit `Encoding`.
  #
  # ```
  # input = IO::Memory.new("@r1\nACGT\n+\nIII#\n@r2\nGG\n+r2\n!!\n")
  # Bio::Fastq::Reader.new(input, encoding: :sanger).map { |read| read.quality_scores.try(&.to_a) }.to_a
  # # => [[40, 40, 40, 2], [0, 0]]
  # ```
  #
  # The reader keeps a fixed-size input buffer and the record being read, so
  # memory is bounded by the largest record, not by the input. It never
  # seeks: pipes, sockets, `STDIN`, and decompressing streams work as input.
  # Records may wrap their sequence and quality lines.
  #
  # There is no default *encoding*: the same characters mean different scores
  # in each variant, and the reader never guesses which. A quality character
  # outside the encoding's range raises `Bio::ParseError`; see `Bio::Fastq`
  # for the syntax, the error context, and what `lenient: true` recovers from.
  #
  # Each record owns its strings and scores; the reader reuses only its own
  # buffers. The reader does not close *io*; use `.open` to read a file by
  # path, or `Bio::Fastq.open` for gzip input.
  class Reader
    include Iterator(Bio::Sequence)

    # The variant quality characters are decoded with.
    getter encoding : Encoding

    # Returns `true` if malformed input is logged and recovered from instead
    # of raised.
    getter? lenient : Bool

    @input : FlatFile::Buffer
    @parser = Parser.new

    # *line_number* and *byte_offset* give the position of *io*'s first byte
    # in a larger input, so errors point into that input.
    def initialize(io : IO, *, @encoding : Encoding, @lenient : Bool = false,
                   buffer_size : Int32 = FlatFile::Buffer::CAPACITY,
                   line_number : Int64 = 1_i64, byte_offset : Int64 = 0_i64)
      @input = FlatFile::Buffer.new(io, buffer_size)
      @parser.line_base = line_number - 1
      @parser.offset_base = byte_offset
    end

    # Opens the file at *path*, yields a reader over it, and closes the file
    # when the block returns.
    def self.open(path : Path | String, *, encoding : Encoding, lenient : Bool = false,
                  & : Reader -> T) : T forall T
      File.open(path, "rb") { |file| yield new(file, encoding: encoding, lenient: lenient) }
    end

    # The 1-based line number of the next unread line.
    def line_number : Int64
      @input.line_number + @parser.line_base
    end

    # Parses and returns the next record, or `Iterator::Stop::INSTANCE` at the
    # end of the input.
    def next : Bio::Sequence | Iterator::Stop
      return stop unless @parser.scan(@input, @lenient)

      definition = @parser.definition(@lenient)
      entry_id = definition.try { |text| Fasta.first_word(text) }
      @parser.check_plus(entry_id, @lenient)
      seq = @parser.residues(entry_id)
      chars = @parser.quality_chars(entry_id, @encoding, @lenient)

      offset = @encoding.offset
      scores = Slice(Int32).new(chars.size) { |index| chars.unsafe_fetch(index).to_i32 - offset }
      Bio::Sequence.new(seq, entry_id: entry_id, definition: definition,
        quality_scores: Slice.new(scores.to_unsafe, scores.size, read_only: true),
        quality_score_type: @encoding.quality_score_type)
    end
  end
end
