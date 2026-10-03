require "log"
require "../db"
require "../errors"
require "../format_detector"
require "../io/flat_file"
require "../sequence"
require "./fasta"

module Bio
  # One FASTQ record: a sequence with one quality character per residue.
  #
  # ```
  # Bio::Fastq::Reader.new(IO::Memory.new("@r1 demo\nACGT\n+\nII5#\n"), encoding: :sanger).each do |read|
  #   read.entry_id                             # => "r1"
  #   read.quality_scores.try(&.to_a)           # => [40, 40, 20, 2]
  #   read.mask_with_quality_score(20, 'N').seq # => "ACGN"
  # end
  # ```
  #
  # `Reader` streams records from any `IO` as `Bio::Sequence`, and `Writer`
  # writes them back. This class is the `Bio::DB` entry for reading FASTQ
  # through `Bio::FlatFile`: it keeps the quality characters as read.
  #
  # ## Quality encodings
  #
  # The FASTQ variant (`Encoding::Sanger`, `Encoding::Solexa`, or
  # `Encoding::Illumina13`) decides what score each quality character stands
  # for. It is always an explicit option and never guessed, not from one
  # record nor from many: a file of characters between `@` and `~` is valid
  # in all three. `Reader` and `Writer` require it. An entry read through
  # `Bio::FlatFile` has an encoding only when one was given (`.open`, or
  # `#with_encoding`); until then it has quality characters but no scores.
  #
  # ## Format policy
  #
  # Records follow the FASTQ format of Cock et al., *Nucleic Acids Research*
  # 38:1767 (2010):
  #
  # * A record starts with a line beginning with `@`. Its *definition* is the
  #   rest of that line without surrounding whitespace, and its *entry ID* the
  #   definition's first word. A bare `@` gives neither. The title must be
  #   valid UTF-8.
  # * Sequence lines follow, up to a line beginning with `+`. They may wrap
  #   and may be blank. Each byte must be a letter, `*`, `-`, or `.`;
  #   whitespace inside a line is an error, as in the reference files.
  # * The `+` line is bare or repeats the title.
  # * Quality lines follow until there is one character per residue. They may
  #   wrap, and a wrapped line may begin with `@` or `+`; lines are counted,
  #   not recognized. Each character must be printable ASCII without space
  #   (`!` to `~`) and, with an encoding, within that encoding's range.
  # * A record with no residues has no quality characters. Blank lines
  #   between records are ignored. LF and CRLF line endings are accepted, and
  #   the last line need not end with a newline.
  #
  # Records are read one at a time, so memory is bounded by the largest
  # record. Malformed input raises `Bio::ParseError` with the format
  # (`"FASTQ"`), the line number and byte offset of the offending byte, and
  # the entry ID. With `lenient: true` the readers log a warning to `Log`
  # (source `bio.fastq`) and recover where that is safe:
  #
  # | Malformed input | Strict | Lenient |
  # | --- | --- | --- |
  # | Non-blank line where a record should start with `@` | raises | skips the line |
  # | Title that is not valid UTF-8 | raises | replaces invalid bytes with U+FFFD |
  # | `+` line with a different title | raises | ignores it |
  # | Quality character below the encoding's range | raises | raises it to the lowest character |
  # | Invalid sequence byte (including whitespace) | raises | raises |
  # | Quality byte outside `!` to `~` | raises | raises |
  # | No `+` line, or quality longer or shorter than the sequence | raises | raises |
  #
  # The last three leave the record's length or end unknown, so they are
  # never recovered from.
  #
  # ## Conversion and round trips
  #
  # `#to_biosequence` and `Reader` give a `Bio::Sequence` with `entry_id`,
  # `definition`, `seq`, the decoded `quality_scores`, and the encoding's
  # `quality_score_type`. `Writer` writes those fields back; parsing its
  # output with the same encoding gives an equal record. Line width and a
  # repeated title on the `+` line are layout: `Writer` writes them on
  # request, so the reference files round-trip byte for byte, but they are
  # not part of the record.
  #
  # ## Detection
  #
  # Requiring this file registers `"FASTQ"` with `Bio::FormatDetector` and
  # this class with `Bio::FlatFile::AutoDetect`. Input is detected as FASTQ
  # when its first non-blank byte is `@` and the next line, if the inspected
  # bytes reach it, is blank or starts with a residue or `+`. Detection does
  # not choose an encoding: entries from `Bio::FlatFile.auto` have none until
  # `#with_encoding` gives them one.
  class Fastq < DB
    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "FASTQ"

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.fastq")

    # :nodoc:
    TITLE_START = '@'.ord.to_u8
    # :nodoc:
    PLUS_START = '+'.ord.to_u8
    # :nodoc:
    MIN_QUALITY_CHAR = '!'.ord.to_u8
    # :nodoc:
    MAX_QUALITY_CHAR = '~'.ord.to_u8

    # The first word of the definition, or `nil` for a bare `@`.
    getter entry_id : String?

    # The title line without `@` and surrounding whitespace, or `nil`.
    getter definition : String?

    # The residues, without line breaks.
    getter seq : String

    # The quality characters as read, one per residue.
    getter quality_string : String

    # The variant the quality characters are decoded with, or `nil` if none
    # was given.
    getter encoding : Encoding?

    # Position of the record's `@` line in the input it was read from.
    getter line_number : Int64
    getter byte_offset : Int64

    @biosequence : Bio::Sequence? = nil

    # Creates a record from its title (without `@`), residues, and quality
    # characters.
    #
    # Raises `ArgumentError` if a residue or quality character is invalid, the
    # two differ in length, or a quality character is outside *encoding*'s
    # range.
    def initialize(definition : String?, @seq : String, @quality_string : String, *,
                   @encoding : Encoding? = nil, @line_number : Int64 = 1_i64, @byte_offset : Int64 = 0_i64)
      @definition = definition.try { |text| String.new(Fasta.strip_ascii(text.to_slice)).presence }
      @entry_id = @definition.try { |text| Fasta.first_word(text) }
      if invalid = @seq.each_byte.index { |byte| Fasta::BYTE_CLASS.unsafe_fetch(byte) != Fasta::BYTE_RESIDUE }
        raise ArgumentError.new("Invalid FASTQ residue #{Fasta.describe_byte(@seq.byte_at(invalid))} at index #{invalid}")
      end
      if @quality_string.bytesize != @seq.bytesize
        raise ArgumentError.new("#{@quality_string.bytesize} quality characters for #{@seq.bytesize} residues")
      end
      if index = invalid_quality_index(@encoding)
        range = @encoding.try { |encoding| " for #{encoding.label}" }
        raise ArgumentError.new("Invalid quality character #{Fasta.describe_byte(@quality_string.byte_at(index))} " \
                                "at index #{index}#{range}")
      end
    end

    # :nodoc:
    #
    # Creates a record from fields the parser has already checked.
    def initialize(@definition : String?, @entry_id : String?, @seq : String, @quality_string : String,
                   @encoding : Encoding?, @line_number : Int64, @byte_offset : Int64)
    end

    # Parses a text holding exactly one FASTQ record.
    #
    # Raises `Bio::ParseError` if *text* is malformed or holds no record or
    # more than one.
    def self.new(text : String, *, encoding : Encoding? = nil, lenient : Bool = false) : Fastq
      from_flat_file(FlatFile::RawEntry.new(text, format: FORMAT_NAME), lenient: lenient, encoding: encoding)
    end

    # A splitter that cuts FASTQ input into records. See `Splitter`.
    def self.flat_file_splitter : FlatFile::Splitter
      Splitter.new
    end

    # Parses one raw entry holding exactly one record, decoding its quality
    # characters with *encoding* when one is given.
    #
    # *parser* is reused between entries by `.open`.
    def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false,
                            encoding : Encoding? = nil, parser : Parser = Parser.new) : Fastq
      buffer = FlatFile::Buffer.new(entry.to_io, entry.byte_size.clamp(FormatDetector::HEAD_SIZE, FlatFile::Buffer::CAPACITY))
      parser.line_base = entry.line_number - 1
      parser.offset_base = entry.byte_offset
      unless parser.scan(buffer, lenient)
        raise ParseError.new("Expected a FASTQ record", format: FORMAT_NAME,
          line_number: entry.line_number, byte_offset: entry.byte_offset)
      end

      definition = parser.definition(lenient)
      entry_id = definition.try { |text| Fasta.first_word(text) }
      parser.check_plus(entry_id, lenient)
      seq = parser.residues(entry_id)
      quality = String.new(parser.quality_chars(entry_id, encoding, lenient))
      unless parser.blank_rest?(buffer)
        raise ParseError.new("Expected one FASTQ record, found more", format: FORMAT_NAME,
          line_number: entry.line_number, byte_offset: entry.byte_offset, entry_id: entry_id)
      end
      new(definition, entry_id, seq, quality, encoding, parser.line_number, parser.byte_offset)
    end

    # Returns a reader of FASTQ entries decoded with *encoding* from *io*.
    # See `Bio::FlatFile.open` for the other options.
    def self.open(io : IO, *, encoding : Encoding, lenient : Bool = false, gzip : Bool? = nil,
                  sync_close : Bool = false, path : String? = nil) : FlatFile::Reader(Fastq)
      parser = Parser.new
      FlatFile::Reader(Fastq).new(io, flat_file_splitter, lenient: lenient, gzip: gzip, sync_close: sync_close,
        path: path) { |raw, lenient_mode| from_flat_file(raw, lenient: lenient_mode, encoding: encoding, parser: parser) }
    end

    # Yields a reader of FASTQ entries decoded with *encoding* from *io*, and
    # closes what the reader owns when the block returns. Leaves *io* open
    # unless *sync_close*.
    def self.open(io : IO, *, encoding : Encoding, lenient : Bool = false, gzip : Bool? = nil,
                  sync_close : Bool = false, &)
      reader = open(io, encoding: encoding, lenient: lenient, gzip: gzip, sync_close: sync_close)
      begin
        yield reader
      ensure
        reader.close
      end
    end

    # Opens the file at *path* and yields a reader of FASTQ entries decoded
    # with *encoding*, closing the file when the block returns. Gzip files are
    # decompressed.
    def self.open(path : Path | String, *, encoding : Encoding, lenient : Bool = false, gzip : Bool? = nil, &)
      File.open(path, "rb") do |file|
        reader = open(file, encoding: encoding, lenient: lenient, gzip: gzip, path: path.to_s)
        begin
          yield reader
        ensure
          reader.close
        end
      end
    end

    # Returns a copy whose quality characters are decoded with *encoding*.
    #
    # Raises `Bio::ParseError`, with this record's position, if a character
    # is outside *encoding*'s range.
    def with_encoding(encoding : Encoding) : Fastq
      if index = invalid_quality_index(encoding)
        raise ParseError.new("Quality character #{Fasta.describe_byte(@quality_string.byte_at(index))} " \
                             "at index #{index} is outside the #{encoding.label} range",
          format: FORMAT_NAME, line_number: @line_number, byte_offset: @byte_offset, entry_id: @entry_id)
      end
      Fastq.new(@definition, @entry_id, @seq, @quality_string, encoding, @line_number, @byte_offset)
    end

    # The number of residues.
    def size : Int32
      @seq.bytesize
    end

    # The decoded quality scores, on the scale of `#encoding`.
    #
    # Raises `ArgumentError` if the record has no encoding.
    def quality_scores : Slice(Int32)
      to_biosequence.quality_scores || Slice(Int32).empty
    end

    # The error probability of each residue. Raises `ArgumentError` if the
    # record has no encoding.
    def error_probabilities : Array(Float64)
      to_biosequence.error_probabilities || [] of Float64
    end

    # Returns the record as a `Bio::Sequence` with residues scoring below
    # *threshold* replaced by *mask*. See
    # `Bio::Sequence#mask_with_quality_score`. Raises `ArgumentError` if the
    # record has no encoding.
    def mask(threshold : Int, mask : String | Char = 'n') : Bio::Sequence
      to_biosequence.mask_with_quality_score(threshold, mask)
    end

    # Returns the record as a `Bio::Sequence` with decoded quality scores. See
    # "Conversion and round trips".
    #
    # Raises `ArgumentError` if the record has no encoding: the scores would
    # have to be guessed.
    def to_biosequence : Bio::Sequence
      @biosequence ||= begin
        encoding = required_encoding
        chars = @quality_string.to_slice
        scores = Slice(Int32).new(chars.size) { |index| encoding.decode(chars.unsafe_fetch(index)) }
        Bio::Sequence.new(@seq, entry_id: @entry_id, definition: @definition,
          quality_scores: Slice.new(scores.to_unsafe, scores.size, read_only: true),
          quality_score_type: encoding.quality_score_type)
      end
    end

    # Returns `true` if both have the same definition, residues, quality
    # characters, and encoding.
    def ==(other : Fastq) : Bool
      @definition == other.definition && @seq == other.seq && @quality_string == other.quality_string &&
        @encoding == other.encoding
    end

    # The record as four lines, with its quality characters as read. Needs no
    # encoding.
    def to_s(io : IO) : Nil
      io << '@' << Fasta.header_for(Bio::Sequence.new("", entry_id: @entry_id, definition: @definition), FORMAT_NAME)
      io << '\n' << @seq << "\n+\n" << @quality_string << '\n'
    end

    private def required_encoding : Encoding
      @encoding || raise ArgumentError.new(
        "FASTQ record #{@entry_id.inspect} has no quality encoding; " \
        "read it with Bio::Fastq.open(..., encoding:) or call #with_encoding")
    end

    # The index of the first character outside `!` to `~`, or outside
    # *encoding*'s range.
    private def invalid_quality_index(encoding : Encoding?) : Int32?
      min_char = encoding.try(&.min_char) || MIN_QUALITY_CHAR
      @quality_string.each_byte.index { |byte| !(min_char <= byte <= MAX_QUALITY_CHAR) }
    end

    # Returns `true` if *head*, the first bytes of an input, looks like FASTQ.
    # See "Detection" above.
    def self.detect?(head : Bytes) : Bool
      start = head.index { |byte| !byte.unsafe_chr.ascii_whitespace? }
      return false unless start && head[start] == TITLE_START

      newline = head.index('\n'.ord.to_u8, start) || return true
      byte = head[newline + 1]? || return true
      byte == PLUS_START || byte == '\n'.ord || byte == '\r'.ord ||
        Fasta::BYTE_CLASS.unsafe_fetch(byte) == Fasta::BYTE_RESIDUE
    end
  end
end

require "./fastq/encoding"
require "./fastq/parser"
require "./fastq/splitter"
require "./fastq/reader"
require "./fastq/writer"

Bio::FormatDetector.register(Bio::Fastq::FORMAT_NAME) { |head| Bio::Fastq.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::Fastq::FORMAT_NAME, Bio::Fastq)
Bio::Sequence::Format.register("fastq", Bio::Fastq::Formatter.new(encoding: :sanger))
Bio::Sequence::Format.register("fastq_sanger", Bio::Fastq::Formatter.new(encoding: :sanger))
Bio::Sequence::Format.register("fastq_solexa", Bio::Fastq::Formatter.new(encoding: :solexa))
Bio::Sequence::Format.register("fastq_illumina", Bio::Fastq::Formatter.new(encoding: :illumina13))
