require "log"
require "../../io/flat_file"
require "./format"

module Bio
  # One record of a numeric QUAL file (FASTA-formatted quality scores), as a
  # `Bio::DB` entry read through `Bio::FlatFile`.
  #
  # ```
  # input = IO::Memory.new(">read1 sample\n40 40 38\n12\n>read2\n30 -2\n")
  # Bio::FlatFile.open(Bio::FastaNumericFormat, input) do |file|
  #   file.map { |entry| {entry.entry_id, entry.data.to_a} }.to_a
  #   # => [{"read1", [40, 40, 38, 12]}, {"read2", [30, -2]}]
  # end
  # ```
  #
  # ## Format policy
  #
  # * A record starts with a line beginning with `>`. Its header follows the
  #   `Bio::Fasta` rules: the *definition* is the rest of the line without
  #   surrounding whitespace, the *entry ID* its first word, and it must be
  #   valid UTF-8. `#identifiers` parses it with `Bio::FastaDefline`.
  # * The data lines hold decimal integers separated by any ASCII whitespace,
  #   including line breaks, so a record may wrap anywhere between numbers.
  #   A number is an optional `-` followed by digits and must fit in an
  #   `Int32`; Solexa scores can be negative.
  # * A header with no data is a record with no scores. Blank lines are
  #   ignored, LF and CRLF are accepted, and the last line need not end with a
  #   newline.
  #
  # Records are split at header lines, so memory is bounded by the largest
  # record. By default malformed input raises `Bio::ParseError` with the
  # line number and byte offset of the offending text in the whole input. With
  # `lenient: true` it logs a warning to `Log` (source `bio.qual`) and
  # recovers:
  #
  # | Malformed input | Strict | Lenient |
  # | --- | --- | --- |
  # | Line before the first header | raises | skips the line |
  # | A token that is not an integer (`3.5`, `x`, `--1`) | raises | skips the token |
  # | An integer outside the `Int32` range | raises | skips the token |
  # | Header that is not valid UTF-8 | raises | replaces invalid bytes with U+FFFD |
  #
  # ## Conversion and pairing
  #
  # A QUAL record has scores but no residues. `#to_biosequence` returns a
  # scores-only `Bio::Sequence`: empty `seq`, the scores as
  # `quality_scores`, and no `quality_score_type`, since the file does not
  # say which scale it uses (it is Phred for files written by phred and
  # most tools). Accessions and a GI number from the header are added as by
  # `Bio::FastaFormat#to_biosequence`. `#apply_to` gives the scores to the
  # matching FASTA record:
  #
  # ```
  # read = Bio::FastaFormat.new(">read1\nACGT\n")
  # qual = Bio::FastaNumericFormat.new(">read1\n40 40 30 12\n")
  # qual.apply_to(read.to_biosequence, :phred).mask_with_quality_score(20, 'N').seq # => "ACGN"
  # ```
  #
  # `Bio::Fasta::QualWriter` writes records back (`seq.output(:fasta_numeric)`
  # or, converting to Phred, `seq.output(:qual)`); parsing its output gives
  # back an equal entry.
  #
  # ## Detection
  #
  # Requiring this file registers `"QUAL"` with `Bio::FormatDetector`, and
  # `Bio::FlatFile.auto` reads it with this class. Input is detected as QUAL
  # when its first non-blank byte is `>` and the first non-blank line after
  # the header, which must be within the inspected bytes, starts with a
  # number. A file whose first record has no scores is detected as FASTA.
  class FastaNumericFormat < DB
    include Fasta::HeaderIdentifiers

    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "QUAL"

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.qual")

    # The first word of the definition, or `nil` for a bare `>`.
    getter entry_id : String?

    # The header line without `>` and surrounding whitespace, or `nil`.
    getter definition : String?

    # The scores, in file order. Read-only.
    getter data : Slice(Int32)

    @biosequence : Bio::Sequence? = nil

    # Creates a record from its header text (without `>`) and scores.
    def initialize(definition : String?, data : Enumerable(Int32))
      definition = definition.try { |text| String.new(Fasta.strip_ascii(text.to_slice)) }
      @definition = definition.presence
      @entry_id = @definition.try { |text| Fasta.first_word(text) }
      @data = Bio.read_only(data)
    end

    # Parses a text holding exactly one QUAL record.
    #
    # Raises `Bio::ParseError` if *text* is malformed or holds no record or
    # more than one.
    def self.new(text : String, *, lenient : Bool = false) : FastaNumericFormat
      from_flat_file(FlatFile::RawEntry.new(text, format: FORMAT_NAME), lenient: lenient)
    end

    # A splitter that cuts QUAL input at header lines.
    def self.flat_file_splitter : FlatFile::Splitter
      FlatFile::Delimited.new(FORMAT_NAME, header: ">", log: Log)
    end

    # Parses one raw entry holding exactly one record.
    def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : FastaNumericFormat
      Parser.new(entry, lenient).parse
    end

    # Returns `true` if *head*, the first bytes of an input, looks like QUAL.
    # See "Detection" above.
    def self.detect?(head : Bytes) : Bool
      start = Fasta.first_data_byte(head)
      return false if start.nil? || start < 0

      start += 1 if head[start] == '-'.ord
      head[start]?.try(&.unsafe_chr.ascii_number?) || false
    end

    # The number of scores.
    def size : Int32
      @data.size
    end

    # Returns the score at *index*. Raises `IndexError` if out of range.
    def [](index : Int) : Int32
      @data[index]
    end

    # Returns the score at *index*, or `nil` if out of range.
    def []?(index : Int) : Int32?
      @data[index]?
    end

    # Yields each score.
    def each(& : Int32 ->) : Nil
      @data.each { |score| yield score }
    end

    # Returns a scores-only `Bio::Sequence`. See "Conversion and pairing".
    def to_biosequence : Bio::Sequence
      @biosequence ||= with_header_ids(Bio::Sequence.new("", entry_id: @entry_id, definition: @definition,
        quality_scores: @data))
    end

    # Returns *record* with these scores as its `quality_scores`, on scale
    # *quality_score_type*.
    #
    # Raises `ArgumentError` if both have an entry ID and they differ, or if
    # *record* does not have one residue per score.
    def apply_to(record : Bio::Sequence, quality_score_type : Bio::Sequence::QualityScoreType? = record.quality_score_type) : Bio::Sequence
      if (own = @entry_id) && (other = record.entry_id) && own != other
        raise ArgumentError.new("QUAL record #{own.inspect} does not match sequence #{other.inspect}")
      end
      record.copy_with(quality_scores: @data, quality_score_type: quality_score_type)
    end

    # Returns `true` if both have the same definition and scores.
    def ==(other : FastaNumericFormat) : Bool
      @definition == other.definition && @data == other.data
    end

    # The record in QUAL format, written by `Bio::Fasta::QualWriter`.
    def to_s(io : IO) : Nil
      Fasta::QualWriter.new(io).write(to_biosequence)
    end

    # Parses one raw QUAL entry.
    private struct Parser
      @bytes : Bytes
      @pos = 0
      @line_number : Int64
      @entry_id : String? = nil

      def initialize(@entry : FlatFile::RawEntry, @lenient : Bool)
        @bytes = entry.bytes
        @line_number = entry.line_number
      end

      def parse : FastaNumericFormat
        unless skip_to_header
          raise ParseError.new("Expected a QUAL record", format: FORMAT_NAME,
            line_number: @entry.line_number, byte_offset: @entry.byte_offset)
        end

        definition = read_definition
        @entry_id = definition.try { |text| Fasta.first_word(text) }
        scores = [] of Int32
        while token = next_token
          start, size = token
          if size > 0 && @bytes[start] == HEADER_START && line_start?(start)
            raise ParseError.new("Expected one QUAL record, found more", format: FORMAT_NAME,
              line_number: @entry.line_number, byte_offset: @entry.byte_offset, entry_id: @entry_id)
          end
          if score = parse_score(@bytes[start, size])
            scores << score
          else
            message = "Invalid quality score #{String.new(@bytes[start, Math.min(size, 20)]).inspect}"
            recover error(message, start), "skipped it"
          end
        end
        FastaNumericFormat.new(definition, scores)
      end

      HEADER_START = '>'.ord.to_u8

      # Skips blank lines, and in lenient mode other lines, up to a `>` at the
      # start of a line. Returns `false` at the end of the entry.
      private def skip_to_header : Bool
        while @pos < @bytes.size
          byte = @bytes[@pos]
          if byte == HEADER_START
            return true
          elsif byte == '\n'.ord
            @line_number += 1
            @pos += 1
          elsif byte.unsafe_chr.ascii_whitespace?
            @pos += 1
          else
            recover error("Expected '>' at the start of a record, found #{Fasta.describe_byte(byte)}", @pos),
              "skipped the line"
            skip_line
          end
        end
        false
      end

      private def skip_line : Nil
        newline = @bytes.index('\n'.ord.to_u8, @pos)
        @pos = newline ? newline + 1 : @bytes.size
        @line_number += 1 if newline
      end

      # Consumes the header line, starting at its `>`.
      private def read_definition : String?
        header_line = @line_number
        header_offset = @pos
        newline = @bytes.index('\n'.ord.to_u8, @pos)
        text = Fasta.strip_ascii(@bytes[@pos + 1, (newline || @bytes.size) - @pos - 1])
        skip_line
        return if text.empty?

        definition = String.new(text)
        unless definition.valid_encoding?
          entry_id = Fasta.first_word(definition)
          recover ParseError.new("Header is not valid UTF-8", format: FORMAT_NAME,
            line_number: header_line, byte_offset: @entry.byte_offset + header_offset,
            entry_id: entry_id.valid_encoding? ? entry_id : nil), "replaced invalid bytes with U+FFFD"
          definition = definition.scrub
        end
        definition
      end

      # The start and size of the next whitespace-delimited token, counting
      # the lines passed, or `nil` at the end of the entry.
      private def next_token : {Int32, Int32}?
        while @pos < @bytes.size && (byte = @bytes[@pos]).unsafe_chr.ascii_whitespace?
          @line_number += 1 if byte == '\n'.ord
          @pos += 1
        end
        return if @pos >= @bytes.size

        start = @pos
        while @pos < @bytes.size && !@bytes[@pos].unsafe_chr.ascii_whitespace?
          @pos += 1
        end
        {start, @pos - start}
      end

      private def line_start?(index : Int32) : Bool
        index == 0 || @bytes[index - 1] == '\n'.ord
      end

      # Parses `-?[0-9]+` into an `Int32`, or returns `nil`.
      private def parse_score(token : Bytes) : Int32?
        negative = token[0]? == '-'.ord
        digits = negative ? token[1..] : token
        return if digits.empty? || digits.size > 11
        value = 0_i64
        digits.each do |byte|
          return unless byte.unsafe_chr.ascii_number?
          value = value * 10 + (byte - '0'.ord)
        end
        value = -value if negative
        value.to_i32 if Int32::MIN <= value <= Int32::MAX
      end

      private def error(message : String, index : Int32) : ParseError
        ParseError.new(message, format: FORMAT_NAME, line_number: @line_number,
          byte_offset: @entry.byte_offset + index, entry_id: @entry_id)
      end

      private def recover(error : ParseError, action : String) : Nil
        raise error unless @lenient
        Log.warn(exception: error) { "#{error.message}; #{action}" }
      end
    end
  end
end

Bio::FlatFile::AutoDetect.register(Bio::FastaNumericFormat::FORMAT_NAME, Bio::FastaNumericFormat)
