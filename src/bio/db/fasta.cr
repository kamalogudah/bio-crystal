require "log"
require "../db"
require "../errors"
require "../format_detector"
require "../sequence"

module Bio
  # Streaming FASTA input and output.
  #
  # `Reader` parses records lazily from any `IO`; `Writer` formats
  # `Bio::Sequence` records back to FASTA.
  #
  # ```
  # File.open("in.fa") do |input|
  #   writer = Bio::Fasta::Writer.new(STDOUT)
  #   Bio::Fasta::Reader.new(input).each { |record| writer << record.upcase }
  # end
  # ```
  #
  # ## Format policy
  #
  # * A record starts with a line beginning with `>`. Its *definition* is the
  #   rest of that line with surrounding whitespace removed, and its *entry ID*
  #   is the definition's first whitespace-delimited word. A bare `>` gives a
  #   record with neither.
  # * Sequence lines may contain ASCII letters, `*` (stop), `-` and `.` (gaps).
  #   Spaces, tabs, and carriage returns are dropped; line breaks are not part
  #   of the sequence. Any other byte, including digits and a `>` that does not
  #   start a line, raises `Bio::ParseError`.
  # * A header with no sequence lines is a record with an empty sequence.
  # * Blank lines are ignored everywhere. Any other content before the first
  #   header raises `Bio::ParseError`. LF and CRLF line endings are accepted,
  #   and the last line need not end with a newline.
  # * Headers must be valid UTF-8.
  #
  # By default `Reader` is strict and raises `Bio::ParseError` at the first
  # violation. With `lenient: true` it logs each violation as a warning to
  # `Bio::Fasta::Log` (source `bio.fasta`) and recovers instead:
  #
  # | Malformed input | Strict | Lenient |
  # | --- | --- | --- |
  # | Line before the first header | raises | skips the line |
  # | Invalid byte in a sequence line | raises | drops the byte; one warning per line |
  # | Header that is not valid UTF-8 | raises | replaces invalid bytes with U+FFFD |
  #
  # Errors and warnings carry the format, line number, byte offset, and entry
  # ID (see `Bio::ParseError`). I/O errors are never suppressed.
  #
  # ## Records and round trips
  #
  # Each record is a `Bio::Sequence` that owns its strings; it is the
  # normalized model `Bio::DB#to_biosequence` describes. Its `topology` is
  # always `Bio::Topology::Linear`, because FASTA cannot express topology.
  #
  # `Writer` preserves `entry_id`, `definition`, and `seq`. It does not write
  # `topology`, so a circular record reads back as linear. Parsing `Writer`
  # output gives back records equal (`==`) to the ones written when they came
  # from `Reader`. Line width, blank lines, and whitespace inside sequence lines
  # are layout and are not preserved; output is byte-stable once written by
  # `Writer` with the same width.
  #
  # ## Detection
  #
  # Requiring this file registers `"FASTA"` with `Bio::FormatDetector`. Input
  # is detected as FASTA when its first non-blank byte is `>` and the line after
  # the first header, if present in the inspected bytes, is another header or
  # starts with a residue, but not with `-` and a digit. Numeric quality files
  # (FASTA-style QUAL, which `Bio::FastaNumericFormat` reads and detects as
  # `"QUAL"`) therefore do not match. Neither does a first header that is an
  # NBRF/PIR header (`>P1;`, `>DL;`, ... `>XX;`), which `Bio::NBRF` detects
  # as `"NBRF"`.
  #
  # ## Related types
  #
  # * `Bio::FastaFormat` reads FASTA as `Bio::DB` entries through
  #   `Bio::FlatFile`, with the identifiers of each header parsed by
  #   `Bio::FastaDefline`.
  # * `Bio::FastaNumericFormat` reads numeric QUAL files, and
  #   `Bio::Fasta::QualWriter` writes them.
  module Fasta
    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "FASTA"

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.fasta")

    # :nodoc:
    BYTE_INVALID = 0_u8
    # :nodoc:
    BYTE_RESIDUE = 1_u8
    # :nodoc:
    BYTE_SPACE = 2_u8
    # :nodoc:
    BYTE_NEWLINE = 3_u8

    # :nodoc:
    # Classification of every byte value inside a sequence line.
    BYTE_CLASS = begin
      table = StaticArray(UInt8, 256).new(BYTE_INVALID)
      ('A'..'Z').each { |char| table[char.ord] = BYTE_RESIDUE }
      ('a'..'z').each { |char| table[char.ord] = BYTE_RESIDUE }
      {'*', '-', '.'}.each { |char| table[char.ord] = BYTE_RESIDUE }
      {' ', '\t', '\r', '\v', '\f'}.each { |char| table[char.ord] = BYTE_SPACE }
      table['\n'.ord] = BYTE_NEWLINE
      table
    end

    # :nodoc:
    HEADER_START = '>'.ord.to_u8

    # :nodoc:
    def self.strip_ascii(bytes : Bytes) : Bytes
      start = 0
      finish = bytes.size
      while start < finish && bytes.unsafe_fetch(start).unsafe_chr.ascii_whitespace?
        start += 1
      end
      while finish > start && bytes.unsafe_fetch(finish - 1).unsafe_chr.ascii_whitespace?
        finish -= 1
      end
      bytes[start, finish - start]
    end

    # :nodoc:
    # The entry ID that a header with this definition yields.
    def self.first_word(definition : String) : String
      if space = definition.to_slice.index(&.unsafe_chr.ascii_whitespace?)
        definition.byte_slice(0, space)
      else
        definition
      end
    end

    # :nodoc:
    # The header line (without `>`) that FASTA-style writers give *record*:
    # its `definition` when that begins with its `entry_id`, otherwise both
    # joined by a space. Raises `ArgumentError`, naming *format*, for a header
    # that could not be read back unchanged.
    def self.header_for(record : Bio::Sequence, format : String = FORMAT_NAME) : String
      entry_id = record.entry_id
      if entry_id && (entry_id.empty? || entry_id.each_byte.any?(&.unsafe_chr.ascii_whitespace?))
        raise ArgumentError.new("Cannot write #{format} record: entry ID #{entry_id.inspect} is empty or contains whitespace")
      end

      definition = record.definition.try { |text| String.new(strip_ascii(text.to_slice)) }
      definition = nil if definition.try &.empty?
      if definition && (definition.includes?('\n') || definition.includes?('\r'))
        raise ArgumentError.new("Cannot write #{format} record #{entry_id.inspect}: definition contains a line break")
      end

      if definition.nil?
        entry_id || ""
      elsif entry_id.nil? || first_word(definition) == entry_id
        definition
      else
        "#{entry_id} #{definition}"
      end
    end

    # Returns `true` if *head*, the first bytes of an input, looks like FASTA.
    # See "Detection" above.
    def self.detect?(head : Bytes) : Bool
      following = first_data_byte(head)
      return false if following.nil?
      return false if nbrf_header?(head)
      return true if following == -1

      byte = head[following]
      return false if byte == '-'.ord && head[following + 1]?.try(&.unsafe_chr.ascii_number?)
      byte == HEADER_START || BYTE_CLASS.unsafe_fetch(byte) == BYTE_RESIDUE
    end

    # The NBRF/PIR sequence types (see `Bio::NBRF`).
    private NBRF_TYPES = {"P1", "F1", "DL", "DC", "RL", "RC", "N1", "N3", "XX"}

    # Returns `true` if the first non-blank bytes of *head* are `>XX;` with
    # an NBRF sequence type.
    private def self.nbrf_header?(head : Bytes) : Bool
      start = head.index { |byte| !byte.unsafe_chr.ascii_whitespace? } || return false
      head.size >= start + 4 && head[start + 3] == ';'.ord &&
        NBRF_TYPES.includes?(String.new(head[start + 1, 2]))
    end

    # :nodoc:
    # For input whose first non-blank byte is `>`: the index of the first
    # non-blank byte after the header line, or -1 if *head* ends first.
    # `nil` if the input does not start with `>`.
    def self.first_data_byte(head : Bytes) : Int32?
      start = head.index { |byte| !byte.unsafe_chr.ascii_whitespace? }
      return unless start && head[start] == HEADER_START

      newline = head.index('\n'.ord.to_u8, start) || return -1
      head.index(newline) { |byte| !byte.unsafe_chr.ascii_whitespace? } || -1
    end

    # :nodoc:
    def self.describe_byte(byte : UInt8) : String
      if 0x21 <= byte <= 0x7e
        "'#{byte.unsafe_chr}'"
      else
        "byte 0x#{byte.to_s(16, upcase: true).rjust(2, '0')}"
      end
    end
  end
end

require "./fasta/defline"
require "./fasta/reader"
require "./fasta/writer"
require "./fasta/format"
require "./fasta/qual"
require "./fasta/qual_writer"

Bio::FormatDetector.register(Bio::Fasta::FORMAT_NAME) { |head| Bio::Fasta.detect?(head) }
Bio::FormatDetector.register(Bio::FastaNumericFormat::FORMAT_NAME) { |head| Bio::FastaNumericFormat.detect?(head) }
Bio::Sequence::Format.register("fasta", Bio::Fasta::Formatter.new)
Bio::Sequence::Format.register("fasta_numeric", Bio::Fasta::QualFormatter.new)
Bio::Sequence::Format.register("qual", Bio::Fasta::QualFormatter.new(quality_score_type: :phred))
