require "../errors"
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
  # ## Format policy (strict)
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
  #
  # ## Round trips
  #
  # Parsing `Writer` output gives back records equal (`==`) to the ones written
  # when they came from `Reader`: same entry ID, definition, and residues.
  # Line width, blank lines, and whitespace inside sequence lines are layout and
  # are not preserved.
  module Fasta
    # Name used for `Bio::ParseError#format`.
    FORMAT_NAME = "FASTA"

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
    def self.describe_byte(byte : UInt8) : String
      if 0x21 <= byte <= 0x7e
        "'#{byte.unsafe_chr}'"
      else
        "byte 0x#{byte.to_s(16, upcase: true).rjust(2, '0')}"
      end
    end
  end
end

require "./fasta/reader"
require "./fasta/writer"
