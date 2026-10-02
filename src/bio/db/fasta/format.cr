require "../../io/flat_file"

module Bio
  # One FASTA record as a `Bio::DB` entry, for reading FASTA through
  # `Bio::FlatFile`.
  #
  # ```
  # Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(">a first\nAC\nGT\n>b\nTT\n")) do |file|
  #   file.map(&.entry_id).to_a # => ["a", "b"]
  # end
  # ```
  #
  # Records are split at lines starting with `>` and parsed by
  # `Bio::Fasta::Reader`, so the accepted syntax, the strict and lenient rules,
  # and the log source (`bio.fasta`) are those of `Bio::Fasta`. Errors carry
  # line numbers and byte offsets in the whole input. To read FASTA without
  # the `Bio::DB` wrapper, use `Bio::Fasta::Reader`, which yields
  # `Bio::Sequence` directly and is faster.
  #
  # `Bio::FlatFile.auto` reads input detected as `"FASTA"` with this class.
  class FastaFormat < DB
    # The record as parsed. `#to_biosequence` returns it.
    getter record : Bio::Sequence

    def initialize(@record : Bio::Sequence)
    end

    # Parses a text holding exactly one FASTA record.
    #
    # Raises `Bio::ParseError` if *text* is malformed or holds no record or
    # more than one.
    def self.new(text : String, *, lenient : Bool = false) : FastaFormat
      from_flat_file(FlatFile::RawEntry.new(text, format: Fasta::FORMAT_NAME), lenient: lenient)
    end

    # A splitter that cuts FASTA input at header lines.
    def self.flat_file_splitter : FlatFile::Splitter
      FlatFile::Delimited.new(Fasta::FORMAT_NAME, header: ">", log: Fasta::Log)
    end

    # Parses one raw entry holding exactly one record.
    def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : FastaFormat
      reader = Fasta::Reader.new(entry.to_io, entry.byte_size.clamp(1, Fasta::Reader::BUFFER_SIZE),
        lenient: lenient, line_number: entry.line_number, byte_offset: entry.byte_offset)
      record = reader.next
      if record.is_a?(Iterator::Stop)
        raise ParseError.new("Expected a FASTA record", format: Fasta::FORMAT_NAME,
          line_number: entry.line_number, byte_offset: entry.byte_offset)
      end
      unless reader.next.is_a?(Iterator::Stop)
        raise ParseError.new("Expected one FASTA record, found more", format: Fasta::FORMAT_NAME,
          line_number: entry.line_number, byte_offset: entry.byte_offset, entry_id: record.entry_id)
      end
      new(record)
    end

    # The first word of the definition, or `nil` for a bare `>`.
    def entry_id : String?
      @record.entry_id
    end

    # The header line without `>` and surrounding whitespace.
    def definition : String?
      @record.definition
    end

    # The residues, without line breaks or whitespace.
    def seq : String
      @record.seq
    end

    # The number of residues.
    def size : Int32
      @record.size
    end

    # Returns `#record`, which owns its data.
    def to_biosequence : Bio::Sequence
      @record
    end

    # Returns `true` if both entries hold equal records.
    def ==(other : FastaFormat) : Bool
      @record == other.record
    end

    # The record in FASTA format.
    def to_s(io : IO) : Nil
      io << @record.to_fasta
    end
  end
end

Bio::FlatFile::AutoDetect.register(Bio::Fasta::FORMAT_NAME, Bio::FastaFormat)
