require "../../io/flat_file"
require "./defline"

module Bio::Fasta
  # :nodoc:
  #
  # Header identifiers shared by `Bio::FastaFormat` and
  # `Bio::FastaNumericFormat`.
  module HeaderIdentifiers
    @identifiers : Bio::FastaDefline? = nil

    abstract def definition : String?

    # The header parsed by `Bio::FastaDefline`.
    def identifiers : Bio::FastaDefline
      @identifiers ||= Bio::FastaDefline.new(definition || "")
    end

    # The header's first NCBI GI number, or `nil`. See `Bio::FastaDefline#gi`.
    def gi : String?
      identifiers.gi
    end

    # The header's accession, or `nil`. See `Bio::FastaDefline#accession`.
    def accession : String?
      identifiers.accession
    end

    # The header's accessions. See `Bio::FastaDefline#accessions`.
    def accessions : Array(String)
      identifiers.accessions
    end

    # The header's accession with its version, or `nil`. See
    # `Bio::FastaDefline#acc_version`.
    def acc_version : String?
      identifiers.acc_version
    end

    # The header's locus, or `nil`. See `Bio::FastaDefline#locus`.
    def locus : String?
      identifiers.locus
    end

    # *record* with the header's accessions and GI number added.
    protected def with_header_ids(record : Bio::Sequence) : Bio::Sequence
      accessions = identifiers.accessions
      gi = identifiers.gi
      return record if accessions.empty? && gi.nil?

      record.copy_with(primary_accession: accessions.first?, secondary_accessions: accessions.skip(1),
        other_seqids: gi ? record.other_seqids.to_a << Bio::Sequence::DBLink.new("GI", gi) : record.other_seqids)
    end
  end
end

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
  #
  # ## Identifiers
  #
  # `#entry_id` and `#definition` are those of `Bio::Fasta::Reader`: the
  # header's first word and the whole header. `#identifiers` parses the
  # header with `Bio::FastaDefline`, and `#gi`, `#accession`, `#accessions`,
  # `#acc_version`, and `#locus` read from it:
  #
  # ```
  # entry = Bio::FastaFormat.new(">gi|398365175|ref|NP_009718.3| Cdc28p [Saccharomyces cerevisiae S288c]\nMSGE\n")
  # entry.entry_id                # => "gi|398365175|ref|NP_009718.3|"
  # entry.gi                      # => "398365175"
  # entry.acc_version             # => "NP_009718.3"
  # entry.accession               # => "NP_009718"
  # entry.identifiers.description # => "Cdc28p [Saccharomyces cerevisiae S288c]"
  # ```
  #
  # ## Conversion
  #
  # `#to_biosequence` returns `#record` with the header's accessions added:
  # `primary_accession` is the first of `#accessions` and
  # `secondary_accessions` the rest, and a GI number becomes
  # `DBLink.new("GI", gi)` in `other_seqids`. A header without accessions or
  # a GI gives `#record` itself. `entry_id` and `definition` stay as read, so
  # `Bio::Fasta::Writer` writes the header back unchanged and parsing its
  # output gives an equal record.
  #
  # BioRuby instead sets `entry_id` to the locus or first accession,
  # `definition` to the text after the identifiers, and `primary_accession`
  # to the first word when there is no accession; writing such a record drops
  # the rest of the header.
  class FastaFormat < DB
    include Fasta::HeaderIdentifiers

    # The record as parsed, with the header's first word as `entry_id`.
    getter record : Bio::Sequence

    @biosequence : Bio::Sequence? = nil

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

    # Returns `#record` with the accessions and GI number of its header. See
    # "Conversion" above. The result owns its data.
    def to_biosequence : Bio::Sequence
      @biosequence ||= with_header_ids(@record)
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
