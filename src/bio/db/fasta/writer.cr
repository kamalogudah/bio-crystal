module Bio::Fasta
  # Writes `Bio::Sequence` records to an `IO` as FASTA.
  #
  # ```
  # io = IO::Memory.new
  # writer = Bio::Fasta::Writer.new(io, width: 4)
  # writer << Bio::Sequence.new("ACGTACG", entry_id: "s1", definition: "s1 demo")
  # io.to_s # => ">s1 demo\nACGT\nACG\n"
  # ```
  #
  # The writer preserves `entry_id`, `definition`, and `seq`; FASTA has no
  # place for `topology`, so it is not written. Any `Bio::DB` entry can be
  # written; it is converted with `Bio::DB#to_biosequence` first.
  #
  # The header is the record's `definition` when that begins with its
  # `entry_id`, otherwise `entry_id` and `definition` joined by a space. Records
  # that `Reader` could not parse back unchanged raise `ArgumentError` before
  # anything is written: residues outside the `Bio::Fasta` alphabet, an empty
  # or whitespace-containing `entry_id`, or a line break in the header.
  # Surrounding whitespace in `definition` is dropped, as `Reader` would drop it.
  #
  # The writer does not close or flush *io*; use `.open` to write a file by path.
  class Writer
    # Residues per line used by default, as in BioRuby.
    DEFAULT_WIDTH = 70

    # Residues per sequence line, or `nil` to write each sequence on one line.
    getter width : Int32?

    def initialize(@io : IO, width : Int32? = DEFAULT_WIDTH)
      if width && width <= 0
        raise ArgumentError.new("width must be positive or nil, not #{width}")
      end
      @width = width
    end

    # Creates the file at *path*, yields a writer over it, and closes the file
    # when the block returns.
    def self.open(path : Path | String, width : Int32? = DEFAULT_WIDTH, & : Writer -> T) : T forall T
      File.open(path, "wb") { |file| yield new(file, width) }
    end

    # Writes *record* and returns `self`.
    def write(record : Bio::Sequence) : self
      header = header_for(record)
      residues = record.seq.to_slice
      if invalid = residues.index { |byte| BYTE_CLASS.unsafe_fetch(byte) != BYTE_RESIDUE }
        raise ArgumentError.new("Cannot write FASTA record #{record.entry_id.inspect}: " \
                                "invalid residue #{Fasta.describe_byte(residues[invalid])} at index #{invalid}")
      end

      @io << '>' << header << '\n'
      width = @width || residues.size
      start = 0
      while start < residues.size
        count = Math.min(width, residues.size - start)
        @io.write(residues[start, count])
        @io << '\n'
        start += count
      end
      self
    end

    # Converts *entry* with `Bio::DB#to_biosequence` and writes the result.
    def write(entry : Bio::DB) : self
      write(entry.to_biosequence)
    end

    # :ditto:
    def <<(record : Bio::Sequence | Bio::DB) : self
      write(record)
    end

    private def header_for(record : Bio::Sequence) : String
      entry_id = record.entry_id
      if entry_id && (entry_id.empty? || entry_id.each_byte.any?(&.unsafe_chr.ascii_whitespace?))
        raise ArgumentError.new("Cannot write FASTA record: entry ID #{entry_id.inspect} is empty or contains whitespace")
      end

      definition = record.definition.try { |text| String.new(Fasta.strip_ascii(text.to_slice)) }
      definition = nil if definition.try &.empty?
      if definition && (definition.includes?('\n') || definition.includes?('\r'))
        raise ArgumentError.new("Cannot write FASTA record #{entry_id.inspect}: definition contains a line break")
      end

      if definition.nil?
        entry_id || ""
      elsif entry_id.nil? || Fasta.first_word(definition) == entry_id
        definition
      else
        "#{entry_id} #{definition}"
      end
    end
  end

  # The FASTA output format for `Bio::Sequence#output`, registered as
  # `"fasta"` with the default width. It writes exactly what `Writer` writes
  # and raises the same `ArgumentError`s.
  #
  # ```
  # seq = Bio::Sequence.new("ACGTACG", entry_id: "s1")
  # seq.output(:fasta)                              # => ">s1\nACGTACG\n"
  # seq.output(Bio::Fasta::Formatter.new(width: 4)) # => ">s1\nACGT\nACG\n"
  # ```
  class Formatter < Bio::Sequence::Format::Formatter
    # Residues per sequence line, or `nil` for one line per sequence.
    getter width : Int32?

    # Raises `ArgumentError` if *width* is not positive.
    def initialize(width : Int32? = Writer::DEFAULT_WIDTH)
      if width && width <= 0
        raise ArgumentError.new("width must be positive or nil, not #{width}")
      end
      @width = width
    end

    def write(record : Bio::Sequence, io : IO) : Nil
      Writer.new(io, @width).write(record)
    end
  end
end

class Bio::Sequence
  # Returns this record formatted as FASTA. See `Bio::Fasta::Writer`.
  def to_fasta(width : Int32? = Bio::Fasta::Writer::DEFAULT_WIDTH) : String
    String.build { |io| Bio::Fasta::Writer.new(io, width).write(self) }
  end
end
