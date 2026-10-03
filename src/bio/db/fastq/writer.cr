class Bio::Fastq < Bio::DB
  # Writes `Bio::Sequence` records to an `IO` as FASTQ in an explicit
  # `Encoding`.
  #
  # ```
  # io = IO::Memory.new
  # writer = Bio::Fastq::Writer.new(io, encoding: :sanger)
  # writer << Bio::Sequence.new("ACGT", entry_id: "r1", quality_scores: [40, 40, 20, 2], quality_score_type: :phred)
  # io.to_s # => "@r1\nACGT\n+\nII5#\n"
  # ```
  #
  # The writer preserves `entry_id`, `definition`, `seq`, and the quality
  # scores. The title is written as `Bio::Fasta::Writer` writes a header.
  # Scores are converted to the encoding's scale from the record's
  # `quality_score_type` (Phred and Solexa scores differ below about 10; see
  # `Bio::Sequence::QualityScore`), then clamped to the encoding's range, as
  # the reference conversions do: Phred 93 is written as Illumina 1.3+ 62.
  #
  # Records that could not be written and read back raise `ArgumentError`
  # before anything is written: residues outside the `Bio::Fastq` alphabet,
  # an empty or whitespace-containing `entry_id`, a line break in the title,
  # residues without quality scores, and scores without a
  # `quality_score_type`, since the scale is never guessed, and negative
  # Phred scores. A record with neither residues nor scores is written with
  # empty sequence and quality lines.
  #
  # With a *width*, sequence and quality lines wrap at that many characters;
  # by default each is one line. *repeat_title* writes the title again on
  # the `+` line. Both are layout only.
  #
  # The writer does not close or flush *io*.
  class Writer
    # The variant quality scores are written in.
    getter encoding : Encoding

    # Characters per sequence and quality line, or `nil` for one line each.
    getter width : Int32?

    # Returns `true` if the title is repeated on the `+` line.
    getter? repeat_title : Bool

    # Raises `ArgumentError` if *width* is not positive.
    def initialize(@io : IO, *, @encoding : Encoding, width : Int32? = nil, @repeat_title : Bool = false)
      if width && width <= 0
        raise ArgumentError.new("width must be positive or nil, not #{width}")
      end
      @width = width
    end

    # Creates the file at *path*, yields a writer over it, and closes the file
    # when the block returns.
    def self.open(path : Path | String, *, encoding : Encoding, width : Int32? = nil,
                  repeat_title : Bool = false, & : Writer -> T) : T forall T
      File.open(path, "wb") { |file| yield new(file, encoding: encoding, width: width, repeat_title: repeat_title) }
    end

    # Writes *record* and returns `self`.
    def write(record : Bio::Sequence) : self
      title = Fasta.header_for(record, FORMAT_NAME)
      residues = record.seq.to_slice
      if invalid = residues.index { |byte| Fasta::BYTE_CLASS.unsafe_fetch(byte) != Fasta::BYTE_RESIDUE }
        raise ArgumentError.new("Cannot write FASTQ record #{record.entry_id.inspect}: " \
                                "invalid residue #{Fasta.describe_byte(residues[invalid])} at index #{invalid}")
      end
      chars = quality_chars(record)

      @io << '@' << title << '\n'
      write_wrapped(residues)
      @io << '+'
      @io << title if @repeat_title
      @io << '\n'
      write_wrapped(chars)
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

    private def write_wrapped(bytes : Bytes) : Nil
      if bytes.empty?
        @io << '\n'
        return
      end

      width = @width || bytes.size
      start = 0
      while start < bytes.size
        count = Math.min(width, bytes.size - start)
        @io.write(bytes[start, count])
        @io << '\n'
        start += count
      end
    end

    private def quality_chars(record : Bio::Sequence) : Bytes
      scores = record.quality_scores
      if scores.nil? || scores.empty?
        return Bytes.empty if record.seq.empty?
        raise ArgumentError.new("Cannot write FASTQ record #{record.entry_id.inspect}: it has no quality scores")
      end
      if record.seq.empty?
        raise ArgumentError.new("Cannot write FASTQ record #{record.entry_id.inspect}: " \
                                "#{scores.size} quality scores for 0 residues")
      end
      type = record.quality_score_type || raise ArgumentError.new(
        "Cannot write FASTQ record #{record.entry_id.inspect}: it has quality scores but no quality_score_type")

      # Also raises for a negative Phred score, which no encoding can hold.
      scores = Bio::Sequence::QualityScore.convert(scores, from: type, to: @encoding.quality_score_type)
      encoding = @encoding
      Bytes.new(scores.size) { |index| encoding.encode(scores[index]) }
    end
  end

  # A FASTQ output format for `Bio::Sequence#output`. Four are registered:
  # `"fastq"` and `"fastq_sanger"` (Sanger), `"fastq_solexa"`, and
  # `"fastq_illumina"` (Illumina 1.3+), each one line per field. They write
  # exactly what `Writer` writes and raise the same `ArgumentError`s.
  #
  # ```
  # read = Bio::Sequence.new("ACG", entry_id: "r1", quality_scores: [40, 9, 0], quality_score_type: :phred)
  # read.output(:fastq)                                                 # => "@r1\nACG\n+\nI*!\n"
  # read.output(:fastq_solexa)                                          # => "@r1\nACG\n+\nhH;\n"
  # read.output(Bio::Fastq::Formatter.new(encoding: :sanger, width: 2)) # => "@r1\nAC\nG\n+\nI*\n!\n"
  # ```
  class Formatter < Bio::Sequence::Format::Formatter
    getter encoding : Encoding
    getter width : Int32?
    getter? repeat_title : Bool

    # Raises `ArgumentError` if *width* is not positive.
    def initialize(*, @encoding : Encoding, width : Int32? = nil, @repeat_title : Bool = false)
      if width && width <= 0
        raise ArgumentError.new("width must be positive or nil, not #{width}")
      end
      @width = width
    end

    def write(record : Bio::Sequence, io : IO) : Nil
      Writer.new(io, encoding: @encoding, width: @width, repeat_title: @repeat_title).write(record)
    end
  end
end

class Bio::Sequence
  # Returns this record formatted as FASTQ in *encoding*. See
  # `Bio::Fastq::Writer`.
  def to_fastq(encoding : Bio::Fastq::Encoding, *, width : Int32? = nil, repeat_title : Bool = false) : String
    String.build { |io| Bio::Fastq::Writer.new(io, encoding: encoding, width: width, repeat_title: repeat_title).write(self) }
  end
end
