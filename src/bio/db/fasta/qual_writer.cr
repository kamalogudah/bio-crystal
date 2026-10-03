module Bio::Fasta
  # Writes the quality scores of `Bio::Sequence` records to an `IO` as
  # numeric QUAL (FASTA-formatted scores), which `Bio::FastaNumericFormat`
  # reads.
  #
  # ```
  # io = IO::Memory.new
  # writer = Bio::Fasta::QualWriter.new(io, width: 8)
  # writer << Bio::Sequence.new("ACGT", entry_id: "r1", quality_scores: [40, 40, 9, 12], quality_score_type: :phred)
  # io.to_s # => ">r1\n40 40 9\n12\n"
  # ```
  #
  # The header is written as by `Bio::Fasta::Writer`, with the same
  # `ArgumentError`s. Scores are written in decimal, separated by single
  # spaces; a line holds as many as fit in *width* characters (a score wider
  # than *width* gets a line of its own), or all of them when *width* is
  # `nil`.
  #
  # With a *quality_score_type*, scores are converted to that scale from the
  # record's `quality_score_type` with `Bio::Sequence#convert_quality_scores`.
  # Scores whose scale is unknown are written unchanged: the writer never
  # guesses a scale. Without one, scores are written as stored.
  #
  # A record with residues but no quality scores raises `ArgumentError`; a
  # record with neither is written as a header alone. Parsing the output with
  # `Bio::FastaNumericFormat` gives back the header and the written scores.
  #
  # The writer does not close or flush *io*.
  class QualWriter
    # Characters per line used by default, as in BioRuby.
    DEFAULT_WIDTH = 70

    # Characters per score line, or `nil` to write each record's scores on
    # one line.
    getter width : Int32?

    # The scale scores are written on, or `nil` to write them as stored.
    getter quality_score_type : Bio::Sequence::QualityScoreType?

    # Raises `ArgumentError` if *width* is not positive.
    def initialize(@io : IO, width : Int32? = DEFAULT_WIDTH, *,
                   @quality_score_type : Bio::Sequence::QualityScoreType? = nil)
      if width && width <= 0
        raise ArgumentError.new("width must be positive or nil, not #{width}")
      end
      @width = width
    end

    # Creates the file at *path*, yields a writer over it, and closes the file
    # when the block returns.
    def self.open(path : Path | String, width : Int32? = DEFAULT_WIDTH, *,
                  quality_score_type : Bio::Sequence::QualityScoreType? = nil, & : QualWriter -> T) : T forall T
      File.open(path, "wb") { |file| yield new(file, width, quality_score_type: quality_score_type) }
    end

    # Writes the scores of *record* and returns `self`.
    def write(record : Bio::Sequence) : self
      header = Fasta.header_for(record, FastaNumericFormat::FORMAT_NAME)
      scores = scores_for(record)

      @io << '>' << header << '\n'
      return self if scores.empty?

      width = @width
      line_size = 0
      scores.each do |score|
        text_size = score.to_s.bytesize
        if line_size == 0
          line_size = text_size
        elsif width && line_size + 1 + text_size > width
          @io << '\n'
          line_size = text_size
        else
          @io << ' '
          line_size += 1 + text_size
        end
        @io << score
      end
      @io << '\n'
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

    private def scores_for(record : Bio::Sequence) : Slice(Int32)
      scores = record.quality_scores
      if scores.nil?
        return Slice(Int32).empty if record.seq.empty?
        raise ArgumentError.new("Cannot write QUAL record #{record.entry_id.inspect}: it has no quality scores")
      end

      target = @quality_score_type
      if target && record.quality_score_type && record.quality_score_type != target
        record.convert_quality_scores(target).quality_scores || scores
      else
        scores
      end
    end
  end

  # A numeric QUAL output format for `Bio::Sequence#output`. Two are
  # registered: `"fasta_numeric"`, which writes scores as stored, and
  # `"qual"`, which converts them to Phred. Both use the default width and
  # write exactly what `QualWriter` writes.
  #
  # ```
  # read = Bio::Sequence.new("ACG", entry_id: "r1", quality_scores: [40, 0, -5], quality_score_type: :solexa)
  # read.output(:fasta_numeric) # => ">r1\n40 0 -5\n"
  # read.output(:qual)          # => ">r1\n40 3 1\n"
  # ```
  class QualFormatter < Bio::Sequence::Format::Formatter
    # Characters per score line, or `nil` for one line per record.
    getter width : Int32?

    # The scale scores are written on, or `nil` to write them as stored.
    getter quality_score_type : Bio::Sequence::QualityScoreType?

    # Raises `ArgumentError` if *width* is not positive.
    def initialize(width : Int32? = QualWriter::DEFAULT_WIDTH, *,
                   @quality_score_type : Bio::Sequence::QualityScoreType? = nil)
      if width && width <= 0
        raise ArgumentError.new("width must be positive or nil, not #{width}")
      end
      @width = width
    end

    def write(record : Bio::Sequence, io : IO) : Nil
      QualWriter.new(io, @width, quality_score_type: @quality_score_type).write(record)
    end
  end
end

class Bio::Sequence
  # Returns this record's quality scores formatted as numeric QUAL. See
  # `Bio::Fasta::QualWriter`.
  def to_qual(width : Int32? = Bio::Fasta::QualWriter::DEFAULT_WIDTH, *,
              quality_score_type : QualityScoreType? = nil) : String
    String.build { |io| Bio::Fasta::QualWriter.new(io, width, quality_score_type: quality_score_type).write(self) }
  end
end
