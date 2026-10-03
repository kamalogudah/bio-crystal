class Bio::Fastq < Bio::DB
  # The FASTQ variant: how a quality score is written as one ASCII character.
  #
  # | Variant | Scale | Character | Scores | Characters |
  # | --- | --- | --- | --- | --- |
  # | `Sanger` (also Illumina 1.8+) | Phred | score + 33 | 0 to 93 | `!` to `~` |
  # | `Solexa` (Solexa, Illumina 1.0) | Solexa | score + 64 | -5 to 62 | `;` to `~` |
  # | `Illumina13` (Illumina 1.3 to 1.7) | Phred | score + 64 | 0 to 62 | `@` to `~` |
  #
  # Readers and writers always take the variant as an explicit option. It is
  # never guessed from the characters: a record whose characters all lie
  # between `@` and `~` is valid in all three.
  #
  # ```
  # Bio::Fastq::Encoding::Solexa.decode('@'.ord.to_u8) # => 0
  # Bio::Fastq::Encoding::Sanger.encode(40)            # => 73 ('I')
  # Bio::Fastq::Encoding::Sanger.encode(100)           # => 126 ('~'), clamped
  # ```
  enum Encoding
    # Phred scores, offset 33. Also written by Illumina 1.8 and later.
    Sanger
    # Solexa scores, offset 64. Written by Solexa and Illumina 1.0.
    Solexa
    # Phred scores, offset 64. Written by Illumina 1.3 to 1.7.
    Illumina13

    # The ASCII code of score 0.
    def offset : Int32
      sanger? ? 33 : 64
    end

    # The scale the decoded scores are on.
    def quality_score_type : Bio::Sequence::QualityScoreType
      solexa? ? Bio::Sequence::QualityScoreType::Solexa : Bio::Sequence::QualityScoreType::Phred
    end

    # The lowest score this variant can hold.
    def min_score : Int32
      solexa? ? -5 : 0
    end

    # The highest score this variant can hold (`~`).
    def max_score : Int32
      MAX_QUALITY_CHAR.to_i32 - offset
    end

    # The lowest character this variant accepts.
    def min_char : UInt8
      (min_score + offset).to_u8
    end

    # Returns `true` if *char* is a quality character of this variant.
    def valid_char?(char : UInt8) : Bool
      min_char <= char <= MAX_QUALITY_CHAR
    end

    # The score that *char* stands for. Does not check the range; see
    # `#valid_char?`.
    def decode(char : UInt8) : Int32
      char.to_i32 - offset
    end

    # The character for *score*, clamped to `#min_score`..`#max_score`.
    def encode(score : Int32) : UInt8
      (score.clamp(min_score, max_score) + offset).to_u8
    end

    # The variant's name in messages: `"Sanger"`, `"Solexa"`, or
    # `"Illumina 1.3+"`.
    def label : String
      case self
      in .sanger?     then "Sanger"
      in .solexa?     then "Solexa"
      in .illumina13? then "Illumina 1.3+"
      end
    end
  end
end
