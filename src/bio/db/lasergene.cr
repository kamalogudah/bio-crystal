require "../db"
require "../errors"
require "../sequence"

module Bio
  # A DNAStar Lasergene sequence file (`.seq`): a comment header, a `^^`
  # separator line, and one sequence.
  #
  # ```
  # lseq = Bio::Lasergene.read("contig1.seq")
  # lseq.entry_id        # => "\"Contig 1\""
  # lseq.contig_length   # => 934
  # lseq.total_sequences # => 4
  # lseq.naseq.seq       # => "atgacgtatccaaag..."
  # ```
  #
  # Three layouts are read:
  #
  # ```text
  # "Contig 1" (1,934)                        ^^:                   350,935
  #   Contig Length:          934 bases       Contig 1 (1,935)
  #   Average Length/Sequence: 467 bases        Contig Length:      935 bases
  #   ...                                       ...
  # ^^                                        ^^
  # ATGACGTATCC...                            ATGTCGGGGAA...
  # ```
  #
  # and a non-standard header, such as a GenBank record's annotation, before
  # `^^`. A standard header starts with the name and `(start,end)` and gives
  # the statistics (`Contig Length:`, `Average Length/Sequence:`, `Total
  # Sequence Length:`, `Top Strand:`, `Bottom Strand:`, and `Total:`); a line
  # `^^:` before it, and everything before that line, is dropped. With a
  # non-standard header `#standard_comment?` is `false` and the name and
  # statistics are `nil`. Lines after `^^` are the sequence; whitespace and
  # digits in it are dropped.
  #
  # Input without exactly one `^^` line, or with more than one `^^:` line,
  # raises `Bio::ParseError` (format `"Lasergene"`) with the line number.
  # Lasergene files hold one sequence and have no detection rule, so they
  # are not read through `Bio::FlatFile`.
  #
  # ## Differences from BioRuby
  #
  # `#seq` is the residues as a `String`, as written; `#naseq` and `#aaseq`
  # give `Bio::Sequence::NA` and `AA`, where BioRuby guessed one for `seq`.
  # `#comments` keeps the header's line breaks (BioRuby joined the lines
  # without them). The name keeps the quotes of the first layout, as
  # BioRuby's does.
  class Lasergene < DB
    # Name used for `Bio::ParseError#format`.
    FORMAT_NAME = "Lasergene"

    # The header before the sequence, without the `^^:` part.
    getter comments : String
    # The name in a standard header, such as `"Contig 1"`.
    getter name : String?
    # The contig length in a standard header.
    getter contig_length : Int32?
    # The average sequence length in a standard header.
    getter average_length : Int32?
    # The total sequence length in a standard header.
    getter total_length : Int32?
    # The number of top-strand sequences in a standard header.
    getter top_strand_sequences : Int32?
    # The number of bottom-strand sequences in a standard header.
    getter bottom_strand_sequences : Int32?
    # The number of sequences in a standard header.
    getter total_sequences : Int32?
    # The residues, without whitespace or digits.
    getter seq : String

    # Parses the text of one Lasergene file.
    def initialize(text : String)
      lines = text.lines
      separators = indices(lines, /\A\^\^\s*\z/)
      leaders = indices(lines, /\A\^\^:/)
      if separators.size != 1
        message = separators.empty? ? "No \"^^\" line before the sequence" : "More than one \"^^\" line"
        raise ParseError.new(message, format: FORMAT_NAME, line_number: separators[1]?.try(&.+(1).to_i64))
      end
      if leaders.size > 1
        raise ParseError.new("More than one \"^^:\" line", format: FORMAT_NAME, line_number: leaders[1].to_i64 + 1)
      end
      separator = separators[0]
      start = leaders[0]?.try { |index| index < separator ? index + 1 : nil } || 0
      header = lines[start...separator]
      @comments = header.join('\n')
      @seq = lines[(separator + 1)..].join.delete { |char| char.ascii_whitespace? || char.ascii_number? }

      @standard_comment = false
      if match = header[0]?.try(&.match(/\A(.+?)\s+\(\d+,\d+\)\s*\z/))
        @standard_comment = true
        @name = match[1]
        header.each do |line|
          case line
          when /Contig Length:\s+(\d+)/            then @contig_length = $1.to_i
          when /Average Length\/Sequence:\s+(\d+)/ then @average_length = $1.to_i
          when /Total Sequence Length:\s+(\d+)/    then @total_length = $1.to_i
          when /Top Strand:\s+(\d+)/               then @top_strand_sequences = $1.to_i
          when /Bottom Strand:\s+(\d+)/            then @bottom_strand_sequences = $1.to_i
          when /Total:\s+(\d+)/                    then @total_sequences = $1.to_i
          end
        end
      end
    end

    # Reads the Lasergene file at *path*.
    def self.read(path : Path | String) : Lasergene
      new(File.read(path))
    end

    private def indices(lines : Array(String), pattern : Regex) : Array(Int32)
      lines.each_index.select { |index| lines[index].matches?(pattern) }.to_a
    end

    # Returns `true` if the header is a standard Lasergene header.
    def standard_comment? : Bool
      @standard_comment
    end

    # The same as `#name`.
    def entry_id : String?
      @name
    end

    # Lasergene files have no description.
    def definition : String?
      nil
    end

    # The sequence as nucleotides.
    def naseq : Sequence::NA
      Sequence::NA.new(@seq)
    end

    # The sequence as amino acids.
    def aaseq : Sequence::AA
      Sequence::AA.new(@seq)
    end

    # The sequence as a `Bio::Sequence`, with `#name` as its entry ID and the
    # header as its comments.
    def to_biosequence : Bio::Sequence
      Bio::Sequence.new(@seq, entry_id: @name, comments: @comments.empty? ? nil : @comments)
    end
  end
end
