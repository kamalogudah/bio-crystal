require "../errors"
require "../coordinates"
require "../alignment"
require "../io/report_text"

module Bio::EMBOSS
  # One alignment of a pairwise EMBOSS report: the statistics of its header
  # and the two aligned sequences with their markup line.
  #
  # Positions are EMBOSS's: `start1`..`end1` and `start2`..`end2` are the
  # one-based, inclusive positions of the first and last aligned residue in
  # each input sequence (`water` aligns only part of them). `span1` and
  # `span2` give the zero-based `Bio::Span`, empty when a sequence has no
  # residue in the alignment. `seq1`, `seq2`, and `markup` are column for
  # column, with `-` for gaps; `markup` has `|` for identities, `:` for
  # similarities (counted in `similarity` with the identities), `.` for weak
  # similarities, and spaces elsewhere.
  class PairwiseAlignment
    # The names of the aligned sequences (`# 1:` and `# 2:`).
    getter name1 : String
    getter name2 : String

    # The scoring matrix, as `"EBLOSUM62"`.
    getter matrix : String?

    getter gap_penalty : Float64?
    getter extend_penalty : Float64?

    # The alignment length in columns.
    getter length : Int32

    # Identical, similar, and gap columns, each out of `length`.
    getter identity : Int32?
    getter similarity : Int32?
    getter gaps : Int32?

    getter score : Float64?

    getter seq1 : String
    getter seq2 : String
    getter markup : String

    getter start1 : Int32
    getter end1 : Int32
    getter start2 : Int32
    getter end2 : Int32

    # :nodoc:
    def initialize(@name1, @name2, @matrix, @gap_penalty, @extend_penalty, @length, @identity, @similarity, @gaps,
                   @score, @seq1, @seq2, @markup, @start1, @end1, @start2, @end2)
    end

    def span1 : Bio::Span
      span(@start1, @end1)
    end

    def span2 : Bio::Span
      span(@start2, @end2)
    end

    private def span(start : Int32, stop : Int32) : Bio::Span
      stop < start ? Bio::Span.new(start - 1, start - 1) : Bio::Span.from_one_based(start, stop)
    end

    # The two rows as a `Bio::Alignment`, named `name1` and `name2` (or by
    # their serial numbers if the names are the same).
    def to_alignment : Bio::Alignment
      Bio::Alignment.new([{@name1, @seq1}, {@name2, @seq2}])
    end
  end

  # A pairwise alignment report of EMBOSS `needle`, `water`, `stretcher`,
  # `matcher`, and the other programs that write the `srspair` or `pair`
  # alignment formats.
  #
  # ```
  # report = Bio::EMBOSS::PairwiseReport.new(File.read("needle.txt"))
  # report.program # => "needle"
  # aln = report.alignments.first
  # {aln.name1, aln.name2, aln.identity, aln.length, aln.score} # => {"protA", "protB1", 96, 131, 470.5}
  # aln.seq1[0, 10]                                             # => "MQ----ACAC"
  # {aln.start2, aln.end2}                                      # => {1, 127}
  # ```
  #
  # A report has a `#` header naming the program, then one block per
  # alignment: a `#` header with the sequence names and statistics, then
  # the aligned lines. Each pair of sequence lines gives a name, the
  # position of its first residue, the residues, and the position of its
  # last residue; a line with only gaps repeats the previous position.
  #
  # Raises `Bio::ParseError` (format `EMBOSS pair`) for a report without an
  # alignment, a block without its two names, a sequence line that is not
  # `name start residues end`, or positions that do not match the residues
  # counted.
  class PairwiseReport
    # The program that wrote the report, as `"needle"`.
    getter program : String?

    # The `Rundate` line, as written.
    getter rundate : String?

    # The command line, one argument per element.
    getter command_line = [] of String

    # The alignment format, `"srspair"` or `"pair"`.
    getter align_format : String?

    getter alignments = [] of PairwiseAlignment

    def initialize(input : String | IO)
      report = ReportText.read(input, "EMBOSS pair")
      while line = report.peek
        if line.starts_with?("#=====")
          read_alignment(report)
        elsif line.starts_with?('#')
          report.gets
          read_header(report, line)
        else
          report.gets
        end
      end
      raise report.error("No alignment", -1) if @alignments.empty?
    end

    # Reads the report at *path*.
    def self.open(path : Path | String) : self
      File.open(path, "rb") { |file| new(file) }
    end

    private def read_header(report : ReportText, line : String) : Nil
      case line
      when /\A# Program:\s*(\S+)/
        @program = $1
      when /\A# Rundate:\s*(.*)\z/
        @rundate = $1.strip
      when /\A# Commandline:\s*(\S+)/
        @command_line << $1
        while (more = report.peek) && (match = more.match(/\A#\s{2,}(\S.*)\z/))
          report.gets
          @command_line.concat(match[1].split)
        end
      when /\A# Align_format:\s*(\S+)/
        @align_format = $1
      end
    end

    # A sequence line: name, residues, residue column, first and last
    # position.
    private alias Line = {String, String, Int32, Int32, Int32}

    # One sequence of an alignment being read: its residues and the
    # positions its lines give.
    private class Track
      getter residues = String::Builder.new
      getter start : Int32? = nil
      getter last : Int32? = nil

      # Adds *line*, checking its positions against the residues it holds
      # and the last position before it. *ahead* places errors on its line.
      def add(report : ReportText, line : Line, ahead : Int32) : Nil
        name, text, _, first, final = line
        count = text.count { |char| char != '-' }
        at = report.index - 1 + ahead
        if count == 0
          expected = @last || first
          raise report.error("Gap-only line of #{name} should repeat position #{expected}", at) unless first == expected && final == expected
          @start ||= first + 1
          @last = expected
        else
          last = @last
          raise report.error("#{name} continues at #{first}, not #{last + 1}", at) if last && first != last + 1
          raise report.error("#{name} line ends at #{final}, not #{first + count - 1}", at) unless final == first + count - 1
          @start ||= first
          @last = final
        end
        @residues << text
      end
    end

    private def read_alignment(report : ReportText) : Nil
      report.gets
      fields = read_fields(report)
      name1 = fields["1"]? || raise report.error("Alignment without a first sequence name")
      name2 = fields["2"]? || raise report.error("Alignment without a second sequence name")
      top, bottom, markup = Track.new, Track.new, String::Builder.new
      while (line = report.peek) && !line.starts_with?('#')
        report.gets
        read_lines(report, line, top, bottom, markup) unless line.blank?
      end
      start1, end1, start2, end2 = top.start, top.last, bottom.start, bottom.last
      raise report.error("Alignment without sequence lines") unless start1 && end1 && start2 && end2
      aligned1, aligned2 = top.residues.to_s, bottom.residues.to_s
      length = fields["Length"]?.try { |value| report.int(value, "length") } || aligned1.size
      @alignments << PairwiseAlignment.new(name1, name2, fields["Matrix"]?, number(report, fields["Gap_penalty"]?),
        number(report, fields["Extend_penalty"]?), length, count(report, fields["Identity"]?),
        count(report, fields["Similarity"]?), count(report, fields["Gaps"]?), number(report, fields["Score"]?),
        aligned1, aligned2, markup.to_s, start1, end1, start2, end2)
    end

    # The `# Name: value` lines of an alignment's header.
    private def read_fields(report : ReportText) : Hash(String, String)
      fields = {} of String => String
      while (line = report.peek) && line.starts_with?('#') && !line.starts_with?("#=====")
        report.gets
        line.match(/\A#\s*([^:]+):\s*(.*)\z/).try { |match| fields[match[1].strip] = match[2].strip }
      end
      report.gets
      fields
    end

    # Reads one group of lines: the first sequence's *line*, the markup, and
    # the second sequence.
    private def read_lines(report : ReportText, line : String, top : Track, bottom : Track, markup : String::Builder) : Nil
      first = parse_line(report, line)
      middle = report.gets || raise report.error("Alignment ends after a sequence line")
      second = parse_line(report, report.gets || raise report.error("Alignment ends after a markup line"))
      raise report.error("Sequence lines differ in length") unless second[1].size == first[1].size
      markup << (middle[first[2], first[1].size]? || "").ljust(first[1].size)
      top.add(report, first, -2)
      bottom.add(report, second, 0)
    end

    private def parse_line(report : ReportText, line : String) : Line
      match = line.match(/\A(\S.*?)\s+(\d+)\s+(\S+)\s+(\d+)\s*\z/) ||
              raise report.error("Expected name, start, residues, and end")
      {match[1], match[3], match.begin(3), match[2].to_i, match[4].to_i}
    end

    private def number(report : ReportText, text : String?) : Float64?
      text.try { |value| report.float(value, "number") }
    end

    # The count of a `96/131 (73.3%)` statistic.
    private def count(report : ReportText, text : String?) : Int32?
      text.try { |value| report.int(value.split('/').first, "count") }
    end
  end
end
