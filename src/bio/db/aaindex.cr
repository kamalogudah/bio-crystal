require "log"
require "../errors"
require "../sequence"
require "../format_detector"
require "../io/flat_file"
require "./tagged"

module Bio
  # One entry of AAindex, the database of amino acid indices
  # (`AAindex1`) and substitution and contact matrices (`AAindex2`, and
  # `aaindex3` read the same way).
  #
  # ```
  # index = Bio::AAindex1.new(File.read("PRAM900102"))
  # index.entry_id                              # => "PRAM900102"
  # index.index['A']                            # => 1.29
  # index.correlation_coefficient["LEVM780101"] # => 1.0
  #
  # matrix = Bio::AAindex2.new(File.read("DAYM780301"))
  # matrix['A', 'R'] # => -2.0
  #
  # Bio::AAindex.auto(text) # => an AAindex1 or AAindex2
  # Bio::FlatFile.open(Bio::AAindex1, "aaindex1") { |file| file.each { |e| puts e.definition } }
  # ```
  #
  # Each line starts with a one-letter code (`H` accession, `D` description,
  # `R` literature links, `A` authors, `T` title, `J` journal, `*`
  # comment, `C` correlated indices, `I` index values, `M` matrix) in a
  # 2-column tag, continuation lines are indented, and entries end at `//`.
  # Requiring this file registers `"AAindex1"` (an `H` line and an `I` line
  # of `A/L R/K ...` columns) and `"AAindex2"` (an `H` line and an `M rows =`
  # line) with `Bio::FormatDetector` and their classes with
  # `Bio::FlatFile::AutoDetect`.
  #
  # A value written `NA` (not available) or `-` is `nil`. A malformed `I` or
  # `M` field raises `Bio::ParseError` (format `AAindex1` or `AAindex2`) with
  # the line of the field and the entry's accession.
  #
  # ## Differences from BioRuby
  #
  # Text fields are `nil` when missing (BioRuby: `""`). Residues are `Char`s,
  # and values are `Float64?`. `AAindex2#matrix` is an array of rows rather
  # than a Ruby `Matrix`, so the `Matrix` methods (determinant, rank,
  # transpose) are not available. `AAindex1#index` takes no type argument:
  # `#index_strings`, `#zscores`, and `#index_integers` replace
  # `index(:string)`, `index(:zscore)`, and `index(:integer)`, and z-scores
  # divide by the standard deviation (BioRuby divides by the square root of
  # the sum of squared deviations). `AAindex2#old_matrix` (AAindex 5.0 and
  # earlier) is not ported.
  abstract class AAindex < KEGGDB
    # Width of the tag column.
    TAG_SIZE = 2

    # The line that ends each entry.
    TERMINATOR = "//"

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.aaindex")

    # Position of the entry in the input it was read from.
    getter line_number : Int64
    getter byte_offset : Int64

    # Returns an `AAindex1` if *text* has an `I` field, or an `AAindex2` if
    # it has an `M` field. Raises `Bio::ParseError` if it has neither.
    def self.auto(text : String) : AAindex1 | AAindex2
      if text.matches?(/^I /m)
        AAindex1.new(text)
      elsif text.matches?(/^M /m)
        AAindex2.new(text)
      else
        raise ParseError.new("Neither an I (index) nor an M (matrix) field", format: "AAindex")
      end
    end

    macro inherited
      # Parses *entry*, the text of one entry. *line_number* and
      # *byte_offset* are its position in a larger input, for errors. With
      # *lenient*, invalid UTF-8 is logged and replaced instead of raising.
      def initialize(entry : String, *, lenient : Bool = false, line_number : Int64 = 1_i64,
                     byte_offset : Int64 = 0_i64)
        super(entry, FORMAT_NAME, lenient, line_number, byte_offset)
      end

      # A splitter that cuts input at `//` terminators.
      def self.flat_file_splitter : FlatFile::Splitter
        FlatFile::Delimited.new(FORMAT_NAME, header: "H ", terminator: TERMINATOR, log: Log)
      end

      # Parses one raw entry.
      def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : self
        new(entry.to_s, lenient: lenient, line_number: entry.line_number, byte_offset: entry.byte_offset)
      end

      def format_name : String
        FORMAT_NAME
      end
    end

    # :nodoc:
    def initialize(entry : String, format : String, lenient : Bool, @line_number : Int64, @byte_offset : Int64)
      entry = TaggedFields.checked_encoding(entry, format: format, line_number: line_number,
        byte_offset: byte_offset, lenient: lenient, log: Log)
      super(entry, TAG_SIZE, format: format, line_number: line_number, byte_offset: byte_offset)
    end

    # `H`: the accession, such as `"PRAM900102"`.
    def entry_id : String?
      fetch("H")
    end

    # `D`: the description.
    def definition : String?
      fetch("D")
    end

    # `R`: literature database links, such as `["LIT:1614053b", "PMID:2390062"]`.
    def dblinks : Array(String)
      fetch("R").try(&.split) || [] of String
    end

    # `A`: the authors.
    def author : String?
      fetch("A")
    end

    # `T`: the title of the article.
    def title : String?
      fetch("T")
    end

    # `J`: the journal reference.
    def journal : String?
      fetch("J")
    end

    # `*`: the comment.
    def comment : String?
      fetch("*")
    end

    # The entry as a `Bio::Sequence` with no residues.
    def to_biosequence : Sequence
      Sequence.new("", entry_id: entry_id, definition: definition)
    end

    # A number, or `nil` for `NA` and `-`.
    protected def value(text : String, line : Int64?) : Float64?
      return if text == "NA" || text == "-"
      text.to_f? || raise parse_error("Value #{text.inspect} is not a number", line)
    end

    # The line where the field *tag* starts.
    protected def field_line(tag : String) : Int64?
      each_field_at(tag) { |_, line, _, _| return line }
      nil
    end

    protected def parse_error(message : String, line : Int64?) : ParseError
      ParseError.new(message, format: format_name, line_number: line, entry_id: entry_id)
    end

    # Returns `true` if *head* starts with an `H` line and has an *code*
    # line matching *pattern*.
    protected def self.detect_with(head : Bytes, pattern : Regex) : Bool
      text = String.new(head)
      text.matches?(/\AH [-A-Z0-9_.]+\r?\n/) && text.matches?(pattern)
    end
  end

  # An AAindex1 entry: one value per amino acid.
  class AAindex1 < AAindex
    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "AAindex1"

    # The residues of the `I` field, in order.
    RESIDUES = "ARNDCQEGHILKMFPSTWYV"

    def self.detect?(head : Bytes) : Bool
      detect_with(head, %r{^I +A/L +R/K}m)
    end

    # `C`: the accessions of correlated indices and their correlation
    # coefficients.
    def correlation_coefficient : Hash(String, Float64)
      words = fetch("C").try(&.split) || return {} of String => Float64
      words.each_slice(2).each_with_object({} of String => Float64) do |pair, hash|
        accession, coefficient = pair[0], pair[1]?
        next unless accession[0].ascii_uppercase? && coefficient
        hash[accession] = coefficient.to_f? || raise parse_error("Coefficient #{coefficient.inspect} is not a number", field_line("C"))
      end
    end

    # The `I` values as written, by residue.
    def index_strings : Hash(Char, String)
      values = fetch("I", skip: 1).try(&.split) || [] of String
      unless values.size == 20
        raise parse_error("Expected 20 index values, found #{values.size}", field_line("I"))
      end
      RESIDUES.each_char.zip(values.each).to_h
    end

    # The index value of each residue (`nil` for `NA`).
    def index : Hash(Char, Float64?)
      line = field_line("I")
      index_strings.transform_values { |text| value(text, line) }
    end

    # Each value's z-score: its difference from the mean of the available
    # values, divided by their (population) standard deviation.
    def zscores : Hash(Char, Float64?)
      values = index
      present = values.values.compact
      return values.transform_values { nil.as(Float64?) } if present.empty?
      mean = present.sum / present.size
      sd = Math.sqrt(present.sum { |x| (x - mean) ** 2 } / present.size)
      values.transform_values { |x| x.try { |v| (v - mean) / sd } }
    end

    # Each value scaled by 10 to the largest number of decimal places among
    # them, as an integer.
    def index_integers : Hash(Char, Int64?)
      strings = index_strings
      places = strings.values.max_of { |text| text.includes?('.') ? text.size - text.index!('.') - 1 : 0 }
      scale = 10.0 ** places
      line = field_line("I")
      strings.transform_values { |text| value(text, line).try { |v| (v * scale).round.to_i64 } }
    end
  end

  # An AAindex2 (or aaindex3) entry: a matrix of values for pairs of amino
  # acids, given as its lower triangle or in full.
  class AAindex2 < AAindex
    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "AAindex2"

    def self.detect?(head : Bytes) : Bool
      detect_with(head, /^M rows = /m)
    end

    # The residues labelling the rows.
    def rows : Array(Char)
      labels[0]
    end

    # The residues labelling the columns.
    def cols : Array(Char)
      labels[1]
    end

    # The value for row residue *row* and column residue *col*, or `nil` if
    # it is not available. Raises `KeyError` for a residue the matrix does
    # not label.
    def [](row : Char, col : Char) : Float64?
      i = rows.index(row) || raise KeyError.new("No row #{row.inspect}")
      j = cols.index(col) || raise KeyError.new("No column #{col.inspect}")
      matrix[i][j]
    end

    # The same as `#[]`.
    def matrix(row : Char, col : Char) : Float64?
      self[row, col]
    end

    # The matrix as rows of values. A lower triangle (row *i* with *i* + 1
    # values) is completed by symmetry.
    def matrix : Array(Array(Float64?))
      text = get("M") || raise parse_error("No M field", nil)
      line = field_line("M")
      data = text.lines.skip(1).map(&.split).reject(&.empty?)
      row_count, col_count = rows.size, cols.size
      unless data.size == row_count
        raise parse_error("Expected #{row_count} matrix rows, found #{data.size}", line)
      end
      triangle = data.each_with_index.all? { |(values, i)| values.size == i + 1 } && row_count == col_count
      data.map_with_index do |values, i|
        unless triangle || values.size == col_count
          raise parse_error("Matrix row #{i + 1} has #{values.size} values, expected #{col_count}",
            line.try(&.+(i + 1)))
        end
        Array(Float64?).new(col_count) do |j|
          text = triangle && j > i ? data[j][i] : values[j]
          value(text, line.try(&.+(i + 1)))
        end
      end
    end

    private def labels : {Array(Char), Array(Char)}
      first = get("M").try(&.lines.first?) || raise parse_error("No M field", nil)
      match = first.match(/M rows = (\S+), cols = (\S+)/) ||
              raise parse_error("Expected \"M rows = ..., cols = ...\"", field_line("M"))
      {match[1].chars, match[2].chars}
    end
  end
end

Bio::FormatDetector.register(Bio::AAindex1::FORMAT_NAME) { |head| Bio::AAindex1.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::AAindex1::FORMAT_NAME, Bio::AAindex1)
Bio::FormatDetector.register(Bio::AAindex2::FORMAT_NAME) { |head| Bio::AAindex2.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::AAindex2::FORMAT_NAME, Bio::AAindex2)
