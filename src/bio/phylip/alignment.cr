require "../errors"
require "../alignment"
require "../io/report_text"

module Bio::Phylip
  # How a PHYLIP file separates a name from its residues.
  enum Names
    # PHYLIP's own rule: the name is the first 10 characters of the line,
    # padded with spaces, and may contain spaces. Programs of the PHYLIP
    # package read and write this.
    Strict
    # The name runs to the first whitespace, as RAxML and PhyML read it, so
    # it can be longer than 10 characters but has no spaces.
    Relaxed

    # :nodoc:
    def split(line : String) : {String, String}
      if strict?
        {line[0, 10]?.try(&.strip) || line.strip, line[10..]? || ""}
      else
        name, _, rest = line.lstrip.partition(/\s+/)
        {name, rest}
      end
    end
  end

  # One PHYLIP alignment data set: the `n L` header, then the rows,
  # interleaved or sequential. BioRuby's `Bio::Phylip::PhylipFormat`.
  #
  # ```
  # phylip = Bio::Phylip::PhylipFormat.new(File.read("infile"))
  # phylip.number_of_sequences             # => 9
  # phylip.alignment_length                # => 84
  # phylip.interleaved?                    # => true
  # phylip.alignment["Gamma 1"].seq[0, 10] # => "GCAGATGGGC"
  # ```
  #
  # The header gives the number of rows and of columns. In the sequential
  # layout each row's first line has its name and the row's later lines
  # follow it; interleaved, the first block has every row's name line, and
  # each later block one more line for every row, in the same order. Blank
  # lines are ignored. In residues, spaces and digits are ignored, as PHYLIP
  # does; every other character, gaps (`-`), missing data (`?`), and
  # PHYLIP's "same as the first sequence" (`.`) included, is kept as written.
  #
  # Both layouts read the same when every row is on one line. Otherwise the
  # layout is *interleaved* if given; if not, the reader tries the layout
  # that the second line suggests (a line starting with a space continues a
  # sequential row, as PHYLIP writes it) and then the other, keeping the
  # first that gives every row exactly the header's length. Pass
  # *interleaved* for files where both would fit.
  #
  # Positions are zero-based in the `Bio::Alignment` it returns; PHYLIP
  # programs number columns from 1.
  class PhylipFormat
    getter number_of_sequences : Int32
    getter alignment_length : Int32

    # Row names, in order.
    getter names : Array(String)

    # Row residues, in order, with spaces and digits removed.
    getter sequences : Array(String)

    getter? interleaved : Bool

    # :nodoc:
    def initialize(@number_of_sequences, @alignment_length, @names, @sequences, @interleaved)
    end

    # Parses the single data set in *input*. *names* picks how names are
    # read. Raises `Bio::ParseError` (format `PHYLIP`) for a malformed
    # header, rows that do not have the header's length, residues that are
    # not printable ASCII, or a second data set (read those with
    # `AlignmentReader`).
    def self.new(input : String | IO, *, names : Names = Names::Strict, interleaved : Bool? = nil) : self
      reader = AlignmentReader.new(input, names: names, interleaved: interleaved)
      format = reader.read_next || raise ParseError.new("No PHYLIP data set", format: "PHYLIP")
      if reader.read_next
        raise ParseError.new("More than one data set; read them with Bio::Phylip::AlignmentReader", format: "PHYLIP")
      end
      format
    end

    # The rows as a `Bio::Alignment`, named as in the file.
    def alignment : Bio::Alignment
      Bio::Alignment.new(@names.zip(@sequences))
    end
  end

  # Reads every data set of a PHYLIP alignment file in turn, such as the
  # replicates `seqboot` writes.
  #
  # ```
  # File.open("outfile") do |file|
  #   Bio::Phylip::AlignmentReader.new(file).each do |replicate|
  #     replicate.alignment.size # => 9
  #   end
  # end
  # ```
  #
  # Lines are read as needed, so memory stays bounded by one data set. See
  # `PhylipFormat` for the layout and errors.
  class AlignmentReader
    include Iterator(PhylipFormat)

    getter names : Names
    getter interleaved : Bool?

    @lines : ReportLines

    # Reads *input*. *max_line_size* caps one line.
    def initialize(input : String | IO, *, @names : Names = Names::Strict, @interleaved : Bool? = nil,
                   max_line_size : Int32? = nil)
      io = input.is_a?(String) ? IO::Memory.new(input) : input
      @lines = ReportLines.new(io, "PHYLIP", max_line_size)
    end

    # Opens *path*, yields a reader, and closes the file afterwards.
    def self.open(path : Path | String, *, names : Names = Names::Strict, interleaved : Bool? = nil,
                  & : self -> T) : T forall T
      File.open(path, "rb") { |file| yield new(file, names: names, interleaved: interleaved) }
    end

    def next : PhylipFormat | Iterator::Stop
      read_next || stop
    end

    # :nodoc:
    def read_next : PhylipFormat?
      count, length = read_header || return
      failures = [] of ParseError
      layouts.each do |layout|
        result = layout ? interleaved(count, length) : sequential(count, length)
        if result.is_a?(ParseError)
          failures << result
        else
          consumed, names, sequences = result
          @lines.skip(consumed)
          return PhylipFormat.new(count, length, names, sequences, layout)
        end
      end
      raise failures.first
    end

    # The number of sequences and sites, or `nil` at the end of the input.
    private def read_header : {Int32, Int32}?
      while (line = @lines.peek) && line.blank?
        @lines.gets
      end
      header = @lines.gets || return
      words = header.split
      count, length = words.size == 2 ? {words[0].to_i?, words[1].to_i?} : {nil, nil}
      unless count && length && count > 0 && length > 0
        raise @lines.error("Expected a header with the number of sequences and sites")
      end
      {count, length}
    end

    # The layouts to try, in order: `true` for interleaved.
    private def layouts : Array(Bool)
      forced = @interleaved
      return [forced] unless forced.nil?
      second = nonblank(1)
      second && line_at(second).starts_with?(' ') ? [false, true] : [true, false]
    end

    # The lookahead line at *index*, which `#nonblank` found.
    private def line_at(index : Int32) : String
      @lines.peek(index) || raise @lines.error("Unexpected end of input")
    end

    # Index in the lookahead of the *n*th (0-based) nonblank line, or `nil`.
    private def nonblank(n : Int32, from : Int32 = 0) : Int32?
      index = from
      seen = 0
      while line = @lines.peek(index)
        unless line.blank?
          return index if seen == n
          seen += 1
        end
        index += 1
      end
    end

    private alias Parsed = {Int32, Array(String), Array(String)} | ParseError

    private def sequential(count : Int32, length : Int32) : Parsed
      names, sequences = [] of String, [] of String
      index = 0
      count.times do
        index = nonblank(0, index) || return @lines.error("Expected #{count} sequences, found #{names.size}")
        name, rest = @names.split(line_at(index))
        return @lines.error("Missing sequence name", index) if name.empty?
        residues = residues(rest, index) || return @lines.error("Invalid residue", index)
        index += 1
        while residues.size < length
          index = nonblank(0, index) || return @lines.error("Sequence #{name} has #{residues.size} of #{length} sites")
          residues += residues(line_at(index), index) || return @lines.error("Invalid residue", index)
          index += 1
        end
        return @lines.error("Sequence #{name} has more than #{length} sites", index - 1) if residues.size > length
        names << name
        sequences << residues
      end
      {index, names, sequences}
    end

    private def interleaved(count : Int32, length : Int32) : Parsed
      names, sequences = [] of String, [] of String
      index = 0
      count.times do
        index = nonblank(0, index) || return @lines.error("Expected #{count} sequences, found #{names.size}")
        name, rest = @names.split(line_at(index))
        return @lines.error("Missing sequence name", index) if name.empty?
        names << name
        sequences << (residues(rest, index) || return @lines.error("Invalid residue", index))
        index += 1
      end
      while sequences.any? { |seq| seq.size < length }
        count.times do |row|
          index = nonblank(0, index) || return @lines.error("Sequence #{names[row]} has #{sequences[row].size} of #{length} sites")
          sequences[row] += residues(line_at(index), index) || return @lines.error("Invalid residue", index)
          index += 1
        end
      end
      if row = sequences.index { |seq| seq.size != length }
        return @lines.error("Sequence #{names[row]} has #{sequences[row].size} sites, not #{length}", index - 1)
      end
      {index, names, sequences}
    end

    # The residues of *text*, without spaces and digits, or `nil` if one is
    # not printable ASCII.
    private def residues(text : String, index : Int32) : String?
      residues = text.delete { |char| char.whitespace? || char.ascii_number? }
      residues if residues.each_char.all? { |char| Bio::Alignment.printable?(char) }
    end
  end
end
