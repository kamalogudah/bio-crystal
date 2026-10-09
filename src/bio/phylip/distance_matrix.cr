require "../errors"
require "../io/report_text"
require "./alignment"

module Bio::Phylip
  # A PHYLIP distance matrix, as `dnadist`, `protdist`, and `gendist` write
  # it and `neighbor` and `fitch` read it.
  #
  # ```
  # matrix = Bio::Phylip::DistanceMatrix.new(File.read("outfile"))
  # matrix.otus             # => 9
  # matrix.otu_names[2]     # => "Gamma 1"
  # matrix[0, 1]            # => 0.088872
  # matrix["Alpha", "Beta"] # => 0.088872
  # matrix.shape            # => Bio::Phylip::DistanceMatrix::Shape::Square
  # ```
  #
  # The first line gives the number of taxa. Each row has the taxon's name
  # and its distances; a row may go on over lines that start with a space,
  # as PHYLIP writes rows of more than seven values. Rows are square (every
  # distance, diagonal included), lower-triangular (each row's distances to
  # the earlier taxa, as `dnadist` writes with its `L` option), or
  # upper-triangular (to the later taxa); the first row's length says which.
  # A triangular matrix is filled in symmetrically with zeros on the
  # diagonal. Names are read as `Names` says.
  #
  # Raises `Bio::ParseError` (format `PHYLIP distance`) for a malformed
  # header, a row of the wrong length, a value that is not a number, too few
  # rows, or a second matrix (read those with `DistanceMatrixReader`).
  class DistanceMatrix
    # How the rows were written.
    enum Shape
      Square
      Lower
      Upper
    end

    # The number of taxa.
    getter otus : Int32

    getter otu_names : Array(String)

    # The full square matrix, row by row.
    getter matrix : Array(Array(Float64))

    getter shape : Shape

    # *matrix* must be square and as large as *names*. Raises
    # `ArgumentError` otherwise.
    def initialize(names : Enumerable(String), matrix : Enumerable(Enumerable(Float64)), @shape : Shape = Shape::Square)
      @otu_names = names.to_a
      @matrix = matrix.map(&.to_a)
      @otus = @otu_names.size
      if @matrix.size != @otus || @matrix.any? { |row| row.size != @otus }
        raise ArgumentError.new("Expected a #{@otus} x #{@otus} matrix")
      end
    end

    # Parses the single matrix in *input*. See `DistanceMatrix`.
    def self.new(input : String | IO, *, names : Names = Names::Strict) : self
      reader = DistanceMatrixReader.new(input, names: names)
      matrix = reader.read_next || raise ParseError.new("No PHYLIP distance matrix", format: "PHYLIP distance")
      if reader.read_next
        raise ParseError.new("More than one matrix; read them with Bio::Phylip::DistanceMatrixReader",
          format: "PHYLIP distance")
      end
      matrix
    end

    # The distance between the taxa at *i* and *j* (zero-based).
    def [](i : Int, j : Int) : Float64
      @matrix[i][j]
    end

    # The distance between the taxa named *a* and *b*. Raises `KeyError` for
    # an unknown name.
    def [](a : String, b : String) : Float64
      @matrix[index(a)][index(b)]
    end

    private def index(name : String) : Int32
      @otu_names.index(name) || raise KeyError.new("No taxon #{name.inspect}")
    end

    # Writes the matrix as `dnadist` does: the number of taxa, then each row
    # with its name in a 10-character field (padded or cut) and its values as
    # `%9.6f`, seven to a line, later lines starting with a space. *shape*
    # picks square or triangular rows. BioRuby's `DistanceMatrix.generate`
    # with PHYLIP's own spacing.
    def to_s(io : IO, shape : Shape = @shape) : Nil
      io << @otus.to_s.rjust(5) << '\n'
      @otus.times do |i|
        io << @otu_names[i].ljust(10)[0, 10]
        columns = case shape
                  in .square? then 0...@otus
                  in .lower?  then 0...i
                  in .upper?  then (i + 1)...@otus
                  end
        columns.each_with_index do |j, k|
          io << '\n' if k > 0 && k % 7 == 0
          io << "%9.6f" % @matrix[i][j]
        end
        io << '\n'
      end
    end

    def to_s(shape : Shape = @shape) : String
      String.build { |io| to_s(io, shape) }
    end

    # The PHYLIP text of a square *matrix* with *names* (`OTU0`, `OTU1`, ...
    # by default). BioRuby's `generate`.
    def self.generate(matrix : Enumerable(Enumerable(Float64)), names : Enumerable(String)? = nil) : String
      rows = matrix.map(&.to_a)
      new(names.try(&.to_a) || Array.new(rows.size) { |i| "OTU#{i}" }, rows).to_s
    end
  end

  # Reads every matrix of a PHYLIP distance file in turn, such as the
  # matrices `dnadist` writes for bootstrap replicates.
  #
  # ```
  # File.open("outfile") do |file|
  #   Bio::Phylip::DistanceMatrixReader.new(file).each { |matrix| p matrix[0, 1] }
  # end
  # ```
  class DistanceMatrixReader
    include Iterator(DistanceMatrix)

    getter names : Names

    @lines : ReportLines

    def initialize(input : String | IO, *, @names : Names = Names::Strict, max_line_size : Int32? = nil)
      io = input.is_a?(String) ? IO::Memory.new(input) : input
      @lines = ReportLines.new(io, "PHYLIP distance", max_line_size)
    end

    # Opens *path*, yields a reader, and closes the file afterwards.
    def self.open(path : Path | String, *, names : Names = Names::Strict, & : self -> T) : T forall T
      File.open(path, "rb") { |file| yield new(file, names: names) }
    end

    def next : DistanceMatrix | Iterator::Stop
      read_next || stop
    end

    # :nodoc:
    def read_next : DistanceMatrix?
      count = read_header || return
      name, values = read_row(0, count, nil)
      shape = shape_of(values.size, count, name)
      names, rows = [name], [values]
      (1...count).each do |i|
        name, values = read_row(i, count, shape)
        names << name
        rows << values
      end
      DistanceMatrix.new(names, square(rows, shape, count), shape)
    end

    # The number of taxa, or `nil` at the end of the input.
    private def read_header : Int32?
      while (line = @lines.peek) && line.blank?
        @lines.gets
      end
      header = @lines.gets || return
      count = header.strip.to_i?
      raise @lines.error("Expected a header with the number of taxa") unless count && count > 0
      count
    end

    # Reads row *i*: its name line, and the lines starting with a space that
    # continue it while it needs more values (all *count* while the shape is
    # unknown).
    private def read_row(i : Int32, count : Int32, shape : DistanceMatrix::Shape?) : {String, Array(Float64)}
      line = @lines.gets
      raise @lines.error("Expected #{count} rows, found #{i}") if line.nil? || line.blank? || line.starts_with?(' ')
      name, rest = @names.split(line)
      raise @lines.error("Missing taxon name") if name.empty?
      values = distances(rest, name)
      needed = shape ? expected(shape, count, i) : count
      while values.size < needed && (more = @lines.peek) && more.starts_with?(' ') && !more.blank?
        @lines.gets
        values.concat(distances(more, name))
      end
      if shape && values.size != needed
        raise @lines.error("Row has #{values.size} distances, expected #{needed}", entry_id: name)
      end
      {name, values}
    end

    private def distances(text : String, name : String) : Array(Float64)
      text.split.map { |word| ReportText.float?(word) || raise @lines.error("Invalid distance #{word.inspect}", entry_id: name) }
    end

    # The shape a first row of *size* distances gives.
    private def shape_of(size : Int32, count : Int32, name : String) : DistanceMatrix::Shape
      case size
      when count     then DistanceMatrix::Shape::Square
      when 0         then DistanceMatrix::Shape::Lower
      when count - 1 then DistanceMatrix::Shape::Upper
      else                raise @lines.error("Row has #{size} distances for #{count} taxa", entry_id: name)
      end
    end

    private def expected(shape : DistanceMatrix::Shape, count : Int32, row : Int32) : Int32
      case shape
      in .square? then count
      in .lower?  then row
      in .upper?  then count - 1 - row
      end
    end

    private def square(rows : Array(Array(Float64)), shape : DistanceMatrix::Shape, count : Int32) : Array(Array(Float64))
      return rows if shape.square?
      matrix = Array.new(count) { Array.new(count, 0.0) }
      rows.each_with_index do |values, i|
        values.each_with_index do |value, k|
          j = shape.lower? ? k : i + 1 + k
          matrix[i][j] = matrix[j][i] = value
        end
      end
      matrix
    end
  end
end
