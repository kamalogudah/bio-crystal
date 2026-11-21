require "../errors"
require "../db/aaindex"

module Bio
  module MSA
    # A symmetric table of scores for pairs of residues, used to score
    # alignment columns.
    #
    # ```
    # dna = Bio::MSA::SubstitutionMatrix.identity("ACGT", match: 5.0, mismatch: -4.0)
    # dna['A', 'a'] # => 5.0 (residues are compared in upper case)
    # dna['A', 'G'] # => -4.0
    # dna['A', 'N'] # => 0.0 (a residue the matrix does not label scores `unknown`)
    #
    # entry = Bio::AAindex2.new(File.read("BLOSUM62.aaindex"))
    # blosum = Bio::MSA::SubstitutionMatrix.from_aaindex2(entry)
    # blosum.scaled(0.5)     # every score times 0.5
    # blosum.scaled_to(10.0) # largest |score| becomes 10
    # blosum.shifted(1.0)    # every score plus 1
    # blosum.negated         # a distance matrix turned into similarities, or back
    # ```
    #
    # * Scores are finite `Float64`s and the table is symmetric (to within
    #   1e-9); an asymmetric table raises `ArgumentError`, because a column
    #   pair would then score differently depending on which profile is first.
    # * Residues are upper-cased before lookup. A symbol the matrix does not
    #   label, such as `X` or `*`, scores `unknown` against everything,
    #   including itself; it is `0.0` unless set.
    # * No matrix is bundled. A published matrix such as BLOSUM62 can be read
    #   from the AAindex2 database (`from_aaindex2`) or from the NCBI text
    #   layout (`parse`); a transcription made by hand would be unverifiable
    #   offline.
    class SubstitutionMatrix
      getter symbols : Array(Char)
      getter unknown : Float64

      # Index of each symbol in `symbols`.
      @index : Hash(Char, Int32)
      # Row-major (k + 1)² table: the extra index k stands for "unknown".
      @table : Array(Float64)

      # Builds a matrix over *symbols* from *scores*, row-major `k × k`.
      # Raises `ArgumentError` for a wrong size, a repeated symbol, a score
      # that is not finite, or an asymmetric table.
      def initialize(symbols : Enumerable(Char), scores : Array(Float64), @unknown : Float64 = 0.0)
        @symbols = symbols.map(&.upcase).to_a
        k = @symbols.size
        raise ArgumentError.new("A substitution matrix needs at least one symbol") if k == 0
        raise ArgumentError.new("Expected #{k * k} scores for #{k} symbols, got #{scores.size}") unless scores.size == k * k
        raise ArgumentError.new("Repeated symbol in #{@symbols.join}") unless @symbols.uniq.size == k
        raise ArgumentError.new("The unknown score must be finite") unless @unknown.finite?
        @index = {} of Char => Int32
        @symbols.each_with_index { |symbol, i| @index[symbol] = i }
        @table = Array(Float64).new((k + 1) * (k + 1), @unknown)
        k.times do |i|
          k.times do |j|
            value = scores[i * k + j]
            raise ArgumentError.new("Score #{@symbols[i]}/#{@symbols[j]} is not finite") unless value.finite?
            if j < i && (value - scores[j * k + i]).abs > 1e-9
              raise ArgumentError.new("Matrix is not symmetric at #{@symbols[j]}/#{@symbols[i]}")
            end
            @table[i * (k + 1) + j] = value
          end
        end
      end

      # A matrix scoring *match* for equal residues and *mismatch* for others.
      def self.identity(symbols : String, match : Float64 = 1.0, mismatch : Float64 = -1.0,
                        unknown : Float64 = 0.0) : SubstitutionMatrix
        identity(symbols.chars, match, mismatch, unknown)
      end

      def self.identity(symbols : Array(Char), match : Float64 = 1.0, mismatch : Float64 = -1.0,
                        unknown : Float64 = 0.0) : SubstitutionMatrix
        k = symbols.size
        new(symbols, Array(Float64).new(k * k) { |index| index // k == index % k ? match : mismatch }, unknown)
      end

      # The matrix of an AAindex2 entry. The rows and columns must name the
      # same residues. Raises `ArgumentError` if a value is missing (`NA`)
      # unless *missing* gives a score to use for those.
      def self.from_aaindex2(entry : Bio::AAindex2, *, missing : Float64? = nil, unknown : Float64 = 0.0) : SubstitutionMatrix
        rows = entry.rows
        unless rows == entry.cols
          raise ArgumentError.new("AAindex2 entry #{entry.entry_id} has different row and column residues")
        end
        values = entry.matrix.flat_map do |row|
          row.map do |value|
            value || missing || raise ArgumentError.new("AAindex2 entry #{entry.entry_id} has missing values")
          end
        end
        new(rows, values, unknown)
      end

      # A matrix from a per-residue property such as an AAindex1 scale:
      # the score of two residues is `-|x - y|`, so that equal property values
      # score 0 and the most different score lowest. Residues without a value
      # are left out. Scale and shift it to taste.
      def self.from_property(values : Hash(Char, Float64?), unknown : Float64 = 0.0) : SubstitutionMatrix
        known = values.compact_map { |residue, value| {residue, value} if value }.sort_by! { |(residue, _)| residue }
        raise ArgumentError.new("The property has no values") if known.empty?
        scores = known.flat_map { |(_, x)| known.map { |(_, y)| -(x - y).abs } }
        new(known.map(&.[0]), scores, unknown)
      end

      # The property of an AAindex1 entry as a matrix (see `.from_property`).
      def self.from_aaindex1(entry : Bio::AAindex1, unknown : Float64 = 0.0) : SubstitutionMatrix
        from_property(entry.index, unknown)
      end

      # Reads the NCBI/EMBOSS text layout: `#` comment lines, a header line
      # of column symbols, then one row per symbol starting with its symbol.
      # Rows and columns must name the same symbols (`*` included, if
      # present). Raises `Bio::ParseError` (format `substitution matrix`) for
      # a ragged row, a number that does not parse, or a missing row.
      def self.parse(text : String, *, unknown : Float64 = 0.0) : SubstitutionMatrix
        lines = text.each_line.with_index(1).reject { |(line, _)| line.strip.empty? || line.lstrip.starts_with?('#') }.to_a
        raise parse_error("No matrix found", nil) if lines.empty?
        header, header_line = lines.first
        columns = header.split
        raise parse_error("A column symbol is longer than one character", header_line) unless columns.all? { |symbol| symbol.size == 1 }
        symbols = columns.map(&.[0])
        body = lines.skip(1)
        raise parse_error("Expected #{symbols.size} rows, found #{body.size}", header_line) unless body.size == symbols.size
        scores = [] of Float64
        body.each_with_index do |(line, number), i|
          words = line.split
          unless words.size == symbols.size + 1 && words[0] == symbols[i].to_s
            raise parse_error("Row #{i + 1} must be #{symbols[i]} followed by #{symbols.size} scores", number)
          end
          words.skip(1).each do |word|
            scores << (word.to_f? || raise parse_error("Not a number: #{word.inspect}", number))
          end
        end
        begin
          new(symbols, scores, unknown)
        rescue error : ArgumentError
          raise parse_error(error.message || "Invalid matrix", header_line)
        end
      end

      private def self.parse_error(message : String, line : Int32?) : ParseError
        ParseError.new(message, format: "substitution matrix", line_number: line.try(&.to_i64))
      end

      # The score of residues *a* and *b*.
      def [](a : Char, b : Char) : Float64
        @table[code(a) * (@symbols.size + 1) + code(b)]
      end

      # The table index of *residue*: its position in `symbols`, or
      # `symbols.size` for an unlabeled residue.
      def code(residue : Char) : Int32
        @index[residue]? || @index[residue.upcase]? || @symbols.size
      end

      # The score for table indexes from `#code`.
      @[AlwaysInline]
      def score(a : Int32, b : Int32) : Float64
        @table.unsafe_fetch(a * (@symbols.size + 1) + b)
      end

      def size : Int32
        @symbols.size
      end

      def includes?(residue : Char) : Bool
        @index.has_key?(residue.upcase)
      end

      # The lowest score of the labeled pairs.
      def min : Float64
        pairs.min
      end

      # The highest score of the labeled pairs.
      def max : Float64
        pairs.max
      end

      # Every score multiplied by *factor* (the unknown score too).
      def scaled(factor : Float64) : SubstitutionMatrix
        raise ArgumentError.new("The scale factor must be finite") unless factor.finite?
        SubstitutionMatrix.new(@symbols, pairs.map(&.*(factor)), @unknown * factor)
      end

      # Scaled so that the largest absolute score is *limit*. Raises
      # `ArgumentError` for a matrix of zeros or a non-positive limit.
      def scaled_to(limit : Float64) : SubstitutionMatrix
        raise ArgumentError.new("The limit must be positive") unless limit > 0
        top = pairs.max_of(&.abs)
        raise ArgumentError.new("Cannot scale a matrix of zeros") if top == 0
        scaled(limit / top)
      end

      # Every score plus *offset* (the unknown score too).
      def shifted(offset : Float64) : SubstitutionMatrix
        SubstitutionMatrix.new(@symbols, pairs.map(&.+(offset)), @unknown + offset)
      end

      # Every score negated (the unknown score too).
      def negated : SubstitutionMatrix
        scaled(-1.0)
      end

      # The same scores with another unknown score.
      def with_unknown(value : Float64) : SubstitutionMatrix
        SubstitutionMatrix.new(@symbols, pairs, value)
      end

      # The scores of the labeled pairs, row-major.
      def pairs : Array(Float64)
        k = @symbols.size
        Array(Float64).new(k * k) { |index| @table[(index // k) * (k + 1) + index % k] }
      end

      def inspect(io : IO) : Nil
        io << "#<Bio::MSA::SubstitutionMatrix " << @symbols.join << '>'
      end
    end
  end
end
