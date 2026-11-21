require "../alignment"
require "../tree"

module Bio::Phylo
  # Raised when a distance cannot be computed: two rows share no comparable
  # column, or the model's logarithm has no real value (saturation).
  class DistanceError < ArgumentError
  end

  # A symmetric matrix of distances between named taxa, `0.0` on the diagonal.
  #
  # ```
  # m = Bio::Phylo::DistanceMatrix.new(%w(a b c), [[0.0, 1.0, 2.0], [1.0, 0.0, 3.0], [2.0, 3.0, 0.0]])
  # m["a", "c"] # => 2.0
  # ```
  class DistanceMatrix
    getter names : Array(String)
    getter values : Array(Array(Float64))

    # Raises `ArgumentError` if the matrix is not square or not symmetric, has
    # a nonzero diagonal or a non-finite entry, or repeats a name. Negative
    # entries are allowed.
    def initialize(@names : Array(String), @values : Array(Array(Float64)))
      n = @names.size
      raise ArgumentError.new("Expected a #{n}x#{n} matrix") unless @values.size == n && @values.all? { |row| row.size == n }
      raise ArgumentError.new("Taxon names must be unique") unless @names.uniq.size == n
      n.times do |i|
        raise ArgumentError.new("The diagonal must be 0.0") unless @values[i][i] == 0.0
        n.times do |j|
          value = @values[i][j]
          raise ArgumentError.new("Distance #{@names[i]}/#{@names[j]} must be finite, not #{value}") unless value.finite?
          raise ArgumentError.new("The matrix is not symmetric at #{@names[i]}/#{@names[j]}") unless value == @values[j][i]
        end
      end
    end

    # The patristic distances between the leaves of *tree*, by leaf name.
    #
    # Raises `ArgumentError` for an unnamed or repeated leaf name or an unknown
    # branch length.
    def self.from_tree(tree : Bio::Tree) : DistanceMatrix
      leaves = tree.leaves
      names = leaves.map { |leaf| leaf.name || raise ArgumentError.new("Every leaf needs a name") }
      matrix = tree.distance_matrix(leaves).map { |row| row.map { |v| v || raise ArgumentError.new("A branch length is unknown") } }
      new(names, matrix)
    end

    def size : Int32
      @names.size
    end

    def [](i : Int32, j : Int32) : Float64
      @values[i][j]
    end

    # Raises `KeyError` for an unknown name.
    def [](a : String, b : String) : Float64
      @values[index(a)][index(b)]
    end

    def index(name : String) : Int32
      @names.index(name) || raise KeyError.new("No taxon #{name.inspect}")
    end

    # PHYLIP square format, names padded to 10 characters, 6 decimals.
    def to_phylip : String
      String.build do |io|
        io << "    " << size << '\n'
        @names.each_with_index do |name, i|
          io << name.ljust(10)
          @values[i].each { |v| io << ' ' << sprintf("%.6f", v) }
          io << '\n'
        end
      end
    end
  end

  # Pairwise distances between the rows of an alignment.
  #
  # Every calculator uses **pairwise deletion**: a column is compared only when
  # both rows have a residue there, where a gap is any `Alignment#gap?`
  # symbol and `N`, `?`, `X` (case-insensitive) count as missing too. The
  # comparison is case-insensitive and `U` equals `T`. Rows shorter than the
  # alignment are padded with gaps. A pair with no comparable column raises
  # `DistanceError`; a saturated pair (where the model's logarithm is not
  # defined) also raises `DistanceError` rather than returning infinity.
  abstract class Distance
    # Raises `DistanceError` and `ArgumentError` as described above, and for
    # fewer than two rows.
    def matrix(alignment : Bio::Alignment) : DistanceMatrix
      raise ArgumentError.new("A distance matrix needs at least two rows") if alignment.size < 2
      rows = alignment.map { |row| padded(row.seq, alignment.length) }
      names = alignment.names
      n = rows.size
      values = Array.new(n) { Array(Float64).new(n, 0.0) }
      n.times do |i|
        ((i + 1)...n).each do |j|
          d = pair(rows[i], rows[j], alignment, names[i], names[j])
          values[i][j] = values[j][i] = d
        end
      end
      DistanceMatrix.new(names, values)
    end

    # The distance between two rows of the alignment, by name.
    def between(alignment : Bio::Alignment, a : String, b : String) : Float64
      length = alignment.length
      pair(padded(alignment[a].seq, length), padded(alignment[b].seq, length), alignment, a, b)
    end

    protected abstract def distance(counts : Counts, a : String, b : String) : Float64

    # Aligned-column counts for one pair.
    struct Counts
      getter compared : Int32
      getter differences : Int32
      getter transitions : Int32
      getter transversions : Int32

      def initialize(@compared, @differences, @transitions, @transversions)
      end

      def p : Float64
        @differences / @compared
      end
    end

    private def padded(seq : String, length : Int32) : String
      seq.size < length ? seq + "-" * (length - seq.size) : seq
    end

    private def pair(x : String, y : String, alignment : Bio::Alignment, a : String, b : String) : Float64
      compared = 0
      differences = 0
      ts = 0
      tv = 0
      x.each_char_with_index do |c1, k|
        c2 = y[k]
        u = residue(c1, alignment)
        v = residue(c2, alignment)
        next unless u && v
        compared += 1
        next if u == v
        differences += 1
        if purine?(u) && purine?(v) || pyrimidine?(u) && pyrimidine?(v)
          ts += 1
        else
          tv += 1
        end
      end
      raise DistanceError.new("#{a.inspect} and #{b.inspect} share no comparable column") if compared == 0
      distance(Counts.new(compared, differences, ts, tv), a, b)
    end

    private def residue(c : Char, alignment : Bio::Alignment) : Char?
      return nil if alignment.gap?(c)
      u = c.upcase
      return nil if u == 'N' || u == '?' || u == 'X'
      u == 'U' ? 'T' : u
    end

    private def purine?(c : Char) : Bool
      c == 'A' || c == 'G'
    end

    private def pyrimidine?(c : Char) : Bool
      c == 'C' || c == 'T'
    end
  end

  # The proportion of compared columns that differ (1 − identity).
  class IdentityDistance < Distance
    protected def distance(counts : Counts, a : String, b : String) : Float64
      counts.p
    end
  end

  # Jukes–Cantor (1969) for nucleotides: `d = −¾ ln(1 − 4p/3)`. Saturated for
  # `p ≥ 0.75`.
  class JukesCantor < Distance
    protected def distance(counts : Counts, a : String, b : String) : Float64
      arg = 1.0 - 4.0 * counts.p / 3.0
      raise DistanceError.new("#{a.inspect} and #{b.inspect} are saturated under Jukes-Cantor") if arg <= 0.0
      -0.75 * Math.log(arg)
    end
  end

  # Kimura (1980) two-parameter for nucleotides, with transition proportion
  # `P` and transversion proportion `Q`: `d = −½ ln(1−2P−Q) − ¼ ln(1−2Q)`.
  class Kimura2P < Distance
    protected def distance(counts : Counts, a : String, b : String) : Float64
      pp = counts.transitions / counts.compared
      q = counts.transversions / counts.compared
      x = 1.0 - 2.0 * pp - q
      y = 1.0 - 2.0 * q
      raise DistanceError.new("#{a.inspect} and #{b.inspect} are saturated under Kimura 2-parameter") if x <= 0.0 || y <= 0.0
      -0.5 * Math.log(x) - 0.25 * Math.log(y)
    end
  end

  # The Poisson correction for amino acids: `d = −ln(1 − p)`. Saturated for
  # `p = 1`.
  class PoissonDistance < Distance
    protected def distance(counts : Counts, a : String, b : String) : Float64
      raise DistanceError.new("#{a.inspect} and #{b.inspect} are saturated under Poisson") if counts.p >= 1.0
      -Math.log(1.0 - counts.p)
    end
  end

  # Kimura's (1983) empirical protein correction: `d = −ln(1 − p − 0.2p²)`.
  # Saturated where the argument is not positive (`p ≥ 0.8541`).
  class KimuraProtein < Distance
    protected def distance(counts : Counts, a : String, b : String) : Float64
      p = counts.p
      arg = 1.0 - p - 0.2 * p * p
      raise DistanceError.new("#{a.inspect} and #{b.inspect} are saturated under Kimura protein") if arg <= 0.0
      -Math.log(arg)
    end
  end
end
