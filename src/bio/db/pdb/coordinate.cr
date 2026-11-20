module Bio
  class PDB
    # A point or vector in Cartesian space, in ångströms for PDB
    # coordinates.
    #
    # ```
    # a = Bio::PDB::Coordinate.new(1.0, 2.0, 2.0)
    # a.r                                                # => 3.0
    # (a - Bio::PDB::Coordinate.new(1.0, 2.0, 0.0)).to_a # => [0.0, 0.0, 2.0]
    # ```
    #
    # BioRuby's `Coordinate` is a `Vector` of three elements; this struct
    # has the same `x`, `y`, `z`, `r`, `distance`, and arithmetic, and is
    # immutable.
    struct Coordinate
      getter x : Float64
      getter y : Float64
      getter z : Float64

      def initialize(x : Number, y : Number, z : Number)
        @x = x.to_f64
        @y = y.to_f64
        @z = z.to_f64
      end

      # The coordinate of *values*, which must have three elements. Raises
      # `ArgumentError` for any other size.
      def self.from(values : Indexable(Number)) : Coordinate
        raise ArgumentError.new("A coordinate needs 3 values, not #{values.size}") unless values.size == 3
        new(values[0], values[1], values[2])
      end

      # The same as `.new`, as BioRuby writes it.
      def self.[](x : Number, y : Number, z : Number) : Coordinate
        new(x, y, z)
      end

      def +(other : Coordinate) : Coordinate
        Coordinate.new(@x + other.x, @y + other.y, @z + other.z)
      end

      def -(other : Coordinate) : Coordinate
        Coordinate.new(@x - other.x, @y - other.y, @z - other.z)
      end

      def - : Coordinate
        Coordinate.new(-@x, -@y, -@z)
      end

      def *(scalar : Number) : Coordinate
        Coordinate.new(@x * scalar, @y * scalar, @z * scalar)
      end

      def /(scalar : Number) : Coordinate
        Coordinate.new(@x / scalar, @y / scalar, @z / scalar)
      end

      # The dot product.
      def dot(other : Coordinate) : Float64
        @x * other.x + @y * other.y + @z * other.z
      end

      # The cross product.
      def cross(other : Coordinate) : Coordinate
        Coordinate.new(@y * other.z - @z * other.y, @z * other.x - @x * other.z, @x * other.y - @y * other.x)
      end

      # The length of the vector.
      def r : Float64
        Math.sqrt(dot(self))
      end

      # The distance to *other*: a coordinate, an atom, or three numbers.
      def distance(other) : Float64
        (self - Utils.to_xyz(other)).r
      end

      # Element *index* (0 is `x`, 1 `y`, 2 `z`). Raises `IndexError` for
      # any other.
      def [](index : Int) : Float64
        case index
        when 0 then @x
        when 1 then @y
        when 2 then @z
        else        raise IndexError.new("Coordinate index #{index} is not 0, 1, or 2")
        end
      end

      def to_a : Array(Float64)
        [@x, @y, @z]
      end

      # The same coordinate.
      def xyz : Coordinate
        self
      end

      def to_s(io : IO) : Nil
        io << "Coordinate[" << @x << ", " << @y << ", " << @z << ']'
      end

      def inspect(io : IO) : Nil
        to_s(io)
      end
    end
  end
end
