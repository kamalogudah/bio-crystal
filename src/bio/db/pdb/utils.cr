require "./coordinate"

module Bio
  class PDB
    # Geometry on coordinates and atoms, and (included in `Residue`,
    # `Chain`, `Model`, and `Bio::PDB`) on every atom of a structure.
    #
    # ```
    # n, ca, c = residue.atoms.first(3)
    # Bio::PDB::Utils.distance(n, ca)            # => 1.46 (Å)
    # Bio::PDB::Utils.dihedral_angle(a, b, c, d) # radians, from -π to π
    # residue.geometric_centre                   # => a Bio::PDB::Coordinate
    # ```
    #
    # The functions take a `Coordinate`, an atom (its `xyz`), or three
    # numbers (an `Array` or `Tuple`) for each point.
    module Utils
      # The masses `#centre_of_gravity` gives each element, as BioRuby
      # rounds them.
      ELEMENT_MASS = {"H" => 1, "C" => 12, "N" => 14, "O" => 16, "S" => 32, "P" => 31}

      # The point *object* stands for.
      def self.to_xyz(object : Coordinate) : Coordinate
        object
      end

      # :ditto:
      def self.to_xyz(object : Record::ATOM) : Coordinate
        object.xyz
      end

      # :ditto:
      def self.to_xyz(object : Indexable(Number)) : Coordinate
        Coordinate.from(object)
      end

      # The same as `.to_xyz`.
      def self.convert_to_xyz(object) : Coordinate
        to_xyz(object)
      end

      # The distance between two points.
      def self.distance(coord1, coord2) : Float64
        (to_xyz(coord1) - to_xyz(coord2)).r
      end

      # The dihedral (torsion) angle about the bond from *coord2* to
      # *coord3*, in radians from -π to π: the angle between the plane of the
      # first three points and the plane of the last three, negative when
      # *coord4* is on the negative side of the first plane (BioRuby's
      # method, which follows the IUPAC sign convention).
      #
      # Raises `ArgumentError` if the first three or the last three points
      # are on one line, where a plane and so the angle are undefined.
      def self.dihedral_angle(coord1, coord2, coord3, coord4) : Float64
        p1, p2, p3, p4 = to_xyz(coord1), to_xyz(coord2), to_xyz(coord3), to_xyz(coord4)
        a1, b1, c1, d = calculate_plane(p1, p2, p3)
        a2, b2, c2, _ = calculate_plane(p2, p3, p4)
        norms = Math.sqrt(a1**2 + b1**2 + c1**2) * Math.sqrt(a2**2 + b2**2 + c2**2)
        raise ArgumentError.new("A dihedral angle needs two planes; three of the points are on one line") if norms == 0
        torsion = acos(((a1*a2 + b1*b2 + c1*c2) / norms).clamp(-1.0, 1.0))
        a1 * p4.x + b1 * p4.y + c1 * p4.z + d < 0 ? -torsion : torsion
      end

      # *radians* in degrees.
      def self.rad2deg(radians : Number) : Float64
        radians / Math::PI * 180
      end

      # The arc cosine of *x*, computed as BioRuby computes it, with `atan2`.
      def self.acos(x : Number) : Float64
        Math.atan2(Math.sqrt(1 - x**2), x)
      end

      # The plane through three points as `{a, b, c, d}`, the coefficients
      # of `ax + by + cz + d = 0`, with `{a, b, c}` normal to the plane.
      def self.calculate_plane(coord1, coord2, coord3) : {Float64, Float64, Float64, Float64}
        p1, p2, p3 = to_xyz(coord1), to_xyz(coord2), to_xyz(coord3)
        a = p1.y * (p2.z - p3.z) + p2.y * (p3.z - p1.z) + p3.y * (p1.z - p2.z)
        b = p1.z * (p2.x - p3.x) + p2.z * (p3.x - p1.x) + p3.z * (p1.x - p2.x)
        c = p1.x * (p2.y - p3.y) + p2.x * (p3.y - p1.y) + p3.x * (p1.y - p2.y)
        d = -(p1.x * (p2.y * p3.z - p3.y * p2.z) + p2.x * (p3.y * p1.z - p1.y * p3.z) +
              p3.x * (p1.y * p2.z - p2.y * p1.z))
        {a, b, c, d}
      end

      # The mean position of the atoms `each_atom` yields. Raises
      # `ArgumentError` if there are none.
      def geometric_centre : Coordinate
        sum = Coordinate.new(0, 0, 0)
        count = 0
        each_atom do |atom|
          sum += atom.xyz
          count += 1
        end
        raise ArgumentError.new("No atoms to take the centre of") if count == 0
        sum / count
      end

      # The position of the atoms `each_atom` yields, weighted by the masses
      # in `ELEMENT_MASS`. Raises `ArgumentError` if there are no atoms, or
      # for an atom whose element is not in the table.
      def centre_of_gravity : Coordinate
        sum = Coordinate.new(0, 0, 0)
        total = 0
        each_atom do |atom|
          element = atom.element.try(&.capitalize)
          mass = element.try { |symbol| ELEMENT_MASS[symbol]? } ||
                 raise ArgumentError.new("No mass for element #{atom.element.inspect} (atom #{atom.serial})")
          total += mass
          sum += atom.xyz * mass
        end
        raise ArgumentError.new("No atoms to take the centre of gravity of") if total == 0
        sum / total
      end
    end
  end
end
