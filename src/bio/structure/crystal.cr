require "./linalg"
require "./entities"
require "./symmetry"
require "./assembly"
require "./neighbor"

module Bio::Structure
  struct Cell
    # The inverse of `orthogonalization`: `fractional = F · cartesian`.
    def fractionalization : Mat3
      Mat3.from_columns(to_fractional(Vec3.new(1, 0, 0)), to_fractional(Vec3.new(0, 1, 0)), to_fractional(Vec3.new(0, 0, 1)))
    end

    # The metric tensor `G`, with `G[i, j]` the dot product of cell vectors
    # `i` and `j`: the squared length of a fractional vector `f` is
    # `f · G · f`.
    def metric_tensor : Mat3
      ca = Math.cos(@alpha * Math::PI / 180)
      cb = Math.cos(@beta * Math::PI / 180)
      cg = Math.cos(@gamma * Math::PI / 180)
      Mat3.new(
        @a * @a, @a * @b * cg, @a * @c * cb,
        @a * @b * cg, @b * @b, @b * @c * ca,
        @a * @c * cb, @b * @c * ca, @c * @c)
    end

    # The reciprocal cell as a `Cell`: lengths in Å⁻¹ (no 2π), angles in
    # degrees. `cell.reciprocal.reciprocal` is `cell` again. Raises
    # `ArgumentError` for an invalid cell.
    def reciprocal : Cell
      raise ArgumentError.new("Not a valid unit cell: #{self}") unless valid?
      rad = Math::PI / 180
      ca = Math.cos(@alpha * rad)
      cb = Math.cos(@beta * rad)
      cg = Math.cos(@gamma * rad)
      sa = Math.sin(@alpha * rad)
      sb = Math.sin(@beta * rad)
      sg = Math.sin(@gamma * rad)
      v = volume
      cas = (cb * cg - ca) / (sb * sg)
      cbs = (ca * cg - cb) / (sa * sg)
      cgs = (ca * cb - cg) / (sa * sb)
      Cell.new(@b * @c * sa / v, @a * @c * sb / v, @a * @b * sg / v,
        Math.acos(cas) / rad, Math.acos(cbs) / rad, Math.acos(cgs) / rad, @space_group, @z)
    end

    # The distance between the planes of the three faces, `1/a*`, `1/b*`,
    # `1/c*`: the smallest Cartesian distance a fractional step of one cell
    # along an axis spans.
    def plane_spacings : Tuple(Float64, Float64, Float64)
      r = reciprocal
      {1.0 / r.a, 1.0 / r.b, 1.0 / r.c}
    end

    # The distance between two fractional positions (not wrapped).
    def distance(f1 : Vec3, f2 : Vec3) : Float64
      d = f1 - f2
      Math.sqrt({d.dot(metric_tensor * d), 0.0}.max)
    end

    # The fractional position moved by whole cells into `[0, 1)`.
    def wrap(f : Vec3) : Vec3
      # A tiny negative value would round to exactly 1.0 here; fold it to 0.
      w = ->(v : Float64) { r = v - v.floor; r >= 1.0 ? 0.0 : r }
      Vec3.new(w.call(f.x), w.call(f.y), w.call(f.z))
    end

    # Whether the parameters satisfy the restrictions of *system* (unique
    # axis `b` for monoclinic; hexagonal axes, or rhombohedral axes for
    # trigonal). Lengths agree within the relative tolerance *length_tol*,
    # angles within *angle_tol* degrees.
    def compatible_with?(system : CrystalSystem, length_tol : Float64 = 1e-3, angle_tol : Float64 = 0.1) : Bool
      leq = ->(x : Float64, y : Float64) { (x - y).abs <= length_tol * {x.abs, y.abs}.max }
      aeq = ->(x : Float64, y : Float64) { (x - y).abs <= angle_tol }
      right = aeq.call(@alpha, 90.0) && aeq.call(@beta, 90.0) && aeq.call(@gamma, 90.0)
      case system
      in .triclinic?    then true
      in .monoclinic?   then aeq.call(@alpha, 90.0) && aeq.call(@gamma, 90.0)
      in .orthorhombic? then right
      in .tetragonal?   then leq.call(@a, @b) && right
      in .hexagonal?    then leq.call(@a, @b) && aeq.call(@alpha, 90.0) && aeq.call(@beta, 90.0) && aeq.call(@gamma, 120.0)
      in .trigonal?
        (leq.call(@a, @b) && aeq.call(@alpha, 90.0) && aeq.call(@beta, 90.0) && aeq.call(@gamma, 120.0)) ||
          (leq.call(@a, @b) && leq.call(@b, @c) && aeq.call(@alpha, @beta) && aeq.call(@beta, @gamma))
      in .cubic? then leq.call(@a, @b) && leq.call(@b, @c) && right
      end
    end

    # The highest-symmetry crystal system the parameters allow (cubic >
    # hexagonal > tetragonal > orthorhombic > monoclinic > triclinic). This
    # is the metric symmetry of the cell as given; it does no Niggli
    # reduction and does not see the atoms.
    def metric_system(length_tol : Float64 = 1e-3, angle_tol : Float64 = 0.1) : CrystalSystem
      {CrystalSystem::Cubic, CrystalSystem::Hexagonal, CrystalSystem::Tetragonal, CrystalSystem::Orthorhombic,
       CrystalSystem::Monoclinic}.find { |s| compatible_with?(s, length_tol, angle_tol) } || CrystalSystem::Triclinic
    end

    # The Bravais lattice of the cell with the given centering, if the
    # parameters satisfy the system's restrictions. Raises `ArgumentError`
    # if *system* is not one the parameters satisfy or the centering does
    # not exist for it.
    def bravais(system : CrystalSystem, centering : Char = 'P') : Bravais
      raise ArgumentError.new("Cell #{self} is not #{system}") unless compatible_with?(system)
      Bravais.of(system, centering)
    end

    def to_s(io : IO) : Nil
      io << @a << ' ' << @b << ' ' << @c << ' ' << @alpha << ' ' << @beta << ' ' << @gamma << ' ' << @space_group
    end
  end

  # Symmetry mates and unit-cell contents of a crystal structure.
  module Symmetry
    # A copy of the asymmetric unit under one operator and one lattice
    # translation. `operation` includes the lattice translation (so it is
    # the full operator, as written in an `_pdbx_struct_oper_list`), and
    # `transform` is the same operation on Cartesian coordinates.
    # `distance` is the closest approach to the asymmetric unit in Å.
    record Mate, index : Int32, operation : SymmetryOperation, shift : Tuple(Int32, Int32, Int32),
      transform : Transform, distance : Float64

    # The space group of *structure*: the explicit operators the file
    # listed if any, otherwise the group named in the cell's symbol.
    # Raises `ArgumentError` for a structure without a cell, `KeyError` for
    # a symbol this library does not know.
    def self.space_group(structure : Structure) : SpaceGroup
      cell = structure.cell || raise ArgumentError.new("Structure #{structure.id} has no unit cell")
      unless structure.symmetry_operations.empty?
        return SpaceGroup.from_operations(structure.symmetry_operations, symbol: cell.space_group)
      end
      SpaceGroup.find?(cell.space_group) || raise KeyError.new("Unknown space group #{cell.space_group.inspect}; give the operations with SpaceGroup.from_operations")
    end

    # The symmetry mates of *model*'s atoms that come within *cutoff* Å of
    # the asymmetric unit, excluding the identity copy. Operators come from
    # *space_group* (default `space_group(structure)`); for each, all
    # lattice translations that can bring a copy within the cutoff are
    # tried. Sorted by distance.
    #
    # Raises `ArgumentError` for a negative cutoff or a structure without a
    # cell, `IndexError` for a missing model.
    def self.mates(structure : Structure, cutoff : Float64, *, model : Int32 = 0, space_group : SpaceGroup? = nil) : Array(Mate)
      raise ArgumentError.new("Cutoff must not be negative: #{cutoff}") if cutoff < 0
      cell = structure.cell || raise ArgumentError.new("Structure #{structure.id} has no unit cell")
      group = space_group || self.space_group(structure)
      m = structure.models[model]? || raise IndexError.new("Structure #{structure.id} has no model #{model}")
      coords = m.atoms.map(&.coord)
      return [] of Mate if coords.empty?
      frac = coords.map { |c| cell.to_fractional(c) }
      tree = KDTree.new(coords)
      recip = cell.reciprocal
      reach = {cutoff * recip.a, cutoff * recip.b, cutoff * recip.c}
      lo0 = {frac.min_of(&.x), frac.min_of(&.y), frac.min_of(&.z)}
      hi0 = {frac.max_of(&.x), frac.max_of(&.y), frac.max_of(&.z)}
      result = [] of Mate
      group.operations.each_with_index do |op, index|
        moved = frac.map { |f| op.apply(f) }
        lo = {moved.min_of(&.x), moved.min_of(&.y), moved.min_of(&.z)}
        hi = {moved.max_of(&.x), moved.max_of(&.y), moved.max_of(&.z)}
        ranges = 3.times.map do |k|
          ((lo0[k] - reach[k] - hi[k]).ceil.to_i)..((hi0[k] + reach[k] - lo[k]).floor.to_i)
        end.to_a
        ranges[0].each do |i|
          ranges[1].each do |j|
            ranges[2].each do |k|
              next if i == 0 && j == 0 && k == 0 && op.identity?
              shifted = op.translated(Vec3.new(i, j, k))
              t = shifted.to_transform(cell)
              closest = Float64::INFINITY
              moved.each_with_index do |_, n|
                p = t.apply(coords[n])
                if hit = tree.nearest(p)
                  closest = hit[1] if hit[1] < closest
                end
              end
              result << Mate.new(index, shifted, {i, j, k}, t, closest) if closest <= cutoff
            end
          end
        end
      end
      result.sort_by!(&.distance)
    end

    # The copies that fill the home unit cell: one per operator, each
    # translated by whole cells so that the centroid of its atoms has
    # fractional coordinates in `[0, 1)`. A copy whose centroid sits on a
    # cell boundary is wrapped to the lower edge.
    def self.unit_cell(structure : Structure, *, model : Int32 = 0, space_group : SpaceGroup? = nil) : Array(Mate)
      cell = structure.cell || raise ArgumentError.new("Structure #{structure.id} has no unit cell")
      group = space_group || self.space_group(structure)
      m = structure.models[model]? || raise IndexError.new("Structure #{structure.id} has no model #{model}")
      atoms = m.atoms
      raise ArgumentError.new("Model #{model} has no atoms") if atoms.empty?
      centroid = atoms.reduce(Vec3::ZERO) { |s, a| s + cell.to_fractional(a.coord) } / atoms.size
      group.operations.map_with_index do |op, index|
        c = op.apply(centroid)
        shift = {-(c.x + 1e-9).floor.to_i, -(c.y + 1e-9).floor.to_i, -(c.z + 1e-9).floor.to_i}
        shifted = op.translated(Vec3.new(shift[0], shift[1], shift[2]))
        Mate.new(index, shifted, shift, shifted.to_transform(cell), 0.0)
      end
    end

    # A new structure holding *model*'s chains transformed by each of
    # *mates* (the asymmetric unit itself is not included unless a mate is
    # the identity), named by *naming*; atom serials restart at 1.
    def self.build(structure : Structure, mates : Array(Mate), *, model : Int32 = 0,
                   naming : Assembly::ChainNaming = Assembly::ChainNaming::Suffix) : Structure
      source = structure.models[model]? || raise IndexError.new("Structure #{structure.id} has no model #{model}")
      ops = mates.map_with_index { |mate, i| Assembly::Operator.new((i + 1).to_s, mate.transform.rotation, mate.transform.translation) }
      gen = Assembly::Generator.new(source.chains.map(&.id).uniq!, ops, Assembly::ChainKind::Auth)
      out = Assembly.new("1", [gen]).build(structure, model: model, naming: naming)
      out.cell = structure.cell
      out
    end
  end

  # Lattice points and translation copies.
  module Lattice
    # The fractional positions of the lattice points of *bravais* (the
    # centering points included) for cells `0...na`, `0...nb`, `0...nc`:
    # `na·nb·nc·points_per_cell` positions. Raises `ArgumentError` for a
    # count below one.
    def self.points(na : Int32, nb : Int32, nc : Int32, bravais : Bravais = Bravais::AP) : Array(Vec3)
      raise ArgumentError.new("Cell counts must be at least 1, got #{na} #{nb} #{nc}") if na < 1 || nb < 1 || nc < 1
      extra = bravais.centering_vectors
      result = [] of Vec3
      na.times do |i|
        nb.times do |j|
          nc.times do |k|
            origin = Vec3.new(i, j, k)
            result << origin
            extra.each { |c| result << origin + c }
          end
        end
      end
      result
    end

    # The same positions in Cartesian ångströms.
    def self.cartesian_points(cell : Cell, na : Int32, nb : Int32, nc : Int32, bravais : Bravais = Bravais::AP) : Array(Vec3)
      points(na, nb, nc, bravais).map { |f| cell.to_cartesian(f) }
    end

    # A supercell: *model*'s chains copied to each of `na·nb·nc` cell
    # translations (the first keeps the original chain IDs). Raises
    # `ArgumentError` without a cell or for a count below one.
    def self.supercell(structure : Structure, na : Int32, nb : Int32, nc : Int32, *, model : Int32 = 0,
                       naming : Assembly::ChainNaming = Assembly::ChainNaming::Suffix) : Structure
      cell = structure.cell || raise ArgumentError.new("Structure #{structure.id} has no unit cell")
      mates = points(na, nb, nc).map_with_index do |f, i|
        t = Transform.new(Mat3.identity, cell.to_cartesian(f))
        Symmetry::Mate.new(i, SymmetryOperation.new(Mat3.identity, f), {f.x.to_i, f.y.to_i, f.z.to_i}, t, 0.0)
      end
      Symmetry.build(structure, mates, model: model, naming: naming)
    end
  end
end
