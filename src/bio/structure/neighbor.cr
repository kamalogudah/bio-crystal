require "./entities"

module Bio::Structure
  # A static 3-D k-d tree over points, for radius and nearest-neighbour
  # queries.
  #
  # ```
  # tree = Bio::Structure::KDTree.new(points)
  # tree.radius(center, 5.0) # => indices of points within 5 Å (unsorted)
  # tree.nearest(center)     # => {index, distance}
  # tree.pairs(3.5)          # => index pairs closer than 3.5 Å, i < j
  # ```
  #
  # Points are kept by index into the array given. Queries include points
  # exactly on the radius. Building is O(n log n); a radius query visits
  # O(log n + k) nodes for k results. Negative radii raise `ArgumentError`;
  # an empty tree answers empty (`nearest` returns `nil`).
  class KDTree
    LEAF_SIZE = 8

    getter points : Array(Vec3)
    @order : Array(Int32)
    @nodes : Array(Node)

    private struct Node
      getter lo : Int32
      getter hi : Int32
      getter axis : Int8
      getter split : Float64
      getter left : Int32
      getter right : Int32

      def initialize(@lo : Int32, @hi : Int32, @axis : Int8, @split : Float64, @left : Int32, @right : Int32)
      end

      def leaf? : Bool
        @left < 0
      end
    end

    def initialize(@points : Array(Vec3))
      @order = Array.new(@points.size) { |i| i }
      @nodes = [] of Node
      build(0, @points.size) unless @points.empty?
    end

    def size : Int32
      @points.size
    end

    private def coord(i : Int32, axis : Int8) : Float64
      p = @points.unsafe_fetch(i)
      axis == 0 ? p.x : (axis == 1 ? p.y : p.z)
    end

    private def build(lo : Int32, hi : Int32) : Int32
      index = @nodes.size
      if hi - lo <= LEAF_SIZE
        @nodes << Node.new(lo, hi, 0_i8, 0.0, -1, -1)
        return index
      end
      min = Vec3.new(Float64::INFINITY, Float64::INFINITY, Float64::INFINITY)
      max = Vec3.new(-Float64::INFINITY, -Float64::INFINITY, -Float64::INFINITY)
      (lo...hi).each do |k|
        p = @points[@order[k]]
        min = Vec3.new({min.x, p.x}.min, {min.y, p.y}.min, {min.z, p.z}.min)
        max = Vec3.new({max.x, p.x}.max, {max.y, p.y}.max, {max.z, p.z}.max)
      end
      ext = max - min
      axis = (ext.x >= ext.y && ext.x >= ext.z ? 0 : (ext.y >= ext.z ? 1 : 2)).to_i8
      slice = @order[lo...hi]
      slice.sort_by! { |i| coord(i, axis) }
      slice.each_with_index { |v, k| @order[lo + k] = v }
      mid = (lo + hi) // 2
      split = coord(@order[mid], axis)
      @nodes << Node.new(lo, hi, axis, split, 0, 0)
      left = build(lo, mid)
      right = build(mid, hi)
      @nodes[index] = Node.new(lo, hi, axis, split, left, right)
      index
    end

    # Indices of the points within *r* of *center*.
    def radius(center : Vec3, r : Float64) : Array(Int32)
      raise ArgumentError.new("Radius must not be negative: #{r}") if r < 0
      found = [] of Int32
      each_within(center, r) { |i| found << i }
      found
    end

    def each_within(center : Vec3, r : Float64, &block : Int32 ->) : Nil
      raise ArgumentError.new("Radius must not be negative: #{r}") if r < 0
      search(center, r, r * r, 0, &block) unless @points.empty?
    end

    private def search(center : Vec3, r : Float64, r2 : Float64, node : Int32 = 0, &block : Int32 ->) : Nil
      n = @nodes.unsafe_fetch(node)
      if n.leaf?
        (n.lo...n.hi).each do |k|
          i = @order.unsafe_fetch(k)
          yield i if @points.unsafe_fetch(i).distance2(center) <= r2
        end
        return
      end
      c = n.axis == 0 ? center.x : (n.axis == 1 ? center.y : center.z)
      # Points equal to the split may lie on either side.
      search(center, r, r2, n.left, &block) if c - r <= n.split
      search(center, r, r2, n.right, &block) if c + r >= n.split
    end

    # The nearest point to *q*: `{index, distance}`, or `nil` when empty.
    def nearest(q : Vec3) : {Int32, Float64}?
      return if @points.empty?
      best = -1
      best_d2 = Float64::INFINITY
      # Depth-first with pruning by the splitting plane.
      visit = uninitialized Proc(Int32, Nil)
      visit = ->(node : Int32) {
        n = @nodes[node]
        if n.leaf?
          (n.lo...n.hi).each do |k|
            i = @order[k]
            d = @points[i].distance2(q)
            if d < best_d2 || (d == best_d2 && i < best)
              best_d2 = d
              best = i
            end
          end
        else
          c = n.axis == 0 ? q.x : (n.axis == 1 ? q.y : q.z)
          near, far = c < n.split ? {n.left, n.right} : {n.right, n.left}
          visit.call(near)
          visit.call(far) if (c - n.split) ** 2 <= best_d2
        end
        nil
      }
      visit.call(0)
      {best, Math.sqrt(best_d2)}
    end

    # All pairs `{i, j}` with `i < j` of points within *r* of each other.
    def pairs(r : Float64) : Array({Int32, Int32})
      result = [] of {Int32, Int32}
      @points.each_with_index do |p, i|
        each_within(p, r) { |j| result << {i, j} if j > i }
      end
      result
    end
  end

  # Neighbour search over the atoms of an entity, as with Biopython's
  # `NeighborSearch`.
  #
  # ```
  # ns = Bio::Structure::NeighborSearch.new(model.atoms)
  # ns.search(atom.coord, 6.0)      # atoms within 6 Å
  # ns.search(atom.coord, 6.0, 'R') # residues having such an atom
  # ns.search_all(4.0, 'A')         # atom pairs closer than 4 Å
  # ```
  #
  # The level is `'A'` (atoms), `'R'`, `'C'`, `'M'`, or `'S'`. Results at
  # coarser levels are unique and in first-seen order. Pairs at the atom level
  # exclude an atom paired with itself; at coarser levels a pair of the same
  # entity is excluded. A disordered atom is searched at its selected
  # position.
  class NeighborSearch
    getter atoms : Array(Atom)
    @tree : KDTree

    def initialize(@atoms : Array(Atom))
      @tree = KDTree.new(@atoms.map(&.coord))
    end

    def search(center : Vec3, radius : Float64, level : Char = 'A') : Array(Entity)
      hits = @tree.radius(center, radius).sort!
      lift(hits.map { |i| @atoms[i] }, level)
    end

    def search_all(radius : Float64, level : Char = 'A') : Array({Entity, Entity})
      seen = Set({UInt64, UInt64}).new
      result = [] of {Entity, Entity}
      @tree.pairs(radius).sort!.each do |(i, j)|
        a = at_level(@atoms[i], level)
        b = at_level(@atoms[j], level)
        next if a.same?(b)
        key = {a.object_id, b.object_id}
        key = {b.object_id, a.object_id} if key[0] > key[1]
        next unless seen.add?(key)
        result << {a, b}
      end
      result
    end

    private def lift(atoms : Array(Atom), level : Char) : Array(Entity)
      return atoms.map(&.as(Entity)) if level == 'A'
      seen = Set(UInt64).new
      result = [] of Entity
      atoms.each do |a|
        e = at_level(a, level)
        result << e if seen.add?(e.object_id)
      end
      result
    end

    private def at_level(a : Atom, level : Char) : Entity
      case level
      when 'A' then a
      when 'R' then a.parent
      when 'C' then a.parent.parent
      when 'M' then a.parent.parent.parent
      when 'S' then a.parent.parent.parent.parent
      else          raise ArgumentError.new("Unknown level #{level.inspect} (use A, R, C, M, or S)")
      end
    end
  end
end
