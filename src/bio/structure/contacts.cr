require "./entities"
require "./analysis"

module Bio::Structure
  # Atom–atom and residue–residue contacts, and the interface between two
  # chains with its buried surface area.
  #
  # ```
  # a, b = model["A"], model["B"]
  # Bio::Structure::Contacts.between(a.atoms, b.atoms, 4.5) # => atom pairs ≤ 4.5 Å
  # i = Bio::Structure::Interface.between(a, b, cutoff: 5.0)
  # i.buried_area # Å², both partners together
  # i.residues_a.map { |r| i.buried_area_of(r) }
  # Bio::Structure::Interface.find(model) # every pair of chains in contact
  # ```
  #
  # Distances are Euclidean in Å between the positions the atoms hold (a
  # disordered atom's selected position); a contact is a pair at a distance
  # *at most* the cutoff, so a pair exactly on the cutoff is included.
  # Searches use a uniform grid whose cell edge is the cutoff, visiting the 27
  # cells around a point: the cost is linear in the number of atoms for
  # uniform density, and the result is the same as comparing every pair.
  module Contacts
    # An atom of the first set, an atom of the second, and their distance in Å.
    record AtomContact, a : Atom, b : Atom, distance : Float64

    # Two residues, how many atom pairs are within the cutoff, and the
    # smallest distance among them (Å).
    record ResidueContact, a : Residue, b : Residue, atom_pairs : Int32, min_distance : Float64

    # A uniform grid over atoms for fixed-radius queries.
    class Grid
      getter cell_size : Float64
      @cells : Hash({Int32, Int32, Int32}, Array(Int32))
      @atoms : Array(Atom)
      @coords : Array(Vec3)

      # Raises `ArgumentError` for a cell size that is not positive and finite.
      def initialize(@atoms : Array(Atom), @cell_size : Float64)
        raise ArgumentError.new("Cell size must be positive and finite: #{@cell_size}") unless @cell_size > 0 && @cell_size.finite?
        @coords = @atoms.map(&.coord)
        @cells = {} of {Int32, Int32, Int32} => Array(Int32)
        @coords.each_with_index do |c, i|
          (@cells[key(c)] ||= [] of Int32) << i
        end
      end

      def size : Int32
        @atoms.size
      end

      private def key(c : Vec3) : {Int32, Int32, Int32}
        {(c.x / @cell_size).floor.to_i, (c.y / @cell_size).floor.to_i, (c.z / @cell_size).floor.to_i}
      end

      # Yields each atom within *r* (≤ the cell size) of *center* with its
      # distance. Raises `ArgumentError` for a radius above the cell size.
      def each_within(center : Vec3, r : Float64, & : Atom, Float64 ->) : Nil
        raise ArgumentError.new("Radius #{r} exceeds the grid cell size #{@cell_size}") if r > @cell_size
        raise ArgumentError.new("Radius must not be negative: #{r}") if r < 0
        kx, ky, kz = key(center)
        r2 = r * r
        (kx - 1..kx + 1).each do |x|
          (ky - 1..ky + 1).each do |y|
            (kz - 1..kz + 1).each do |z|
              next unless list = @cells[{x, y, z}]?
              list.each do |i|
                d2 = @coords.unsafe_fetch(i).distance2(center)
                yield @atoms.unsafe_fetch(i), Math.sqrt(d2) if d2 <= r2
              end
            end
          end
        end
      end
    end

    # The pairs `(a in set_a, b in set_b)` within *cutoff* Å, ordered by the
    # position of `a` in *set_a*, then by distance. An atom that is in both
    # sets is not paired with itself. Raises `ArgumentError` for a cutoff that
    # is negative or not finite.
    def self.between(set_a : Array(Atom), set_b : Array(Atom), cutoff : Float64) : Array(AtomContact)
      check_cutoff(cutoff)
      return [] of AtomContact if set_a.empty? || set_b.empty?
      grid = Grid.new(set_b, cutoff > 0 ? cutoff : 1.0)
      result = [] of AtomContact
      set_a.each do |a|
        found = [] of AtomContact
        grid.each_within(a.coord, cutoff) do |b, d|
          found << AtomContact.new(a, b, d) unless a.same?(b)
        end
        found.sort_by! { |c| {c.distance, c.b.serial} }
        result.concat(found)
      end
      result
    end

    # The pairs inside one set within *cutoff* Å, each once, in the order the
    # atoms are given. With *skip_same_residue* (the default) atoms of one
    # residue are not paired.
    def self.within(atoms : Array(Atom), cutoff : Float64, *, skip_same_residue : Bool = true) : Array(AtomContact)
      check_cutoff(cutoff)
      return [] of AtomContact if atoms.empty?
      grid = Grid.new(atoms, cutoff > 0 ? cutoff : 1.0)
      position = {} of UInt64 => Int32
      atoms.each_with_index { |a, i| position[a.object_id] = i }
      result = [] of AtomContact
      atoms.each_with_index do |a, i|
        found = [] of AtomContact
        grid.each_within(a.coord, cutoff) do |b, d|
          j = position[b.object_id]
          next if j <= i
          next if skip_same_residue && a.parent.same?(b.parent)
          found << AtomContact.new(a, b, d)
        end
        found.sort_by! { |c| {position[c.b.object_id]} }
        result.concat(found)
      end
      result
    end

    # Residue pairs of *set_a*'s and *set_b*'s atoms that have at least one
    # atom pair within *cutoff*, with the counts. Ordered by the first atom
    # contact of each pair.
    def self.residue_contacts(set_a : Array(Atom), set_b : Array(Atom), cutoff : Float64) : Array(ResidueContact)
      table = {} of {UInt64, UInt64} => {Residue, Residue, Int32, Float64}
      order = [] of {UInt64, UInt64}
      between(set_a, set_b, cutoff).each do |c|
        ra = c.a.parent
        rb = c.b.parent
        k = {ra.object_id, rb.object_id}
        if cur = table[k]?
          table[k] = {cur[0], cur[1], cur[2] + 1, {cur[3], c.distance}.min}
        else
          table[k] = {ra, rb, 1, c.distance}
          order << k
        end
      end
      order.map { |k| t = table[k]; ResidueContact.new(t[0], t[1], t[2], t[3]) }
    end

    # Pairs of residues within one set of atoms, each once, excluding a
    # residue with itself.
    def self.residue_pairs(atoms : Array(Atom), cutoff : Float64) : Array(ResidueContact)
      table = {} of {UInt64, UInt64} => {Residue, Residue, Int32, Float64}
      order = [] of {UInt64, UInt64}
      within(atoms, cutoff).each do |c|
        ra = c.a.parent
        rb = c.b.parent
        k = ra.object_id < rb.object_id ? {ra.object_id, rb.object_id} : {rb.object_id, ra.object_id}
        if cur = table[k]?
          table[k] = {cur[0], cur[1], cur[2] + 1, {cur[3], c.distance}.min}
        else
          table[k] = {ra, rb, 1, c.distance}
          order << k
        end
      end
      order.map { |k| t = table[k]; ResidueContact.new(t[0], t[1], t[2], t[3]) }
    end

    private def self.check_cutoff(cutoff : Float64) : Nil
      raise ArgumentError.new("Cutoff must be finite and not negative: #{cutoff}") unless cutoff.finite? && cutoff >= 0
    end
  end

  # The interface between two chains: the residue pairs in contact and the
  # surface area each partner buries.
  #
  # Buried area is computed by Shrake–Rupley (`SASA`): for each atom of the
  # two chains, its accessible area alone minus its accessible area in the
  # complex. The *total* buried area of the interface is the sum over both
  # partners (`buried_area_a + buried_area_b`), which is twice the area one
  # partner loses when the two are equal; many papers quote half of it, so
  # `buried_area / 2` is the per-side figure. All areas are in Å².
  #
  # Only the atoms of the two chains count (nothing else is an obstacle), and
  # by default waters and hydrogens are left out (`include_water`,
  # `include_hydrogen`). A residue is an *interface residue* if it buries
  # more than `min_buried` Å² (0.0 by default, so any burial) or has an atom
  # within `cutoff` of the other chain: `residues_a` and `residues_b` list
  # those, in chain order.
  #
  # The accuracy of the area is that of Shrake–Rupley with *points* test
  # points per atom (960 by default); see `SASA`.
  class Interface
    getter chain_a : Chain
    getter chain_b : Chain
    getter cutoff : Float64
    getter contacts : Array(Contacts::ResidueContact)
    getter buried_area_a : Float64
    getter buried_area_b : Float64
    # Buried area by residue, for residues of either chain.
    getter buried : Hash(Residue, Float64)
    getter residues_a : Array(Residue)
    getter residues_b : Array(Residue)

    private def initialize(@chain_a, @chain_b, @cutoff, @contacts, @buried_area_a, @buried_area_b, @buried, @residues_a, @residues_b)
    end

    def buried_area : Float64
      @buried_area_a + @buried_area_b
    end

    # The area *residue* buries, 0.0 for a residue not in the interface.
    def buried_area_of(residue : Residue) : Float64
      @buried[residue]? || 0.0
    end

    # The number of atom pairs within the cutoff.
    def atom_pairs : Int32
      @contacts.sum(&.atom_pairs)
    end

    # The interface of two chains (which must differ). Raises
    # `ArgumentError` when they are the same chain object.
    def self.between(chain_a : Chain, chain_b : Chain, *, cutoff : Float64 = 5.0, probe : Float64 = 1.4, points : Int32 = 960,
                     include_water : Bool = false, include_hydrogen : Bool = false, min_buried : Float64 = 0.0) : Interface
      raise ArgumentError.new("An interface needs two different chains") if chain_a.same?(chain_b)
      atoms_a = filter_atoms(chain_a, include_water, include_hydrogen)
      atoms_b = filter_atoms(chain_b, include_water, include_hydrogen)
      contacts = Contacts.residue_contacts(atoms_a, atoms_b, cutoff)
      alone_a = SASA.areas(atoms_a, probe: probe, points: points)
      alone_b = SASA.areas(atoms_b, probe: probe, points: points)
      joint = SASA.areas(atoms_a + atoms_b, probe: probe, points: points)
      buried = {} of Residue => Float64
      total_a = 0.0
      total_b = 0.0
      atoms_a.each_with_index do |a, i|
        d = alone_a[i] - joint[i]
        total_a += d
        buried[a.parent] = (buried[a.parent]? || 0.0) + d
      end
      atoms_b.each_with_index do |a, i|
        d = alone_b[i] - joint[atoms_a.size + i]
        total_b += d
        buried[a.parent] = (buried[a.parent]? || 0.0) + d
      end
      touching_a = Set(UInt64).new(contacts.map(&.a.object_id))
      touching_b = Set(UInt64).new(contacts.map(&.b.object_id))
      pick = ->(chain : Chain, touching : Set(UInt64)) {
        chain.residues.select { |r| (buried[r]? || 0.0) > min_buried || touching.includes?(r.object_id) }
      }
      new(chain_a, chain_b, cutoff, contacts, total_a, total_b, buried, pick.call(chain_a, touching_a), pick.call(chain_b, touching_b))
    end

    # Every interface between chains of *model* that have at least one atom
    # pair within *cutoff*, in chain order.
    def self.find(model : Model, **options) : Array(Interface)
      cutoff = (options[:cutoff]? || 5.0).to_f
      include_water = options[:include_water]? || false
      include_hydrogen = options[:include_hydrogen]? || false
      chains = model.chains
      filtered = chains.map { |c| filter_atoms(c, include_water, include_hydrogen) }
      result = [] of Interface
      chains.each_with_index do |a, i|
        ((i + 1)...chains.size).each do |j|
          next if Contacts.between(filtered[i], filtered[j], cutoff).empty?
          result << between(a, chains[j], **options)
        end
      end
      result
    end

    private def self.filter_atoms(chain : Chain, include_water : Bool, include_hydrogen : Bool) : Array(Atom)
      chain.atoms.select do |a|
        (include_hydrogen || !{"H", "D"}.includes?(a.element.upcase)) && (include_water || !a.parent.water?)
      end
    end
  end
end
