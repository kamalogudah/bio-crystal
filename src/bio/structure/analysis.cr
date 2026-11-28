require "./entities"
require "./neighbor"

module Bio::Structure
  # Solvent-accessible surface area by the Shrake–Rupley method: each atom's
  # sphere (van der Waals radius + probe) is covered with test points, and
  # the area is the sphere's area times the fraction of points not inside a
  # neighbour's sphere.
  #
  # ```
  # total = Bio::Structure::SASA.compute(model.atoms) # sets Atom#sasa
  # residue.sasa                                      # sum over its atoms
  # Bio::Structure::SASA.compute(atoms, probe: 1.4, points: 960)
  # ```
  #
  # Radii are Bondi-type values by element (`RADII`); an element not listed
  # gets `DEFAULT_RADIUS`, or pass `radii:`. The area of a lone atom is
  # exactly `4π(r + probe)²`. Test points come from a golden-spiral lattice
  # (deterministic), so the error against the analytic area falls as *points*
  # grows; the default 100 points is a fast estimate, ~960 (as in common
  # tools) is typical. Only the atoms given are obstacles: pass the
  # protein atoms (without waters) for a protein-only surface.
  module SASA
    RADII = {
      "H" => 1.20, "D" => 1.20, "C" => 1.70, "N" => 1.55, "O" => 1.52, "S" => 1.80, "P" => 1.80, "SE" => 1.90,
      "F" => 1.47, "CL" => 1.75, "BR" => 1.85, "I" => 1.98, "MG" => 1.73, "ZN" => 1.39, "FE" => 1.40,
      "NA" => 2.27, "K" => 2.75, "CA" => 2.31, "MN" => 1.40, "CU" => 1.40, "CO" => 1.40, "NI" => 1.63,
    }
    DEFAULT_RADIUS = 2.0

    # *n* approximately uniform unit vectors (Fibonacci lattice).
    def self.sphere_points(n : Int32) : Array(Vec3)
      raise ArgumentError.new("Need at least 1 point, got #{n}") if n < 1
      golden = Math::PI * (3.0 - Math.sqrt(5.0))
      Array.new(n) do |i|
        y = 1.0 - 2.0 * (i + 0.5) / n
        r = Math.sqrt({1.0 - y * y, 0.0}.max)
        theta = golden * i
        Vec3.new(Math.cos(theta) * r, y, Math.sin(theta) * r)
      end
    end

    def self.radius(atom : Atom, radii : Hash(String, Float64)? = nil) : Float64
      e = atom.element.upcase
      if radii && (r = radii[e]?)
        r
      else
        RADII[e]? || DEFAULT_RADIUS
      end
    end

    # Computes the area of every atom of *atoms*, stores it in `Atom#sasa`,
    # and returns the total. Raises `ArgumentError` for a negative probe or
    # fewer than one point.
    def self.compute(atoms : Array(Atom), *, probe : Float64 = 1.4, points : Int32 = 100,
                     radii : Hash(String, Float64)? = nil) : Float64
      raise ArgumentError.new("Probe radius must not be negative: #{probe}") if probe < 0
      areas, _ = run(atoms, probe, points, radii, false)
      atoms.each_with_index { |a, i| a.sasa = areas[i] }
      areas.sum
    end

    # The area of each atom of *atoms* in order, as `compute` finds it, without
    # setting `Atom#sasa`. The same arguments are checked.
    def self.areas(atoms : Array(Atom), *, probe : Float64 = 1.4, points : Int32 = 100,
                   radii : Hash(String, Float64)? = nil) : Array(Float64)
      raise ArgumentError.new("Probe radius must not be negative: #{probe}") if probe < 0
      run(atoms, probe, points, radii, false)[0]
    end

    # The accessible surface points (probe-centre locus) of *atoms*, for
    # `ResidueDepth`.
    def self.surface_points(atoms : Array(Atom), *, probe : Float64 = 1.4, points : Int32 = 100,
                            radii : Hash(String, Float64)? = nil) : Array(Vec3)
      _, surf = run(atoms, probe, points, radii, true)
      surf
    end

    private def self.run(atoms : Array(Atom), probe : Float64, n : Int32, radii : Hash(String, Float64)?, collect : Bool) : {Array(Float64), Array(Vec3)}
      unit = sphere_points(n)
      rs = atoms.map { |a| radius(a, radii) + probe }
      max_r = rs.max? || 0.0
      tree = KDTree.new(atoms.map(&.coord))
      surface = [] of Vec3
      areas = Array(Float64).new(atoms.size)
      atoms.each_with_index do |a, i|
        c = a.coord
        ri = rs[i]
        near = [] of Int32
        tree.each_within(c, ri + max_r) do |j|
          next if j == i
          near << j if c.distance(atoms[j].coord) < ri + rs[j]
        end
        accessible = 0
        unit.each do |u|
          p = c + u * ri
          blocked = false
          near.each do |j|
            if p.distance2(atoms[j].coord) < rs[j] * rs[j]
              blocked = true
              break
            end
          end
          unless blocked
            accessible += 1
            surface << p if collect
          end
        end
        areas << 4.0 * Math::PI * ri * ri * accessible / n
      end
      {areas, surface}
    end
  end

  # Half-sphere exposure and contact numbers from CA positions.
  #
  # For residue *i*, the neighbours are the CA atoms of other residues within
  # *radius* (13 Å by default, the common choice). The sphere is split by the
  # plane through CA(i) perpendicular to a side-chain direction `u`: *up* is
  # the half containing `u`, *down* the other; a neighbour exactly on the
  # plane counts as down. `contacts` is up + down.
  #
  # With `Direction::CB` (`.cb`), `u` is the CA→CB vector (CB must exist;
  # glycine and residues without CB use the pseudo-CB). With `.ca`, `u` points
  # away from the bend of the chain at CA(i): the negated sum of the unit
  # vectors from CA(i) to CA(i-1) and CA(i+1); the chain termini have no
  # direction and are skipped (`nil`).
  module Exposure
    record Result, up : Int32, down : Int32 do
      def contacts : Int32
        up + down
      end
    end

    enum Direction
      CA
      CB
    end

    # The result for each residue of *residues* (in order), `nil` where the
    # residue has no CA or no direction.
    def self.half_sphere(residues : Array(Residue), *, radius : Float64 = 13.0, direction : Direction = Direction::CB) : Array(Result?)
      cas = residues.map { |r| r["CA"]?.try(&.coord) }
      present = [] of Int32
      pts = [] of Vec3
      cas.each_with_index do |ca, i|
        next unless ca
        present << i
        pts << ca
      end
      tree = KDTree.new(pts)
      residues.each_with_index.map do |_, i|
        ca = cas[i] || next
        u = direction_for(residues, cas, i, direction) || next
        up = 0
        down = 0
        tree.each_within(ca, radius) do |k|
          j = present[k]
          next if j == i
          if (pts[k] - ca).dot(u) > 0
            up += 1
          else
            down += 1
          end
        end
        Result.new(up, down)
      end.to_a
    end

    private def self.direction_for(residues : Array(Residue), cas : Array(Vec3?), i : Int32, direction : Direction) : Vec3?
      ca = cas[i] || return
      case direction
      in .cb?
        if cb = residues[i]["CB"]?
          (cb.coord - ca).normalize
        else
          pseudo_cb(residues, i)
        end
      in .ca?
        prev = i > 0 ? cas[i - 1] : nil
        nxt = i + 1 < cas.size ? cas[i + 1] : nil
        return unless prev && nxt
        v = (prev - ca).normalize + (nxt - ca).normalize
        return if v.norm < 1e-9
        (-v).normalize
      end
    end

    # The ideal CB direction from N, CA, C (as for a glycine without CB).
    private def self.pseudo_cb(residues : Array(Residue), i : Int32) : Vec3?
      r = residues[i]
      n = r["N"]?.try(&.coord) || return
      ca = r["CA"]?.try(&.coord) || return
      c = r["C"]?.try(&.coord) || return
      b = ca - n
      cc = c - ca
      a = b.cross(cc)
      cb = a * -0.58273431 + b * 0.56802827 - cc * 0.54067466 + ca
      (cb - ca).normalize
    end
  end

  # Residue depth: how far atoms lie below the solvent-accessible surface.
  #
  # The depth of an atom is the distance to the nearest point of the
  # accessible surface (`SASA.surface_points`, probe-centre locus) of *all*
  # given atoms; a residue's depth is the mean over its atoms and its CA depth
  # the CA atom's. A lone atom has depth `r + probe` (its own sphere is the
  # surface). This is not the MSMS molecular-surface depth: values differ by
  # about the probe radius for surface atoms, and the ordering of residues
  # from surface to core is what is comparable.
  module ResidueDepth
    record Result, depth : Float64, ca_depth : Float64? do
    end

    def self.compute(residues : Array(Residue), *, probe : Float64 = 1.4, points : Int32 = 100) : Hash(Residue, Result)
      atoms = residues.flat_map(&.atoms)
      surface = SASA.surface_points(atoms, probe: probe, points: points)
      raise ArgumentError.new("No accessible surface: no atoms") if surface.empty?
      tree = KDTree.new(surface)
      result = {} of Residue => Result
      residues.each do |r|
        next if r.atoms.empty?
        depths = r.atoms.map { |a| tree.nearest(a.coord).not_nil![1] }
        ca = r["CA"]?.try { |a| tree.nearest(a.coord).not_nil![1] }
        result[r] = Result.new(depths.sum / depths.size, ca)
      end
      result
    end
  end
end
