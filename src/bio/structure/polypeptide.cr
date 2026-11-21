require "./entities"
require "./superposition"
require "../sequence"

module Bio::Structure
  # A run of residues joined by peptide bonds, with the backbone angles.
  #
  # ```
  # pp = Bio::Structure::PolypeptideBuilder.new.build(chain).first
  # pp.sequence # => "TTCCPSIVAR…"
  # pp.phi_psi  # => [{nil, psi₁}, {phi₂, psi₂}, …, {phiₙ, nil}] in radians
  # pp.omega    # => ω of each residue with a successor
  # ```
  class Polypeptide
    getter residues : Array(Residue)

    def initialize(@residues : Array(Residue))
    end

    def size : Int32
      @residues.size
    end

    def sequence : String
      String.build { |io| @residues.each { |r| io << r.one_letter } }
    end

    # The residues as a `Bio::Sequence` of protein (`molecule_type` `"AA"`),
    # with *entry_id* as its ID and the polypeptide's residue range in its
    # definition (`"A:1-76"`, chain and first and last residue numbers) when
    # the residues have a chain.
    def to_sequence(entry_id : String? = nil) : Bio::Sequence
      definition = if (first = @residues.first?) && (last = @residues.last?) && (chain = first.parent?)
                     "#{chain.id}:#{first.seq_number}-#{last.seq_number}"
                   end
      Bio::Sequence.new(sequence, entry_id: entry_id, definition: definition, molecule_type: "AA")
    end

    def ca_atoms : Array(Atom)
      @residues.compact_map { |r| r["CA"]? }
    end

    # `{phi, psi}` in radians per residue; `phi` is `nil` for the first
    # residue and `psi` for the last, and either is `nil` where an atom is
    # missing.
    def phi_psi : Array({Float64?, Float64?})
      @residues.each_with_index.map do |r, i|
        prev = i > 0 ? @residues[i - 1] : nil
        nxt = i + 1 < @residues.size ? @residues[i + 1] : nil
        phi = if prev && (c0 = prev["C"]?) && (n = r["N"]?) && (ca = r["CA"]?) && (c = r["C"]?)
                Vec3.dihedral(c0.coord, n.coord, ca.coord, c.coord)
              end
        psi = if nxt && (n = r["N"]?) && (ca = r["CA"]?) && (c = r["C"]?) && (n1 = nxt["N"]?)
                Vec3.dihedral(n.coord, ca.coord, c.coord, n1.coord)
              end
        {phi, psi}
      end.to_a
    end

    # ω (CA–C–N–CA) between each residue and the next, in radians; `nil`
    # where an atom is missing. The last residue has no entry, so the array is
    # one shorter than the polypeptide.
    def omega : Array(Float64?)
      (0...{@residues.size - 1, 0}.max).map do |i|
        r = @residues[i]
        nx = @residues[i + 1]
        if (ca = r["CA"]?) && (c = r["C"]?) && (n = nx["N"]?) && (ca1 = nx["CA"]?)
          Vec3.dihedral(ca.coord, c.coord, n.coord, ca1.coord)
        end
      end
    end

    # The N–CA–C angle (τ) of each residue in radians, `nil` if an atom is
    # missing.
    def tau : Array(Float64?)
      @residues.map do |r|
        if (n = r["N"]?) && (ca = r["CA"]?) && (c = r["C"]?)
          Vec3.angle(n.coord, ca.coord, c.coord)
        end
      end
    end
  end

  # Splits chains (or models, structures, residue lists) into polypeptides by
  # the distance between successive residues.
  #
  # With the default `Mode::CN`, residue *i+1* continues residue *i* when
  # C(i)–N(i+1) is within *radius* (1.8 Å, longer than a peptide bond of
  # about 1.33 Å and shorter than any other contact). With `Mode::CaCa` it is
  # CA(i)–CA(i+1) within *radius* (4.3 Å by default; `radius` must then be
  # given only if different: the default is chosen by the mode). Only
  # amino-acid residues are used (the standard ones and `MSE`, `SEC`, `PYL`,
  # `UNK`); waters and other heterogens break a run. A run needs at least
  # *min_length* residues (default 2). A disordered residue is used at its
  # selected residue type. Residues missing the backbone atom a mode needs
  # end a run.
  class PolypeptideBuilder
    enum Mode
      CN
      CaCa
    end

    getter mode : Mode
    getter radius : Float64
    getter min_length : Int32

    def initialize(@mode : Mode = Mode::CN, radius : Float64? = nil, @min_length : Int32 = 2)
      @radius = radius || (@mode.cn? ? 1.8 : 4.3)
    end

    def build(chain : Chain) : Array(Polypeptide)
      build(chain.residues)
    end

    def build(model : Model) : Array(Polypeptide)
      model.chains.flat_map { |c| build(c) }
    end

    def build(structure : Structure) : Array(Polypeptide)
      structure.models.first?.try { |m| build(m) } || [] of Polypeptide
    end

    def build(residues : Array(Residue)) : Array(Polypeptide)
      runs = [] of Polypeptide
      current = [] of Residue
      flush = -> {
        runs << Polypeptide.new(current) if current.size >= @min_length
        current = [] of Residue
      }
      residues.each do |r|
        if !r.amino_acid? || r.water?
          flush.call
          next
        end
        if (last = current.last?) && !joined?(last, r)
          flush.call
        end
        current << r
      end
      flush.call
      runs
    end

    private def joined?(a : Residue, b : Residue) : Bool
      case @mode
      in .cn?
        c = a["C"]?
        n = b["N"]?
        !!(c && n && c.coord.distance(n.coord) <= @radius)
      in .ca_ca?
        x = a["CA"]?
        y = b["CA"]?
        !!(x && y && x.coord.distance(y.coord) <= @radius)
      end
    end
  end

  # The side-chain torsions χ1–χ5 of a residue, from the IUPAC atom
  # definitions.
  module Chi
    DEFS = {
      "ARG" => [%w[N CA CB CG], %w[CA CB CG CD], %w[CB CG CD NE], %w[CG CD NE CZ], %w[CD NE CZ NH1]],
      "ASN" => [%w[N CA CB CG], %w[CA CB CG OD1]],
      "ASP" => [%w[N CA CB CG], %w[CA CB CG OD1]],
      "CYS" => [%w[N CA CB SG]],
      "GLN" => [%w[N CA CB CG], %w[CA CB CG CD], %w[CB CG CD OE1]],
      "GLU" => [%w[N CA CB CG], %w[CA CB CG CD], %w[CB CG CD OE1]],
      "HIS" => [%w[N CA CB CG], %w[CA CB CG ND1]],
      "ILE" => [%w[N CA CB CG1], %w[CA CB CG1 CD1]],
      "LEU" => [%w[N CA CB CG], %w[CA CB CG CD1]],
      "LYS" => [%w[N CA CB CG], %w[CA CB CG CD], %w[CB CG CD CE], %w[CG CD CE NZ]],
      "MET" => [%w[N CA CB CG], %w[CA CB CG SD], %w[CB CG SD CE]],
      "PHE" => [%w[N CA CB CG], %w[CA CB CG CD1]],
      "PRO" => [%w[N CA CB CG], %w[CA CB CG CD]],
      "SER" => [%w[N CA CB OG]],
      "THR" => [%w[N CA CB OG1]],
      "TRP" => [%w[N CA CB CG], %w[CA CB CG CD1]],
      "TYR" => [%w[N CA CB CG], %w[CA CB CG CD1]],
      "VAL" => [%w[N CA CB CG1]],
    }

    # The χ angles of *residue* in radians, one per defined torsion (`nil`
    # where an atom is missing); empty for glycine, alanine, and non-standard
    # residues.
    def self.angles(residue : Residue) : Array(Float64?)
      (DEFS[residue.resname]? || [] of Array(String)).map do |names|
        atoms = names.map { |n| residue[n]? }
        next if atoms.any?(Nil)
        a, b, c, d = atoms.map(&.not_nil!.coord)
        Vec3.dihedral(a, b, c, d)
      end
    end
  end

  # Internal coordinates (a Z-matrix) of a list of atoms and the way back to
  # Cartesian coordinates.
  #
  # ```
  # ic = Bio::Structure::InternalCoordinates.from_atoms(chain.atoms)
  # ic.entries[5].distance # bond length from its first reference atom
  # ic.to_cartesian        # => the original coordinates, rebuilt
  # ```
  #
  # Each atom after the third is placed by a distance to a reference atom `a`,
  # an angle at `a` to `b`, and a dihedral about `a`–`b` to `c`, where
  # `a`, `b`, `c` are earlier atoms chosen as the nearest bonded neighbours
  # (each the nearest earlier atom to the previous reference, skipping choices
  # that make the angle or dihedral degenerate). The first three atoms carry
  # their absolute positions, so `#to_cartesian` reproduces the input
  # within floating-point error (tested to 1e-6 Å). An atom is placed from
  # references only when it has the earlier atoms to name; an atom that
  # cannot be placed non-degenerately (a lone fragment far from earlier
  # atoms still uses the nearest ones, however far) is stored with the best
  # available references, so the rebuild stays exact.
  class InternalCoordinates
    record Entry, a : Int32, b : Int32, c : Int32, distance : Float64, angle : Float64, dihedral : Float64

    getter entries : Array(Entry)
    getter anchors : Array(Vec3)

    def initialize(@anchors : Array(Vec3), @entries : Array(Entry))
    end

    def size : Int32
      @anchors.size + @entries.size
    end

    # The Z-matrix of *atoms* (at least 1). Entry *k* describes atom `k + 3`.
    def self.from_atoms(atoms : Array(Atom)) : InternalCoordinates
      from_points(atoms.map(&.coord))
    end

    def self.from_points(points : Array(Vec3)) : InternalCoordinates
      raise ArgumentError.new("Need at least one point") if points.empty?
      anchors = points.first(3)
      entries = [] of Entry
      (3...points.size).each do |i|
        p = points[i]
        a, b, c = references(points, i)
        bc, m, n = frame(points[c], points[b], points[a])
        d = p - points[a]
        r = d.norm
        angle = r == 0.0 ? 0.0 : Math.acos((-d.dot(bc) / r).clamp(-1.0, 1.0))
        entries << Entry.new(a, b, c, r, angle, Math.atan2(d.dot(n), d.dot(m)))
      end
      new(anchors, entries)
    end

    # Three earlier atoms: *a* among the nearest to atom *i*, *b* the nearest
    # to *a*, *c* the nearest to *b*, each chosen so the angle and dihedral are
    # defined (non-collinear). If every earlier atom is collinear with *a* and
    # *b*, the last tried choice is used and the side of the line is fixed by
    # the arbitrary frame of `frame`.
    private def self.references(points : Array(Vec3), i : Int32) : {Int32, Int32, Int32}
      p = points[i]
      by_distance = ->(from : Vec3, exclude : Array(Int32)) {
        (0...i).reject { |k| exclude.includes?(k) }.sort_by! { |k| points[k].distance2(from) }
      }
      fallback = nil
      by_distance.call(p, [] of Int32).first(4).each do |a|
        by_distance.call(points[a], [a]).first(4).each do |b|
          next unless straight?(p, points[a], points[b])
          by_distance.call(points[b], [a, b]).each do |c|
            return {a, b, c} if straight?(points[a], points[b], points[c])
          end
          fallback ||= {a, b, (0...i).find { |k| k != a && k != b } || b}
        end
      end
      fallback || begin
        a = by_distance.call(p, [] of Int32).first
        b = (0...i).find { |k| k != a } || a
        {a, b, b}
      end
    end

    # false when *x*–*y*–*z* is (nearly) collinear.
    private def self.straight?(x : Vec3, y : Vec3, z : Vec3) : Bool
      u = x - y
      v = z - y
      return false if u.norm < 1e-9 || v.norm < 1e-9
      u.cross(v).norm / (u.norm * v.norm) > 0.02
    end

    # The orthonormal frame `{bc, m, n}` at *a* defined by three earlier
    # atoms: `bc` from *b* to *a*, `n` normal to the plane of *c*, *b*, *a*,
    # and `m = n × bc`. When the three are collinear `n` is an arbitrary,
    # deterministic perpendicular.
    # :nodoc:
    def self.frame(c : Vec3, b : Vec3, a : Vec3) : {Vec3, Vec3, Vec3}
      axis = a - b
      axis = Vec3.new(1, 0, 0) if axis.norm < 1e-12
      bc = axis.normalize
      n = (b - c).cross(bc)
      if n.norm < 1e-9
        pick = bc.x.abs <= bc.y.abs && bc.x.abs <= bc.z.abs ? Vec3.new(1, 0, 0) : (bc.y.abs <= bc.z.abs ? Vec3.new(0, 1, 0) : Vec3.new(0, 0, 1))
        n = bc.cross(pick)
      end
      n = n.normalize
      {bc, n.cross(bc), n}
    end

    # The coordinates rebuilt from the internal coordinates. Raises
    # `ArgumentError` when an atom's reference list is not earlier than it.
    def to_cartesian : Array(Vec3)
      pts = @anchors.dup
      @entries.each_with_index do |e, k|
        i = k + 3
        raise ArgumentError.new("Entry #{k} refers to a later atom") unless e.a < i && e.b < i && e.c < i
        bc, m, n = InternalCoordinates.frame(pts[e.c], pts[e.b], pts[e.a])
        pts << pts[e.a] + bc * (-e.distance * Math.cos(e.angle)) + m * (e.distance * Math.sin(e.angle) * Math.cos(e.dihedral)) +
               n * (e.distance * Math.sin(e.angle) * Math.sin(e.dihedral))
      end
      pts
    end
  end
end
