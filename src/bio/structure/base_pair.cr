require "./entities"
require "./linalg"

module Bio::Structure
  # Base-pair and base-step geometry of nucleic acids.
  #
  # ```
  # pairs = Bio::Structure::BasePairs.find(model)
  # pairs.first.parameters.propeller # degrees
  # pairs.first.parameters.stretch   # Å
  # steps = Bio::Structure::BasePairs.steps(pairs)
  # steps.first.parameters.twist # degrees
  # ```
  #
  # ## Frames
  #
  # Each base gets a right-handed frame computed from its ring atoms
  # (`N1 C2 N3 C4 C5 C6`, the six-membered ring of purines and pyrimidines),
  # with no reference to the sugar or a standard base geometry:
  #
  # - the **origin** is the ring centroid moved by `FRAME_OFFSET` Å towards
  #   the partner base along `y` (see *Conventions*);
  # - **y** is the in-plane direction across the ring from the Watson–Crick
  #   edge atom through the centroid, `N1→C4` in purines and `N3→C6` in
  #   pyrimidines: the line along which the edge hydrogen bonds of a pair run,
  #   so the long axis of the pair;
  # - **x** is the in-plane direction perpendicular to `y` towards `C5`,
  #   which is the major-groove side of both kinds of base;
  # - **z = x × y** is the plane normal, in the sense that strand 5′→3′ rises
  #   along it in a right-handed duplex.
  #
  # The second base of a pair is *flipped* (its `y` and `z` reversed, `x`
  # kept), as in the Olson et al. reference (*J. Mol. Biol.* 313, 229, 2001),
  # so that both frames of an ideal Watson–Crick pair coincide.
  #
  # The frame of a *pair*, from which steps are measured, is not the mid-frame
  # of these two: its `y` lies along the line from `C6` of the pyrimidine to
  # `C8` of the purine and its origin is the midpoint of the two atoms (see
  # `pair_frame`). In the Dickerson dodecamer the ring axes are tilted about
  # ±10° from that line, with the sign depending on which strand holds the
  # purine, which would otherwise make the twist alternate by ±20° between
  # `G·C` and `C·G` pairs; with the `C8`–`C6` line the twist agrees with the
  # one from the C1′–C1′ vectors to within 3° (`base_pair_spec.cr`).
  #
  # ## Parameters
  #
  # `parameters(frame_1, frame_2)` is the rigid-body motion from frame 1 to
  # frame 2 (`Pair#parameters` takes it from the flipped second base to the
  # first, which is what makes the propeller of B-DNA negative as other
  # programs report it; a step goes from its first pair to its second),
  # expressed in the *mid-frame*: its origin is the midpoint of the
  # two origins and its axes are those of frame 1 rotated half way to frame
  # 2 about the rotation axis. The three translations are the origin
  # difference along the mid-frame `x`, `y`, `z` (Å); the three rotations are
  # the components of the rotation vector (angle × axis) along the mid-frame
  # `x`, `y`, `z`, in degrees, with positive meaning right-handed rotation.
  #
  # | Pair | Step | axis |
  # | --- | --- | --- |
  # | shear | shift | x (translation) |
  # | stretch | slide | y |
  # | stagger | rise | z |
  # | buckle | tilt | x (rotation) |
  # | propeller | roll | y |
  # | opening | twist | z |
  #
  # ## Conventions and differences from other programs
  #
  # - Frames come from the ring atoms, not from a fit to idealised bases, so
  #   the origin offset `FRAME_OFFSET` (2.85 Å, half the typical distance
  #   between the ring centroids of a Watson–Crick pair) is a convention. It
  #   changes only `stretch`, by a constant for a given offset (and not
  #   `shear`, `stagger`, or any angle). The ring axes of the two bases also
  #   differ in direction by a few degrees in real pairs for reasons that a
  #   fit to standard bases would absorb, so `opening` (and `shear`) carry
  #   that offset. **None of the six base-pair parameters, and none of the
  #   step parameters, is expected to equal 3DNA's or Curves+'s** values;
  #   expect `stretch` to differ by a few tenths of an Å and the angles by up
  #   to about 10° (opening is the most affected). Checked qualitatively
  #   against B-DNA and quantitatively only for the twist and rise of
  #   steps: see the specs.
  # - The signs follow the pair parameters going from the flipped second
  #   base to the first, chosen so that B-DNA has a negative propeller as other
  #   programs report; the sign of buckle, opening, shear and stagger could not
  #   be checked against another program here and may be the opposite of
  #   theirs.
  # - The rotation parameters are the rotation vector, which agrees to first
  #   order with the Euler-angle decomposition of 3DNA (Olson 2001) and
  #   differs when two angles are both large. For a rotation about a single
  #   axis the two are equal.
  # - A pair is detected by hydrogen-bond distances between heavy atoms alone;
  #   hydrogen positions are not used.
  #
  # Units: Å and degrees. Residues that are not a recognised base, or lack a
  # ring atom, have no frame and are skipped (`frame` returns `nil`).
  module BasePairs
    FRAME_OFFSET = 2.85
    RING         = %w[N1 C2 N3 C4 C5 C6]

    PURINES     = %w[A G I DA DG DI]
    PYRIMIDINES = %w[C U T DC DT DU]

    # A right-handed frame: origin (Å) and axes as the columns of `rotation`.
    struct Frame
      getter origin : Vec3
      getter rotation : Mat3

      def initialize(@origin : Vec3, @rotation : Mat3)
      end

      def x : Vec3
        @rotation.col(0)
      end

      def y : Vec3
        @rotation.col(1)
      end

      def z : Vec3
        @rotation.col(2)
      end

      # This frame turned over for the second strand: `y` and `z` reversed.
      def flipped : Frame
        Frame.new(@origin, Mat3.from_columns(x, -y, -z))
      end
    end

    # Six rigid-body parameters: translations in Å and rotations in degrees.
    record Parameters, x : Float64, y : Float64, z : Float64, rot_x : Float64, rot_y : Float64, rot_z : Float64 do
      def shear : Float64
        x
      end

      def stretch : Float64
        y
      end

      def stagger : Float64
        z
      end

      def buckle : Float64
        rot_x
      end

      def propeller : Float64
        rot_y
      end

      def opening : Float64
        rot_z
      end

      def shift : Float64
        x
      end

      def slide : Float64
        y
      end

      def rise : Float64
        z
      end

      def tilt : Float64
        rot_x
      end

      def roll : Float64
        rot_y
      end

      def twist : Float64
        rot_z
      end
    end

    enum Kind
      WatsonCrick
      Wobble
    end

    # Hydrogen bond between two heavy atoms: names (first base, second base)
    # and distance in Å.
    record HBond, atom_1 : String, atom_2 : String, distance : Float64

    class Pair
      getter residue_1 : Residue
      getter residue_2 : Residue
      getter kind : Kind
      getter hbonds : Array(HBond)
      # The frame of each base, the second already flipped.
      getter frame_1 : Frame
      getter frame_2 : Frame
      # The six base-pair parameters (see the module notes).
      getter parameters : Parameters
      # The frame of the pair, which a step is measured from.
      getter frame : Frame

      def initialize(@residue_1 : Residue, @residue_2 : Residue, @kind : Kind, @hbonds : Array(HBond), @frame_1 : Frame, @frame_2 : Frame)
        @parameters = BasePairs.parameters(@frame_2, @frame_1)
        @frame = BasePairs.pair_frame(@residue_1, @residue_2, @frame_1, @frame_2)
      end

      def to_s(io : IO) : Nil
        io << @residue_1.resname << @residue_1.seq_number << '-' << @residue_2.resname << @residue_2.seq_number
      end
    end

    # The step between two successive pairs: the pair on 5′→3′ of strand 1
    # and the next, and their parameters.
    record Step, pair_1 : Pair, pair_2 : Pair, parameters : Parameters

    # The frame of *residue*, or `nil` when it is not one of A, G, I, C, U, T
    # (or their `D` forms) or lacks a ring atom. The origin is the ring
    # centroid, not yet offset towards a partner (the offset depends on the
    # other base: see `Pair`).
    def self.base_frame(residue : Residue) : Frame?
      return unless PURINES.includes?(residue.resname) || PYRIMIDINES.includes?(residue.resname)
      pts = RING.map { |n| residue[n]?.try(&.coord) || return }
      c = pts.reduce(Vec3::ZERO) { |s, p| s + p } / 6.0
      n = Vec3::ZERO
      6.times { |i| n += (pts[i] - c).cross(pts[(i + 1) % 6] - c) }
      return if n.norm2 < 1e-12
      n = n.normalize
      purine = PURINES.includes?(residue.resname)
      far, near = purine ? {pts[0], pts[3]} : {pts[2], pts[5]}
      long = near - far
      long -= n * long.dot(n)
      return if long.norm2 < 1e-12
      y = long.normalize
      side = (pts[4] - c)
      side = side - y * side.dot(y) - n * side.dot(n)
      return if side.norm2 < 1e-12
      x = side.normalize
      Frame.new(c, Mat3.from_columns(x, y, x.cross(y)))
    end

    # The pair frames of *res_1* and *res_2*, flipped and offset, or `nil`.
    private def self.pair_frames(res_1 : Residue, res_2 : Residue, offset : Float64) : {Frame, Frame}?
      f1 = base_frame(res_1) || return
      f2 = base_frame(res_2) || return
      f1 = Frame.new(f1.origin - f1.y * offset, f1.rotation)
      f2f = f2.flipped
      f2f = Frame.new(f2.origin + f2f.y * offset, f2f.rotation)
      {f1, f2f}
    end

    # The rotation vector (angle × unit axis) of *r*, in radians. The angle is
    # `atan2(sin, cos)` from the antisymmetric and symmetric parts, which stays
    # accurate near 0 and near a half turn (where `acos` of the trace loses
    # half its digits); only for an exact half turn is the axis taken from the
    # symmetric part, with its sign fixed by the off-diagonal terms.
    def self.rotation_vector(r : Mat3) : Vec3
      anti = Vec3.new(r[2, 1] - r[1, 2], r[0, 2] - r[2, 0], r[1, 0] - r[0, 1]) * 0.5
      sin = anti.norm
      cos = (r.trace - 1.0) / 2.0
      angle = Math.atan2(sin, cos)
      return Vec3::ZERO if angle < 1e-14
      return anti * (angle / sin) if sin > 1e-9
      # a half turn: R = 2 a aᵀ - I
      a = Vec3.new(Math.sqrt({(r[0, 0] + 1) / 2, 0.0}.max), Math.sqrt({(r[1, 1] + 1) / 2, 0.0}.max), Math.sqrt({(r[2, 2] + 1) / 2, 0.0}.max))
      k = a.x >= a.y && a.x >= a.z ? 0 : (a.y >= a.z ? 1 : 2)
      # fix the signs relative to the largest component
      sx = k == 0 ? 1.0 : (r[0, k] + r[k, 0] < 0 ? -1.0 : 1.0)
      sy = k == 1 ? 1.0 : (r[1, k] + r[k, 1] < 0 ? -1.0 : 1.0)
      sz = k == 2 ? 1.0 : (r[2, k] + r[k, 2] < 0 ? -1.0 : 1.0)
      Vec3.new(a.x * sx, a.y * sy, a.z * sz).normalize * angle
    end

    # The frame half way between *a* and *b*: origin at the midpoint, axes
    # of *a* rotated half the rotation from *a* to *b*.
    def self.mid_frame(a : Frame, b : Frame) : Frame
      rel = a.rotation.transpose * b.rotation
      v = rotation_vector(rel)
      half = v.norm2 < 1e-24 ? Mat3.identity : Mat3.rotation(v, v.norm / 2.0)
      Frame.new((a.origin + b.origin) / 2.0, a.rotation * half)
    end

    # The frame of a pair: the mid-frame of the two base frames, turned about
    # its `z` so that `y` lies along the line joining `C8` of the purine (`C6`
    # of the pyrimidine) of strand 1 to the same atom of strand 2, pointing to
    # strand 1, as in the Olson et al. definition. That line makes the
    # yaw of the frame the same for `G·C` and `C·G`; the ring axes alone are
    # tilted by about 10° one way or the other depending on which strand holds
    # the purine. The origin is the midpoint of the same two atoms. A pair
    # lacking `C8` or `C6` keeps the mid-frame.
    def self.pair_frame(res_1 : Residue, res_2 : Residue, f1 : Frame, f2 : Frame) : Frame
      mid = mid_frame(f1, f2)
      a = anchor(res_1) || return mid
      b = anchor(res_2) || return mid
      z = mid.z
      v = a - b
      v -= z * v.dot(z)
      return mid if v.norm2 < 1e-12
      y = v.normalize
      Frame.new((a + b) / 2.0, Mat3.from_columns(y.cross(z), y, z))
    end

    private def self.anchor(r : Residue) : Vec3?
      r[PURINES.includes?(r.resname) ? "C8" : "C6"]?.try(&.coord)
    end

    # The parameters of the motion from *a* to *b* (see the module notes).
    def self.parameters(a : Frame, b : Frame) : Parameters
      mid = mid_frame(a, b)
      d = mid.rotation.transpose * (b.origin - a.origin)
      v = rotation_vector(a.rotation.transpose * b.rotation) * (180.0 / Math::PI)
      Parameters.new(d.x, d.y, d.z, v.x, v.y, v.z)
    end

    # Heavy-atom hydrogen bonds that define each pairing; `{atom_1, atom_2}`
    # are on the first and second residue's base.
    PATTERNS = {
      # Watson–Crick, by (purine name, pyrimidine name) after removing a leading `D`.
      {"G", "C"} => {Kind::WatsonCrick, [{"N1", "N3"}, {"N2", "O2"}, {"O6", "N4"}], 3},
      {"A", "U"} => {Kind::WatsonCrick, [{"N1", "N3"}, {"N6", "O4"}], 2},
      {"A", "T"} => {Kind::WatsonCrick, [{"N1", "N3"}, {"N6", "O4"}], 2},
      {"G", "U"} => {Kind::Wobble, [{"N1", "O2"}, {"O6", "N3"}], 2},
      {"G", "T"} => {Kind::Wobble, [{"N1", "O2"}, {"O6", "N3"}], 2},
    }

    MIN_HBOND_DISTANCE = 2.4

    # Tests whether *a* and *b* form a Watson–Crick or G·U/G·T wobble pair:
    # for the required pattern, at least `min` of the listed heavy-atom
    # pairs (all three for G–C unless *relaxed*, two otherwise) within
    # *max_distance* Å (and not below 2.4 Å), and the planes within *max_angle*
    # degrees of parallel. Returns `nil` for anything else, including a pair
    # with a missing atom or frame. The base order in the result follows the
    # arguments for `A·U`, `G·C`, and so on in either order.
    def self.pair?(a : Residue, b : Residue, *, max_distance : Float64 = 3.5, max_angle : Float64 = 45.0,
                   relaxed : Bool = false, offset : Float64 = FRAME_OFFSET) : Pair?
      na = letter(a.resname) || return
      nb = letter(b.resname) || return
      pattern = PATTERNS[{na, nb}]?
      swapped = false
      if pattern.nil?
        pattern = PATTERNS[{nb, na}]? || return
        swapped = true
      end
      kind, bonds, required = pattern
      required -= 1 if relaxed && required == 3
      found = [] of HBond
      bonds.each do |(n1, n2)|
        pa, pb = swapped ? {b, a} : {a, b} # pa has the first (purine) name
        x = pa[n1]? || next
        y = pb[n2]? || next
        d = x.coord.distance(y.coord)
        found << (swapped ? HBond.new(n2, n1, d) : HBond.new(n1, n2, d)) if MIN_HBOND_DISTANCE <= d <= max_distance
      end
      return if found.size < required
      frames = pair_frames(a, b, offset) || return
      angle = Math.acos(frames[0].z.dot(frames[1].z).clamp(-1.0, 1.0)) * 180.0 / Math::PI
      return if angle > max_angle
      Pair.new(a, b, kind, found, frames[0], frames[1])
    end

    private def self.letter(name : String) : String?
      return unless PURINES.includes?(name) || PYRIMIDINES.includes?(name)
      name.size == 2 && name[0] == 'D' ? name[1].to_s : name
    end

    # Every Watson–Crick and wobble pair among the nucleotides of *model*,
    # each residue in at most one pair (the pair with the most hydrogen
    # bonds, then the shortest summed distance, wins). Ordered by the first
    # residue's position in the model. Residues are first compared by ring
    # centroid distance (under 9 Å), then by `pair?`. Cost is quadratic in
    # the number of nucleotides.
    def self.find(model : Model, **options) : Array(Pair)
      bases = model.residues.select { |r| letter(r.resname) && !r.hetero? }
      cents = bases.map { |r| base_frame(r).try(&.origin) }
      candidates = [] of {Int32, Int32, Pair}
      bases.each_with_index do |a, i|
        ca = cents[i] || next
        ((i + 1)...bases.size).each do |j|
          cb = cents[j] || next
          next if ca.distance(cb) > 9.0
          if p = pair?(a, bases[j], **options)
            candidates << {i, j, p}
          end
        end
      end
      candidates.sort_by! { |(i, j, p)| {-p.hbonds.size, p.hbonds.sum(&.distance), i, j} }
      used = Set(Int32).new
      chosen = [] of {Int32, Int32, Pair}
      candidates.each do |c|
        next if used.includes?(c[0]) || used.includes?(c[1])
        used << c[0]
        used << c[1]
        chosen << c
      end
      chosen.sort_by! { |c| {c[0], c[1]} }
      chosen.map { |c| c[2] }
    end

    # The steps between consecutive pairs. Pairs are consecutive when the first
    # residue of the second pair directly follows the first residue of the
    # first pair in its chain, and the second residue of the second pair
    # directly precedes the second residue of the first (an antiparallel
    # duplex), with residue numbers differing by one. Order by position in the model.
    def self.steps(pairs : Array(Pair)) : Array(Step)
      result = [] of Step
      pairs.each do |p|
        q = pairs.find do |c|
          c.residue_1.parent.same?(p.residue_1.parent) && c.residue_2.parent.same?(p.residue_2.parent) &&
            follows?(p.residue_1, c.residue_1) && follows?(c.residue_2, p.residue_2)
        end
        next unless q
        result << Step.new(p, q, parameters(p.frame, q.frame))
      end
      result
    end

    private def self.follows?(first : Residue, second : Residue) : Bool
      return false unless second.seq_number == first.seq_number + 1
      list = first.parent.residues
      i = list.index(&.same?(first)) || return false
      !!(list[i + 1]?.try(&.same?(second)))
    end
  end
end
