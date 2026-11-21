require "./linalg"
require "./entities"

module Bio::Structure
  # A crystallographic symmetry operation in fractional coordinates:
  # `x' = R · x + t`.
  #
  # Operations are written in the usual "xyz" notation (`-x+1/2,y+1/2,-z`),
  # parsed by `SymmetryOperation.parse`, and printed by `to_s`.
  struct SymmetryOperation
    getter rotation : Mat3
    getter translation : Vec3

    def initialize(@rotation : Mat3, @translation : Vec3 = Vec3::ZERO)
    end

    def self.identity : SymmetryOperation
      new(Mat3.identity)
    end

    # Parses `x,y,z`-style text: three comma-separated rows, each a sum of
    # signed terms such as `x`, `-y`, `2x`, `1/2`, `0.25`, `z+1/3`. Case and
    # blanks are ignored. Raises `ArgumentError` for anything else (not three
    # rows, an unknown letter, an empty row, a zero denominator).
    def self.parse(text : String) : SymmetryOperation
      rows = text.strip.split(',')
      raise ArgumentError.new("A symmetry operation needs three comma-separated rows: #{text.inspect}") unless rows.size == 3
      m = Array(Float64).new(9, 0.0)
      t = Array(Float64).new(3, 0.0)
      rows.each_with_index do |row, i|
        coef, const = parse_row(row, text)
        3.times { |j| m[i * 3 + j] = coef[j] }
        t[i] = const
      end
      new(Mat3.new(m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8]), Vec3.new(t[0], t[1], t[2]))
    end

    private def self.parse_row(row : String, whole : String) : {StaticArray(Float64, 3), Float64}
      s = row.downcase.delete(' ')
      raise ArgumentError.new("Empty row in symmetry operation #{whole.inspect}") if s.empty?
      coef = StaticArray(Float64, 3).new(0.0)
      const = 0.0
      sign = 1.0
      pos = 0
      seen = false
      signed = false # a sign was read and no term has followed it yet
      while pos < s.size
        c = s[pos]
        case c
        when '+', '-'
          raise ArgumentError.new("Two signs in a row in symmetry operation #{whole.inspect}") if signed
          sign = c == '+' ? 1.0 : -1.0
          signed = true
          pos += 1
        when 'x', 'y', 'z'
          coef[c - 'x'] += sign
          sign = 1.0
          signed = false
          seen = true
          pos += 1
        when '0'..'9', '.'
          start = pos
          while pos < s.size && (s[pos].ascii_number? || s[pos] == '.')
            pos += 1
          end
          value = s[start...pos].to_f? || raise ArgumentError.new("Bad number #{s[start...pos].inspect} in #{whole.inspect}")
          if pos < s.size && s[pos] == '/'
            pos += 1
            start = pos
            while pos < s.size && (s[pos].ascii_number? || s[pos] == '.')
              pos += 1
            end
            den = s[start...pos].to_f? || raise ArgumentError.new("Bad denominator in #{whole.inspect}")
            raise ArgumentError.new("Zero denominator in #{whole.inspect}") if den == 0.0
            value /= den
          end
          if pos < s.size && {'x', 'y', 'z'}.includes?(s[pos])
            coef[s[pos] - 'x'] += sign * value
            pos += 1
          else
            const += sign * value
          end
          sign = 1.0
          signed = false
          seen = true
        else
          raise ArgumentError.new("Unexpected #{c.inspect} in symmetry operation #{whole.inspect}")
        end
      end
      raise ArgumentError.new("Empty row in symmetry operation #{whole.inspect}") unless seen
      raise ArgumentError.new("Dangling sign in symmetry operation #{whole.inspect}") if signed
      {coef, const}
    end

    # Applies the operation to a fractional position.
    def apply(fractional : Vec3) : Vec3
      @rotation * fractional + @translation
    end

    # The operation that applies *other* first, then this one.
    def compose(other : SymmetryOperation) : SymmetryOperation
      SymmetryOperation.new(@rotation * other.rotation, @rotation * other.translation + @translation)
    end

    # The inverse operation; raises `ArgumentError` for a singular rotation.
    def inverse : SymmetryOperation
      d = @rotation.det
      raise ArgumentError.new("Singular rotation, no inverse") if d.abs < 1e-12
      m = @rotation
      adj = Mat3.new(
        m[1, 1] * m[2, 2] - m[1, 2] * m[2, 1], m[0, 2] * m[2, 1] - m[0, 1] * m[2, 2], m[0, 1] * m[1, 2] - m[0, 2] * m[1, 1],
        m[1, 2] * m[2, 0] - m[1, 0] * m[2, 2], m[0, 0] * m[2, 2] - m[0, 2] * m[2, 0], m[0, 2] * m[1, 0] - m[0, 0] * m[1, 2],
        m[1, 0] * m[2, 1] - m[1, 1] * m[2, 0], m[0, 1] * m[2, 0] - m[0, 0] * m[2, 1], m[0, 0] * m[1, 1] - m[0, 1] * m[1, 0]) * (1.0 / d)
      SymmetryOperation.new(adj, -(adj * @translation))
    end

    # A copy with the integer lattice translation *shift* added.
    def translated(shift : Vec3) : SymmetryOperation
      SymmetryOperation.new(@rotation, @translation + shift)
    end

    # The determinant of the rotation part: `1` proper, `-1` improper.
    def determinant : Int32
      @rotation.det.round.to_i
    end

    def identity?(tol : Float64 = 1e-6) : Bool
      close?(SymmetryOperation.identity, tol)
    end

    # Equal rotation and translation within *tol*.
    def close?(other : SymmetryOperation, tol : Float64 = 1e-6) : Bool
      @rotation.max_diff(other.rotation) <= tol && @translation.close?(other.translation, tol)
    end

    # Equal rotation and a translation equal up to whole lattice vectors.
    def equivalent?(other : SymmetryOperation, tol : Float64 = 1e-6) : Bool
      return false unless @rotation.max_diff(other.rotation) <= tol
      d = @translation - other.translation
      {d.x, d.y, d.z}.all? { |v| (v - v.round).abs <= tol }
    end

    # Whether the rotation is made of small integers, as a crystallographic
    # point operation must be in a lattice basis.
    def crystallographic? : Bool
      9.times.all? do |k|
        v = @rotation.m[k]
        (v - v.round).abs < 1e-9 && v.abs <= 1.0 + 1e-9
      end
    end

    # The multiplicative order of the rotation part with translations taken
    # modulo the lattice (1 for the identity, 2 for a two-fold axis or
    # mirror, ...), or `nil` if it is not found within 12 steps.
    def order : Int32?
      p = self
      1.upto(12) do |n|
        t = p.translation
        return n if p.rotation.max_diff(Mat3.identity) < 1e-9 && {t.x, t.y, t.z}.all? { |c| (c - c.round).abs < 1e-9 }
        p = compose(p)
      end
      nil
    end

    # The operation on Cartesian coordinates for a cell: `M R M⁻¹` and
    # `M t`, with *M* the orthogonalization matrix (`Cell#orthogonalization`).
    def to_transform(cell : Cell) : Transform
      m = cell.orthogonalization
      mi = cell.fractionalization
      Transform.new(m * @rotation * mi, m * @translation)
    end

    # The `x,y,z` notation, translations as fractions with denominators up
    # to 12 where exact, decimals otherwise.
    def to_s(io : IO) : Nil
      3.times do |i|
        io << ',' if i > 0
        first = true
        3.times do |j|
          c = @rotation[i, j]
          next if c.abs < 1e-9
          io << (c < 0 ? '-' : (first ? "" : "+"))
          io << ((c.abs - 1.0).abs < 1e-9 ? "" : fmt_number(c.abs))
          io << "xyz"[j]
          first = false
        end
        t = @translation[i]
        if t.abs > 1e-9 || first
          io << (t < 0 ? '-' : (first ? "" : "+"))
          io << fraction(t.abs)
        end
      end
    end

    private def fmt_number(v : Float64) : String
      v == v.round ? v.to_i.to_s : v.to_s
    end

    private def fraction(v : Float64) : String
      {1, 2, 3, 4, 6, 8, 12}.each do |d|
        n = v * d
        if (n - n.round).abs < 1e-6
          return d == 1 ? n.round.to_i.to_s : "#{n.round.to_i}/#{d}"
        end
      end
      v.to_s
    end

    def inspect(io : IO) : Nil
      io << "#<SymmetryOperation " << self << '>'
    end
  end

  enum CrystalSystem
    Triclinic
    Monoclinic
    Orthorhombic
    Tetragonal
    Trigonal
    Hexagonal
    Cubic

    # The system of space-group number *n* (1..230); raises `ArgumentError`
    # outside that range.
    def self.of_space_group(n : Int32) : CrystalSystem
      case n
      when 1..2     then Triclinic
      when 3..15    then Monoclinic
      when 16..74   then Orthorhombic
      when 75..142  then Tetragonal
      when 143..167 then Trigonal
      when 168..194 then Hexagonal
      when 195..230 then Cubic
      else
        raise ArgumentError.new("Space group number out of range 1..230: #{n}")
      end
    end
  end

  # The fourteen Bravais lattices (Pearson symbols).
  enum Bravais
    AP
    MP
    MC
    OP
    OC
    OI
    OF
    TP
    TI
    HP
    HR
    CP
    CI
    CF

    # The lattice for a crystal system and a centering letter (`P`, `A`,
    # `B`, `C`, `I`, `F`, `R`). Single-face centerings `A`, `B`, `C` are one
    # lattice type; `R` is the rhombohedral lattice in hexagonal axes.
    # Raises `ArgumentError` for a combination that is not a Bravais lattice
    # (such as a tetragonal `F`, which is a `TI` in a different cell).
    def self.of(system : CrystalSystem, centering : Char) : Bravais
      centering = centering.upcase
      found = case {system, centering}
              when {.triclinic?, 'P'}                                                                 then AP
              when {.monoclinic?, 'P'}                                                                then MP
              when {.monoclinic?, 'C'}, {.monoclinic?, 'A'}, {.monoclinic?, 'B'}, {.monoclinic?, 'I'} then MC
              when {.orthorhombic?, 'P'}                                                              then OP
              when {.orthorhombic?, 'C'}, {.orthorhombic?, 'A'}, {.orthorhombic?, 'B'}                then OC
              when {.orthorhombic?, 'I'}                                                              then OI
              when {.orthorhombic?, 'F'}                                                              then OF
              when {.tetragonal?, 'P'}                                                                then TP
              when {.tetragonal?, 'I'}                                                                then TI
              when {.trigonal?, 'P'}, {.hexagonal?, 'P'}                                              then HP
              when {.trigonal?, 'R'}                                                                  then HR
              when {.cubic?, 'P'}                                                                     then CP
              when {.cubic?, 'I'}                                                                     then CI
              when {.cubic?, 'F'}                                                                     then CF
              end
      found || raise ArgumentError.new("#{system} with centering #{centering} is not a Bravais lattice")
    end

    def system : CrystalSystem
      case self
      in AP             then CrystalSystem::Triclinic
      in MP, MC         then CrystalSystem::Monoclinic
      in OP, OC, OI, OF then CrystalSystem::Orthorhombic
      in TP, TI         then CrystalSystem::Tetragonal
      in HP, HR         then CrystalSystem::Hexagonal
      in CP, CI, CF     then CrystalSystem::Cubic
      end
    end

    # The lattice points per conventional cell: 1 (`P`), 2 (`C`, `I`),
    # 3 (`R`, hexagonal axes), 4 (`F`).
    def points_per_cell : Int32
      case self
      in AP, MP, OP, TP, HP, CP then 1
      in MC, OC, OI, TI, CI     then 2
      in HR                     then 3
      in OF, CF                 then 4
      end
    end

    # The centering vectors (excluding zero) in fractional coordinates.
    def centering_vectors : Array(Vec3)
      case self
      in MC, OC                 then [Vec3.new(0.5, 0.5, 0.0)]
      in OI, TI, CI             then [Vec3.new(0.5, 0.5, 0.5)]
      in OF, CF                 then [Vec3.new(0.0, 0.5, 0.5), Vec3.new(0.5, 0.0, 0.5), Vec3.new(0.5, 0.5, 0.0)]
      in HR                     then [Vec3.new(2.0 / 3, 1.0 / 3, 1.0 / 3), Vec3.new(1.0 / 3, 2.0 / 3, 2.0 / 3)]
      in AP, MP, OP, TP, HP, CP then [] of Vec3
      end
    end
  end

  # A space group: its symbol, number, centering, and the full list of
  # operations (one per general position of the conventional cell).
  #
  # `SpaceGroup.find` knows the 65 chiral (Sohncke) groups that can hold
  # proteins and nucleic acids, plus `P -1`, `C 2/m`, `P 21/c`, `C 2/c`,
  # `Pbca`, and `Pnma`. Groups from a file's explicit operations come from
  # `SpaceGroup.from_operations`, which works for any group.
  class SpaceGroup
    getter number : Int32
    getter symbol : String
    getter centering : Char
    getter operations : Array(SymmetryOperation)

    def initialize(@number : Int32, @symbol : String, @centering : Char, @operations : Array(SymmetryOperation))
    end

    # Number of general positions (the order of the group per cell).
    def multiplicity : Int32
      @operations.size
    end

    def system : CrystalSystem
      CrystalSystem.of_space_group(@number)
    end

    def bravais : Bravais
      Bravais.of(system, @centering)
    end

    # No improper operation: a group that can hold chiral molecules.
    def chiral? : Bool
      @operations.all? { |o| o.determinant == 1 }
    end

    def centrosymmetric? : Bool
      @operations.any? { |o| o.rotation.max_diff(Mat3.identity * -1.0) < 1e-9 }
    end

    # Whether the operations are a group: closed under composition (modulo
    # the lattice), each with an inverse in the set, and the identity present.
    def closed? : Bool
      keys = @operations.map { |o| SpaceGroup.key(o) }.to_set
      return false unless keys.includes?(SpaceGroup.key(SymmetryOperation.identity))
      @operations.all? do |a|
        keys.includes?(SpaceGroup.key(a.inverse)) && @operations.all? { |b| keys.includes?(SpaceGroup.key(a.compose(b))) }
      end
    end

    def to_s(io : IO) : Nil
      io << @symbol
    end

    # `"P 21 21 21"`, `"P212121"`, `"p 21 21 21"`, `"P 2(1) 2(1) 2(1)"`, and
    # `"P_21_21_21"` are all the same text.
    def self.normalize(symbol : String) : String
      s = symbol.delete(" _()'\"{}").strip
      s = s.sub(/:[HhRr]\z/, "")
      s.empty? ? s : s[0, 1].upcase + s[1..]
    end

    # Finds a group by number (1..230 among those known) or symbol; `nil` if
    # unknown. A `CRYST1` `H` centering is read as `R`; `P 1 21 1` and `P 21`
    # are the same group.
    def self.find?(symbol : String) : SpaceGroup?
      key = normalize(symbol)
      key = "R" + key[1..] if key.starts_with?('H')
      table[key]?
    end

    def self.find?(number : Int32) : SpaceGroup?
      by_number[number]?
    end

    def self.find(symbol : String | Int32) : SpaceGroup
      found = symbol.is_a?(Int32) ? find?(symbol) : find?(symbol)
      found || raise KeyError.new("Unknown space group #{symbol.inspect}")
    end

    # Builds a group from explicit operations (for example those in a
    # file's `_symmetry_equiv_pos_as_xyz`), closing them under composition
    # first. Raises `ArgumentError` if the closure exceeds 192 operations
    # (the largest order of a space group in a conventional cell).
    def self.from_operations(operations : Array(SymmetryOperation), *, number : Int32 = 0, symbol : String = "?", centering : Char = 'P') : SpaceGroup
      new(number, symbol, centering, close(operations))
    end

    # Closes *generators* under composition, wrapping translations into
    # `[0, 1)`; the identity comes first.
    def self.close(generators : Array(SymmetryOperation)) : Array(SymmetryOperation)
      seen = {} of String => SymmetryOperation
      queue = [SymmetryOperation.identity] of SymmetryOperation
      gens = generators.map { |g| wrap(g) }
      until queue.empty?
        op = queue.shift
        k = key(op)
        next if seen.has_key?(k)
        seen[k] = op
        raise ArgumentError.new("Symmetry operations generate more than 192 elements; not a space group") if seen.size > 192
        gens.each { |g| queue << wrap(g.compose(op)) }
      end
      seen.values
    end

    # The operation with its translation reduced to `[0, 1)`.
    def self.wrap(op : SymmetryOperation) : SymmetryOperation
      t = op.translation
      f = ->(v : Float64) { r = v - (v + 1e-9).floor; r.abs < 1e-9 ? 0.0 : r }
      SymmetryOperation.new(op.rotation, Vec3.new(f.call(t.x), f.call(t.y), f.call(t.z)))
    end

    protected def self.key(op : SymmetryOperation) : String
      w = wrap(op)
      String.build do |io|
        9.times { |k| io << w.rotation.m[k].round.to_i << ',' }
        io << (w.translation.x * 1e5).round.to_i << ',' << (w.translation.y * 1e5).round.to_i << ',' << (w.translation.z * 1e5).round.to_i
      end
    end

    private record Entry, number : Int32, symbol : String, point_order : Int32, centering : Char, generators : Array(String), aliases : Array(String)

    # Conventional settings (unique axis b for monoclinic, hexagonal axes
    # for rhombohedral) in the origin the wwPDB uses. Generators were first
    # written from memory of *International Tables for Crystallography*
    # vol. A and then **corrected against the operator lists of REMARK 290
    # of real PDB entries** (one per group, `spec/fixtures/structure/crystal/
    # symops`): five groups (Nos. 98, 152, 154, 212, 213) had a valid but
    # different origin until then. Groups 12 and 62 are checked for closure,
    # order, and chirality only.
    private ENTRIES = [
      Entry.new(1, "P 1", 1, 'P', [] of String, [] of String),
      Entry.new(2, "P -1", 2, 'P', ["-x,-y,-z"], [] of String),
      Entry.new(3, "P 1 2 1", 2, 'P', ["-x,y,-z"], ["P2"]),
      Entry.new(4, "P 1 21 1", 2, 'P', ["-x,y+1/2,-z"], ["P21"]),
      Entry.new(5, "C 1 2 1", 2, 'C', ["-x,y,-z"], ["C2"]),
      Entry.new(12, "C 1 2/m 1", 4, 'C', ["-x,y,-z", "-x,-y,-z"], ["C2/m"]),
      Entry.new(14, "P 1 21/c 1", 4, 'P', ["-x,y+1/2,-z+1/2", "-x,-y,-z"], ["P21/c"]),
      Entry.new(15, "C 1 2/c 1", 4, 'C', ["-x,y,-z+1/2", "-x,-y,-z"], ["C2/c"]),
      Entry.new(16, "P 2 2 2", 4, 'P', ["-x,-y,z", "-x,y,-z"], [] of String),
      Entry.new(17, "P 2 2 21", 4, 'P', ["-x,-y,z+1/2", "-x,y,-z+1/2"], [] of String),
      Entry.new(18, "P 21 21 2", 4, 'P', ["-x,-y,z", "-x+1/2,y+1/2,-z"], [] of String),
      Entry.new(19, "P 21 21 21", 4, 'P', ["-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2"], [] of String),
      Entry.new(20, "C 2 2 21", 4, 'C', ["-x,-y,z+1/2", "-x,y,-z+1/2"], [] of String),
      Entry.new(21, "C 2 2 2", 4, 'C', ["-x,-y,z", "-x,y,-z"], [] of String),
      Entry.new(22, "F 2 2 2", 4, 'F', ["-x,-y,z", "-x,y,-z"], [] of String),
      Entry.new(23, "I 2 2 2", 4, 'I', ["-x,-y,z", "-x,y,-z"], [] of String),
      Entry.new(24, "I 21 21 21", 4, 'I', ["-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2"], [] of String),
      Entry.new(61, "P b c a", 8, 'P', ["-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2", "-x,-y,-z"], ["Pbca"]),
      Entry.new(62, "P n m a", 8, 'P', ["-x+1/2,-y,z+1/2", "-x,y+1/2,-z", "-x,-y,-z"], ["Pnma"]),
      Entry.new(75, "P 4", 4, 'P', ["-y,x,z"], [] of String),
      Entry.new(76, "P 41", 4, 'P', ["-y,x,z+1/4"], [] of String),
      Entry.new(77, "P 42", 4, 'P', ["-y,x,z+1/2"], [] of String),
      Entry.new(78, "P 43", 4, 'P', ["-y,x,z+3/4"], [] of String),
      Entry.new(79, "I 4", 4, 'I', ["-y,x,z"], [] of String),
      Entry.new(80, "I 41", 4, 'I', ["-y,x+1/2,z+1/4"], [] of String),
      Entry.new(89, "P 4 2 2", 8, 'P', ["-y,x,z", "x,-y,-z"], [] of String),
      Entry.new(90, "P 4 21 2", 8, 'P', ["-y+1/2,x+1/2,z", "-x+1/2,y+1/2,-z"], [] of String),
      Entry.new(91, "P 41 2 2", 8, 'P', ["-y,x,z+1/4", "x,-y,-z+1/2"], [] of String),
      Entry.new(92, "P 41 21 2", 8, 'P', ["-y+1/2,x+1/2,z+1/4", "-x+1/2,y+1/2,-z+1/4"], [] of String),
      Entry.new(93, "P 42 2 2", 8, 'P', ["-y,x,z+1/2", "-x,y,-z"], [] of String),
      Entry.new(94, "P 42 21 2", 8, 'P', ["-y+1/2,x+1/2,z+1/2", "-x+1/2,y+1/2,-z+1/2"], [] of String),
      Entry.new(95, "P 43 2 2", 8, 'P', ["-y,x,z+3/4", "x,-y,-z+1/2"], [] of String),
      Entry.new(96, "P 43 21 2", 8, 'P', ["-y+1/2,x+1/2,z+3/4", "-x+1/2,y+1/2,-z+3/4"], [] of String),
      Entry.new(97, "I 4 2 2", 8, 'I', ["-y,x,z", "x,-y,-z"], [] of String),
      Entry.new(98, "I 41 2 2", 8, 'I', ["-y,x+1/2,z+1/4", "y,x,-z"], [] of String),
      Entry.new(143, "P 3", 3, 'P', ["-y,x-y,z"], [] of String),
      Entry.new(144, "P 31", 3, 'P', ["-y,x-y,z+1/3"], [] of String),
      Entry.new(145, "P 32", 3, 'P', ["-y,x-y,z+2/3"], [] of String),
      Entry.new(146, "R 3", 3, 'R', ["-y,x-y,z"], [] of String),
      Entry.new(149, "P 3 1 2", 6, 'P', ["-y,x-y,z", "-y,-x,-z"], [] of String),
      Entry.new(150, "P 3 2 1", 6, 'P', ["-y,x-y,z", "y,x,-z"], [] of String),
      Entry.new(151, "P 31 1 2", 6, 'P', ["-y,x-y,z+1/3", "-y,-x,-z+2/3"], [] of String),
      Entry.new(152, "P 31 2 1", 6, 'P', ["-y,x-y,z+1/3", "y,x,-z"], [] of String),
      Entry.new(153, "P 32 1 2", 6, 'P', ["-y,x-y,z+2/3", "-y,-x,-z+1/3"], [] of String),
      Entry.new(154, "P 32 2 1", 6, 'P', ["-y,x-y,z+2/3", "y,x,-z"], [] of String),
      Entry.new(155, "R 3 2", 6, 'R', ["-y,x-y,z", "y,x,-z"], [] of String),
      Entry.new(168, "P 6", 6, 'P', ["x-y,x,z"], [] of String),
      Entry.new(169, "P 61", 6, 'P', ["x-y,x,z+1/6"], [] of String),
      Entry.new(170, "P 65", 6, 'P', ["x-y,x,z+5/6"], [] of String),
      Entry.new(171, "P 62", 6, 'P', ["x-y,x,z+1/3"], [] of String),
      Entry.new(172, "P 64", 6, 'P', ["x-y,x,z+2/3"], [] of String),
      Entry.new(173, "P 63", 6, 'P', ["x-y,x,z+1/2"], [] of String),
      Entry.new(177, "P 6 2 2", 12, 'P', ["x-y,x,z", "x-y,-y,-z"], [] of String),
      Entry.new(178, "P 61 2 2", 12, 'P', ["x-y,x,z+1/6", "x-y,-y,-z"], [] of String),
      Entry.new(179, "P 65 2 2", 12, 'P', ["x-y,x,z+5/6", "x-y,-y,-z"], [] of String),
      Entry.new(180, "P 62 2 2", 12, 'P', ["x-y,x,z+1/3", "x-y,-y,-z"], [] of String),
      Entry.new(181, "P 64 2 2", 12, 'P', ["x-y,x,z+2/3", "x-y,-y,-z"], [] of String),
      Entry.new(182, "P 63 2 2", 12, 'P', ["x-y,x,z+1/2", "x-y,-y,-z"], [] of String),
      Entry.new(195, "P 2 3", 12, 'P', ["-x,-y,z", "-x,y,-z", "z,x,y"], [] of String),
      Entry.new(196, "F 2 3", 12, 'F', ["-x,-y,z", "-x,y,-z", "z,x,y"], [] of String),
      Entry.new(197, "I 2 3", 12, 'I', ["-x,-y,z", "-x,y,-z", "z,x,y"], [] of String),
      Entry.new(198, "P 21 3", 12, 'P', ["-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2", "z,x,y"], [] of String),
      Entry.new(199, "I 21 3", 12, 'I', ["-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2", "z,x,y"], [] of String),
      Entry.new(207, "P 4 3 2", 24, 'P', ["-x,-y,z", "-x,y,-z", "z,x,y", "y,x,-z"], [] of String),
      Entry.new(208, "P 42 3 2", 24, 'P', ["-x,-y,z", "-x,y,-z", "z,x,y", "y+1/2,x+1/2,-z+1/2"], [] of String),
      Entry.new(209, "F 4 3 2", 24, 'F', ["-x,-y,z", "-x,y,-z", "z,x,y", "y,x,-z"], [] of String),
      Entry.new(210, "F 41 3 2", 24, 'F', ["-x,-y+1/2,z+1/2", "-x+1/2,y,-z+1/2", "z,x,y", "y+3/4,x+1/4,-z+3/4"], [] of String),
      Entry.new(211, "I 4 3 2", 24, 'I', ["-x,-y,z", "-x,y,-z", "z,x,y", "y,x,-z"], [] of String),
      Entry.new(212, "P 43 3 2", 24, 'P', ["-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2", "z,x,y", "y+1/4,x+3/4,-z+3/4"], [] of String),
      Entry.new(213, "P 41 3 2", 24, 'P', ["-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2", "z,x,y", "y+3/4,x+1/4,-z+1/4"], [] of String),
      Entry.new(214, "I 41 3 2", 24, 'I', ["-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2", "z,x,y", "y+3/4,x+1/4,-z+1/4"], [] of String),
    ]

    # The point-group order of each known group times its centering, for
    # specs that verify the generated size.
    def self.expected_multiplicity(number : Int32) : Int32?
      e = ENTRIES.find { |x| x.number == number } || return
      e.point_order * centering_factor(e.centering)
    end

    private def self.centering_factor(c : Char) : Int32
      case c
      when 'P' then 1
      when 'F' then 4
      when 'R' then 3
      else          2
      end
    end

    # The numbers of the groups this table knows.
    def self.known_numbers : Array(Int32)
      ENTRIES.map(&.number)
    end

    @@table : Hash(String, SpaceGroup)?
    @@numbers : Hash(Int32, SpaceGroup)?

    private def self.build_all : Nil
      table = {} of String => SpaceGroup
      numbers = {} of Int32 => SpaceGroup
      ENTRIES.each do |e|
        gens = e.generators.map { |g| SymmetryOperation.parse(g) }
        bravais_centering = e.centering
        centerings = case bravais_centering
                     when 'C' then [Vec3.new(0.5, 0.5, 0.0)]
                     when 'I' then [Vec3.new(0.5, 0.5, 0.5)]
                     when 'F' then [Vec3.new(0.0, 0.5, 0.5), Vec3.new(0.5, 0.0, 0.5), Vec3.new(0.5, 0.5, 0.0)]
                     when 'R' then [Vec3.new(2.0 / 3, 1.0 / 3, 1.0 / 3)]
                     else          [] of Vec3
                     end
        centerings.each { |c| gens << SymmetryOperation.new(Mat3.identity, c) }
        sg = new(e.number, e.symbol, bravais_centering, close(gens))
        numbers[e.number] = sg
        table[normalize(e.symbol)] = sg
        e.aliases.each { |a| table[normalize(a)] = sg }
      end
      @@table = table
      @@numbers = numbers
    end

    private def self.table : Hash(String, SpaceGroup)
      build_all unless @@table
      @@table.not_nil!
    end

    private def self.by_number : Hash(Int32, SpaceGroup)
      build_all unless @@numbers
      @@numbers.not_nil!
    end
  end
end
