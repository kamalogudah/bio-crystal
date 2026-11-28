require "./linalg"

module Bio::Structure
  # A residue ID within a chain: the hetero field (`" "` for a standard
  # residue, `"W"` for water, `"H_XXX"` for another heterogen), the residue
  # sequence number, and the insertion code (`' '` when none).
  alias ResidueId = Tuple(String, Int32, Char)

  # An atom's ID within a residue: its name and alternate location (`' '`).
  alias AtomId = Tuple(String, Char)

  # The common behaviour of every level of the hierarchy. Each entity has an
  # ID unique within its parent, a parent link, and a free-form `xtra` hash.
  abstract class Entity
    getter xtra : Hash(String, String | Float64 | Int32) = {} of String => String | Float64 | Int32

    abstract def level : Char
  end

  # An atom: the leaf of the hierarchy.
  #
  # An atom holds one position. Where a structure gives alternate locations,
  # the residue holds a `DisorderedAtom` whose members are `Atom`s with
  # different `altloc`s.
  class Atom < Entity
    property name : String
    property coord : Vec3
    property bfactor : Float64
    property occupancy : Float64
    property altloc : Char
    property serial : Int32
    property element : String
    property charge : String?
    # The six unique components `u11 u22 u33 u12 u13 u23` of the anisotropic
    # displacement tensor, when given.
    property anisou : Array(Float64)?
    property! parent : Residue
    # Whether the atom came from a HETATM record.
    property hetero : Bool = false
    # The solvent-accessible surface area, once computed (`SASA`).
    property sasa : Float64?

    def initialize(@name : String, @coord : Vec3, *, @bfactor : Float64 = 0.0, @occupancy : Float64 = 1.0,
                   @altloc : Char = ' ', @serial : Int32 = 0, element : String? = nil, @charge : String? = nil,
                   @anisou : Array(Float64)? = nil)
      @element = element || Atom.guess_element(@name)
    end

    def level : Char
      'A'
    end

    # The element symbol guessed from a PDB atom name when none is given:
    # leading digits are skipped, and a two-letter name starting in column 1
    # of a four-column name is an element of two letters only for known
    # ones (`CA` is carbon, `FE` is iron when the name is not padded).
    def self.guess_element(name : String) : String
      letters = name.strip.lstrip("0123456789")
      return "" if letters.empty?
      two = letters[0, 2].upcase
      if letters.size >= 2 && TWO_LETTER.includes?(two) && !name.starts_with?(' ') && name.size == 4
        return two.capitalize
      end
      letters[0].upcase.to_s
    end

    TWO_LETTER = %w[FE ZN MG CL BR NA CA MN CU CO NI SE]

    # The name as four PDB columns: a leading space for one-letter elements
    # of names shorter than four characters.
    def fullname : String
      return name.ljust(4) if name.size >= 4 || element.size == 2
      " #{name}".ljust(4)
    end

    def mass : Float64
      ELEMENT_MASS[element.upcase]? || 0.0
    end

    # Average atomic masses (u).
    ELEMENT_MASS = {
      "H" => 1.008, "C" => 12.011, "N" => 14.007, "O" => 15.999, "S" => 32.06, "P" => 30.974, "SE" => 78.971,
      "FE" => 55.845, "ZN" => 65.38, "MG" => 24.305, "CA" => 40.078, "NA" => 22.990, "CL" => 35.45,
      "K" => 39.098, "MN" => 54.938, "CU" => 63.546, "CO" => 58.933, "NI" => 58.693, "F" => 18.998,
      "BR" => 79.904, "I" => 126.904, "D" => 2.014,
    }

    def id : AtomId
      {name, altloc}
    end

    def full_id : Tuple(String, Int32, String, ResidueId, AtomId)
      r = parent.full_id
      {r[0], r[1], r[2], r[3], id}
    end

    def disordered? : Bool
      false
    end

    # The distance to *other* in ångströms.
    def -(other : Atom) : Float64
      coord.distance(other.coord)
    end

    # Applies *t* to the position.
    def transform!(t : Transform) : Nil
      self.coord = t.apply(coord)
    end

    # :nodoc:
    def parent=(p : Residue) : Nil
      @parent = p
    end

    # :nodoc:
    def detach_parent : Nil
      @parent = nil
    end

    # A copy of this atom without a parent.
    def copy : Atom
      a = Atom.new(@name, @coord, bfactor: @bfactor, occupancy: @occupancy, altloc: @altloc, serial: @serial,
        element: @element, charge: @charge, anisou: @anisou.try(&.dup))
      a.hetero = @hetero
      a
    end

    def to_s(io : IO) : Nil
      io << "<Atom " << @name << '>'
    end

    def inspect(io : IO) : Nil
      to_s(io)
    end

    # Selects the alternate location *c* when this atom is disordered; an
    # ordered atom accepts only its own `altloc`.
    def select_altloc(c : Char) : Nil
      raise KeyError.new("Atom #{@name} has no alternate location #{c.inspect}") unless c == @altloc
    end
  end

  # Alternate locations of one atom: a set of `Atom`s that differ in
  # `altloc`, one of which is selected and answers for the atom. Reads and
  # writes on a `DisorderedAtom` act on the selected member.
  #
  # Selection starts as the member with the greatest occupancy (the first on a
  # tie) and can be changed with `#select_altloc`.
  class DisorderedAtom < Atom
    getter children : Hash(Char, Atom) = {} of Char => Atom
    @selected : Atom

    def initialize(first : Atom)
      super(first.name, first.coord)
      @selected = first
      @children[first.altloc] = first
    end

    def add(atom : Atom) : Nil
      raise ArgumentError.new("Alternate location #{atom.altloc.inspect} of atom #{name} is already present") if @children.has_key?(atom.altloc)
      @children[atom.altloc] = atom
      @selected = atom if atom.occupancy > @selected.occupancy
    end

    def selected : Atom
      @selected
    end

    def disordered? : Bool
      true
    end

    def select_altloc(c : Char) : Nil
      @selected = @children[c]? || raise KeyError.new("Atom #{name} has no alternate location #{c.inspect}")
    end

    def altlocs : Array(Char)
      @children.keys
    end

    {% for prop in %w[name coord bfactor occupancy altloc serial element charge anisou hetero sasa] %}
      def {{ prop.id }}
        @selected.{{ prop.id }}
      end

      def {{ prop.id }}=(value)
        @selected.{{ prop.id }} = value
      end
    {% end %}

    def transform!(t : Transform) : Nil
      @children.each_value { |a| a.coord = t.apply(a.coord) }
    end

    def parent=(p : Residue) : Nil
      @parent = p
      @children.each_value(&.parent=(p))
    end

    def copy : Atom
      d = DisorderedAtom.new(@children.first_value.copy)
      @children.each_value.skip(1).each { |a| d.add(a.copy) }
      d.select_altloc(@selected.altloc)
      d
    end

    def to_s(io : IO) : Nil
      io << "<DisorderedAtom " << name << " altlocs=" << @children.keys.join << '>'
    end
  end

  # A residue: the atoms of one amino acid, nucleotide, or heterogen.
  #
  # ```
  # residue["CA"].coord
  # residue.atoms.map(&.name)
  # residue.id # => {" ", 17, ' '}
  # ```
  class Residue < Entity
    getter resname : String
    getter id : ResidueId
    property segid : String = ""
    # The mmCIF `auth_asym_id`, `label_asym_id`, and `label_seq_id` of the
    # residue when a reader gave them (they are kept for writing mmCIF back).
    property auth_asym_id : String?
    property label_asym_id : String?
    property label_seq_id : Int32?
    property! parent : Chain
    @atoms : Array(Atom) = [] of Atom
    @index : Hash(String, Atom) = {} of String => Atom

    def initialize(@id : ResidueId, @resname : String, @segid : String = "")
    end

    def level : Char
      'R'
    end

    def hetero_field : String
      @id[0]
    end

    def seq_number : Int32
      @id[1]
    end

    def insertion_code : Char
      @id[2]
    end

    def hetero? : Bool
      @id[0] != " "
    end

    def water? : Bool
      @id[0] == "W"
    end

    def disordered? : Bool
      false
    end

    # The atoms in file order. A `DisorderedAtom` stands for its altlocs.
    def atoms : Array(Atom)
      @atoms
    end

    def size : Int32
      @atoms.size
    end

    def each_atom(& : Atom ->) : Nil
      @atoms.each { |a| yield a }
    end

    # The atom named *name*. Raises `KeyError` if there is none.
    def [](name : String) : Atom
      @index[name.strip]? || raise KeyError.new("Residue #{@id} #{@resname} has no atom #{name.inspect}")
    end

    def []?(name : String) : Atom?
      @index[name.strip]?
    end

    def has_atom?(name : String) : Bool
      @index.has_key?(name.strip)
    end

    # Adds *atom*. An atom whose name is already present becomes an alternate
    # location of it: both need distinct non-blank `altloc`s, otherwise this
    # raises `ArgumentError`. An atom with a parent is rejected.
    def add(atom : Atom) : Atom
      if atom.is_a?(DisorderedAtom)
        existing = @index[atom.name]?
        raise ArgumentError.new("Residue already has an atom #{atom.name}") if existing
      end
      if existing = @index[atom.name]?
        if existing.is_a?(DisorderedAtom)
          existing.add(atom)
          atom.parent = self
        else
          if existing.altloc == ' ' || atom.altloc == ' ' || existing.altloc == atom.altloc
            raise ArgumentError.new("Duplicate atom #{atom.name} in residue #{@id} (alternate locations #{existing.altloc.inspect}, #{atom.altloc.inspect})")
          end
          d = DisorderedAtom.new(existing)
          d.add(atom)
          i = @atoms.index!(&.same?(existing))
          @atoms[i] = d
          @index[atom.name] = d
          d.parent = self
        end
      else
        @atoms << atom
        @index[atom.name] = atom
        atom.parent = self
      end
      atom
    end

    # Removes the atom named *name*; returns it, or `nil`.
    def delete(name : String) : Atom?
      a = @index.delete(name.strip) || return
      @atoms.reject!(&.same?(a))
      a.detach_parent
      a
    end

    # The backbone or sidechain classification of residues by name.
    def amino_acid? : Bool
      AMINO_ACIDS.has_key?(@resname)
    end

    def full_id : Tuple(String, Int32, String, ResidueId)
      c = parent.full_id
      {c[0], c[1], c[2], @id}
    end

    # The one-letter code for the residue name, `'X'` when unknown.
    def one_letter : Char
      AMINO_ACIDS[@resname]? || 'X'
    end

    def transform!(t : Transform) : Nil
      @atoms.each(&.transform!(t))
    end

    def copy : Residue
      r = Residue.new(@id, @resname, @segid)
      r.auth_asym_id = @auth_asym_id
      r.label_asym_id = @label_asym_id
      r.label_seq_id = @label_seq_id
      @atoms.each { |a| r.add_copy(a.copy) }
      r
    end

    protected def add_copy(a : Atom) : Nil
      @atoms << a
      @index[a.name] = a
      a.parent = self
    end

    def sasa : Float64?
      s = 0.0
      @atoms.each do |a|
        v = a.sasa || return
        s += v
      end
      s
    end

    # :nodoc:
    def parent=(c : Chain) : Nil
      @parent = c
    end

    # :nodoc:
    def detach_parent : Nil
      @parent = nil
    end

    def to_s(io : IO) : Nil
      io << "<Residue " << @resname << " het=" << @id[0] << " resseq=" << @id[1] << " icode=" << @id[2] << '>'
    end

    def inspect(io : IO) : Nil
      to_s(io)
    end
  end

  # Alternate residue types at one position (a point mutation or
  # microheterogeneity): residues sharing an ID but differing in `resname`.
  # Reads act on the selected one, initially the first added.
  class DisorderedResidue < Residue
    getter children : Hash(String, Residue) = {} of String => Residue
    @selected : Residue

    def initialize(first : Residue)
      super(first.id, first.resname, first.segid)
      @selected = first
      @children[first.resname] = first
    end

    def add(residue : Residue) : Nil
      raise ArgumentError.new("Residue #{residue.resname} is already present at #{id}") if @children.has_key?(residue.resname)
      @children[residue.resname] = residue
      residue.parent = parent if @parent
    end

    def selected : Residue
      @selected
    end

    def disordered? : Bool
      true
    end

    def select_resname(name : String) : Nil
      @selected = @children[name]? || raise KeyError.new("No residue #{name} at #{id}")
    end

    def resnames : Array(String)
      @children.keys
    end

    def resname : String
      @selected.resname
    end

    def atoms : Array(Atom)
      @selected.atoms
    end

    def size : Int32
      @selected.size
    end

    def each_atom(& : Atom ->) : Nil
      @selected.each_atom { |a| yield a }
    end

    def [](name : String) : Atom
      @selected[name]
    end

    def []?(name : String) : Atom?
      @selected[name]?
    end

    def has_atom?(name : String) : Bool
      @selected.has_atom?(name)
    end

    def add(atom : Atom) : Atom
      @selected.add(atom)
    end

    def delete(name : String) : Atom?
      @selected.delete(name)
    end

    def amino_acid? : Bool
      @selected.amino_acid?
    end

    def one_letter : Char
      @selected.one_letter
    end

    def segid : String
      @selected.segid
    end

    def auth_asym_id : String?
      @selected.auth_asym_id
    end

    def label_asym_id : String?
      @selected.label_asym_id
    end

    def label_seq_id : Int32?
      @selected.label_seq_id
    end

    def transform!(t : Transform) : Nil
      @children.each_value(&.transform!(t))
    end

    def sasa : Float64?
      @selected.sasa
    end

    def parent=(c : Chain) : Nil
      @parent = c
      @children.each_value(&.parent=(c))
    end

    def copy : Residue
      d = DisorderedResidue.new(@children.first_value.copy)
      @children.each_value.skip(1).each { |r| d.add(r.copy) }
      d.select_resname(@selected.resname)
      d
    end

    def to_s(io : IO) : Nil
      io << "<DisorderedResidue " << id << " resnames=" << @children.keys.join('/') << '>'
    end
  end

  # A chain of residues in file order.
  class Chain < Entity
    getter id : String
    # The mmCIF `label_asym_id`, when it differs from the author's `id`.
    property label_id : String?
    property! parent : Model
    @residues : Array(Residue) = [] of Residue
    @index : Hash(ResidueId, Residue) = {} of ResidueId => Residue

    def initialize(@id : String, @label_id : String? = nil)
    end

    def level : Char
      'C'
    end

    def residues : Array(Residue)
      @residues
    end

    def size : Int32
      @residues.size
    end

    def each_residue(& : Residue ->) : Nil
      @residues.each { |r| yield r }
    end

    def [](id : ResidueId) : Residue
      @index[id]? || raise KeyError.new("Chain #{@id} has no residue #{id}")
    end

    def []?(id : ResidueId) : Residue?
      @index[id]?
    end

    # The standard residue numbered *seq* with no insertion code.
    def [](seq : Int32) : Residue
      self[{" ", seq, ' '}]
    end

    def []?(seq : Int32) : Residue?
      self[{" ", seq, ' '}]?
    end

    def has_residue?(id : ResidueId) : Bool
      @index.has_key?(id)
    end

    # Adds *residue*. A residue with the ID of one already present and a
    # different `resname` joins it as a `DisorderedResidue`; the same
    # `resname` raises `ArgumentError`.
    def add(residue : Residue) : Residue
      if existing = @index[residue.id]?
        if existing.is_a?(DisorderedResidue)
          existing.add(residue)
          residue.parent = self
        else
          raise ArgumentError.new("Duplicate residue #{residue.id} #{residue.resname} in chain #{@id}") if existing.resname == residue.resname
          d = DisorderedResidue.new(existing)
          d.add(residue)
          i = @residues.index!(&.same?(existing))
          @residues[i] = d
          @index[residue.id] = d
          d.parent = self
        end
      else
        @residues << residue
        @index[residue.id] = residue
        residue.parent = self
      end
      residue
    end

    def delete(id : ResidueId) : Residue?
      r = @index.delete(id) || return
      @residues.reject!(&.same?(r))
      r.detach_parent
      r
    end

    # The atoms of the residues, in order. By default a disordered atom
    # appears once; with *all_altlocs* each alternate location does.
    def atoms(all_altlocs : Bool = false) : Array(Atom)
      Bio::Structure.collect_atoms(@residues, all_altlocs)
    end

    def full_id : Tuple(String, Int32, String)
      m = parent.full_id
      {m[0], m[1], @id}
    end

    def transform!(t : Transform) : Nil
      @residues.each(&.transform!(t))
    end

    def copy : Chain
      c = Chain.new(@id, @label_id)
      @residues.each { |r| c.add(r.copy) }
      c
    end

    # :nodoc:
    def parent=(m : Model) : Nil
      @parent = m
    end

    def to_s(io : IO) : Nil
      io << "<Chain " << @id << '>'
    end

    def inspect(io : IO) : Nil
      to_s(io)
    end
  end

  # A model: one set of coordinates for the chains (an NMR model, say).
  class Model < Entity
    getter id : Int32
    # The model number from the file (`MODEL` serial, `pdbx_PDB_model_num`).
    property serial : Int32
    property! parent : Structure
    @chains : Array(Chain) = [] of Chain
    @index : Hash(String, Chain) = {} of String => Chain

    def initialize(@id : Int32, serial : Int32? = nil)
      @serial = serial || @id + 1
    end

    def level : Char
      'M'
    end

    def chains : Array(Chain)
      @chains
    end

    def size : Int32
      @chains.size
    end

    def each_chain(& : Chain ->) : Nil
      @chains.each { |c| yield c }
    end

    def [](id : String) : Chain
      @index[id]? || raise KeyError.new("Model #{@id} has no chain #{id.inspect}")
    end

    def []?(id : String) : Chain?
      @index[id]?
    end

    def add(chain : Chain) : Chain
      raise ArgumentError.new("Model #{@id} already has chain #{chain.id.inspect}") if @index.has_key?(chain.id)
      @chains << chain
      @index[chain.id] = chain
      chain.parent = self
      chain
    end

    def delete(id : String) : Chain?
      c = @index.delete(id) || return
      @chains.reject!(&.same?(c))
      c
    end

    def residues : Array(Residue)
      @chains.flat_map(&.residues)
    end

    def each_residue(& : Residue ->) : Nil
      @chains.each { |c| c.each_residue { |r| yield r } }
    end

    def atoms(all_altlocs : Bool = false) : Array(Atom)
      Bio::Structure.collect_atoms(residues, all_altlocs)
    end

    def full_id : Tuple(String, Int32)
      {parent.id, @id}
    end

    def transform!(t : Transform) : Nil
      @chains.each(&.transform!(t))
    end

    def copy : Model
      m = Model.new(@id, @serial)
      @chains.each { |c| m.add(c.copy) }
      m
    end

    # :nodoc:
    def parent=(s : Structure) : Nil
      @parent = s
    end

    def to_s(io : IO) : Nil
      io << "<Model " << @id << '>'
    end

    def inspect(io : IO) : Nil
      to_s(io)
    end
  end

  # The unit cell and space group of a crystal, which fix the coordinate
  # system relating fractional to Cartesian coordinates.
  #
  # `orthogonalization` follows the PDB convention (`a` along x, `b` in the
  # xy plane): `cartesian = M · fractional`.
  struct Cell
    getter a : Float64
    getter b : Float64
    getter c : Float64
    getter alpha : Float64
    getter beta : Float64
    getter gamma : Float64
    getter space_group : String
    getter z : Int32

    def initialize(@a : Float64, @b : Float64, @c : Float64, @alpha : Float64 = 90.0, @beta : Float64 = 90.0,
                   @gamma : Float64 = 90.0, @space_group : String = "P 1", @z : Int32 = 1)
    end

    # Whether the six parameters describe a real, non-degenerate
    # parallelepiped: positive finite lengths, angles strictly between 0 and
    # 180 degrees, and a positive volume (so not, say, 120/120/120).
    def valid? : Bool
      return false unless {@a, @b, @c}.all? { |v| v.finite? && v > 0 }
      return false unless {@alpha, @beta, @gamma}.all? { |v| v.finite? && v > 0 && v < 180 }
      ca = Math.cos(@alpha * Math::PI / 180)
      cb = Math.cos(@beta * Math::PI / 180)
      cg = Math.cos(@gamma * Math::PI / 180)
      1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg > 1e-12
    end

    def volume : Float64
      ca = Math.cos(@alpha * Math::PI / 180)
      cb = Math.cos(@beta * Math::PI / 180)
      cg = Math.cos(@gamma * Math::PI / 180)
      @a * @b * @c * Math.sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg)
    end

    def orthogonalization : Mat3
      raise ArgumentError.new("Not a valid unit cell: #{self}") unless valid?
      ca = Math.cos(@alpha * Math::PI / 180)
      cb = Math.cos(@beta * Math::PI / 180)
      cg = Math.cos(@gamma * Math::PI / 180)
      sg = Math.sin(@gamma * Math::PI / 180)
      v = volume / (@a * @b * @c)
      Mat3.new(
        @a, @b * cg, @c * cb,
        0, @b * sg, @c * (ca - cb * cg) / sg,
        0, 0, @c * v / sg)
    end

    def to_cartesian(fractional : Vec3) : Vec3
      orthogonalization * fractional
    end

    def to_fractional(cartesian : Vec3) : Vec3
      m = orthogonalization
      # The matrix is upper triangular, so back-substitute.
      fz = cartesian.z / m[2, 2]
      fy = (cartesian.y - m[1, 2] * fz) / m[1, 1]
      fx = (cartesian.x - m[0, 1] * fy - m[0, 2] * fz) / m[0, 0]
      Vec3.new(fx, fy, fz)
    end
  end

  # A structure: models of chains of residues of atoms (SMCRA), with the
  # annotations a file gave.
  class Structure < Entity
    getter id : String
    getter models : Array(Model) = [] of Model
    property cell : Cell?

    # Biological assemblies the file defined (`REMARK 350`,
    # `_pdbx_struct_assembly*`); see `Assembly`.
    property assemblies : Array(Assembly) = [] of Assembly

    # The explicit symmetry operations a file listed (mmCIF
    # `_symmetry_equiv_pos_as_xyz` or `_space_group_symop.operation_xyz`),
    # empty if it gave none. `Symmetry.space_group` prefers these over the
    # cell's symbol.
    property symmetry_operations : Array(SymmetryOperation) = [] of SymmetryOperation
    # The full sequence of each polymer chain as the file declared it (`SEQRES`,
    # or mmCIF `_pdbx_poly_seq_scheme` / `_entity_poly_seq`): chain ID to the
    # three-letter residue names in order, including residues with no
    # coordinates. Empty when the file did not say. See `SeqresAlignment`.
    property seqres : Hash(String, Array(String)) = {} of String => Array(String)

    # Header values by name: `"title"`, `"resolution"`, `"method"`, and
    # others a reader fills in.
    property header : Hash(String, String) = {} of String => String
    @index : Hash(Int32, Model) = {} of Int32 => Model

    def initialize(@id : String)
    end

    def level : Char
      'S'
    end

    def add(model : Model) : Model
      raise ArgumentError.new("Structure #{@id} already has model #{model.id}") if @index.has_key?(model.id)
      @models << model
      @index[model.id] = model
      model.parent = self
      model
    end

    def [](id : Int32) : Model
      @index[id]? || raise KeyError.new("Structure #{@id} has no model #{id}")
    end

    def []?(id : Int32) : Model?
      @index[id]?
    end

    def size : Int32
      @models.size
    end

    def each_model(& : Model ->) : Nil
      @models.each { |m| yield m }
    end

    def chains : Array(Chain)
      @models.flat_map(&.chains)
    end

    def residues : Array(Residue)
      @models.flat_map(&.residues)
    end

    def atoms(all_altlocs : Bool = false) : Array(Atom)
      @models.flat_map(&.atoms(all_altlocs))
    end

    def full_id : Tuple(String)
      {@id}
    end

    def transform!(t : Transform) : Nil
      @models.each(&.transform!(t))
    end

    def copy : Structure
      s = Structure.new(@id)
      s.cell = @cell
      s.header = @header.dup
      s.assemblies = @assemblies.dup
      s.symmetry_operations = @symmetry_operations.dup
      s.seqres = @seqres.transform_values(&.dup)
      @models.each { |m| s.add(m.copy) }
      s
    end

    def to_s(io : IO) : Nil
      io << "<Structure " << @id << '>'
    end

    def inspect(io : IO) : Nil
      to_s(io)
    end

    # The entities at *level* (`'A'`, `'R'`, `'C'`, `'M'`) of the first
    # model, or of every model with *all_models*.
    def get_list(level : Char, all_models : Bool = false) : Array(Entity)
      ms = all_models ? @models : @models.first(1)
      result = [] of Entity
      ms.each do |m|
        case level
        when 'A' then m.atoms.each { |a| result << a }
        when 'R' then m.residues.each { |r| result << r }
        when 'C' then m.chains.each { |c| result << c }
        when 'M' then result << m
        else          raise ArgumentError.new("Unknown level #{level.inspect}")
        end
      end
      result
    end
  end

  # :nodoc:
  def self.collect_atoms(residues : Array(Residue), all_altlocs : Bool) : Array(Atom)
    result = [] of Atom
    residues.each do |r|
      if r.is_a?(DisorderedResidue) && all_altlocs
        r.children.each_value { |rr| append_atoms(result, rr, true) }
      else
        append_atoms(result, r, all_altlocs)
      end
    end
    result
  end

  private def self.append_atoms(result : Array(Atom), r : Residue, all_altlocs : Bool) : Nil
    r.atoms.each do |a|
      if a.is_a?(DisorderedAtom) && all_altlocs
        a.children.each_value { |x| result << x }
      else
        result << a
      end
    end
  end

  # Three-letter codes of the standard amino acids and common modified
  # residues, with the one-letter code each stands for.
  AMINO_ACIDS = {
    "ALA" => 'A', "ARG" => 'R', "ASN" => 'N', "ASP" => 'D', "CYS" => 'C', "GLN" => 'Q', "GLU" => 'E',
    "GLY" => 'G', "HIS" => 'H', "ILE" => 'I', "LEU" => 'L', "LYS" => 'K', "MET" => 'M', "PHE" => 'F',
    "PRO" => 'P', "SER" => 'S', "THR" => 'T', "TRP" => 'W', "TYR" => 'Y', "VAL" => 'V',
    "MSE" => 'M', "SEC" => 'U', "PYL" => 'O', "ASX" => 'B', "GLX" => 'Z', "UNK" => 'X',
  }
end

require "./symmetry"
require "./assembly"
