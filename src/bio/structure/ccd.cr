require "./cif"
require "./linalg"
require "../errors"

module Bio::Structure
  # The wwPDB Chemical Component Dictionary: the definition of every residue,
  # ligand, and ion in the archive, read from its mmCIF files.
  #
  # ```
  # atp = Bio::Structure::CCD.parse_file("ATP.cif").first
  # atp.formula                 # => "C10 H16 N5 O13 P3"
  # atp.atoms.size              # => 31
  # atp.bond_order("PB", "O1B") # => Bio::Structure::CCD::Order::Single
  # atp.smiles                  # => "O=P(O)(O)OP(=O)(O)OP(=O)(O)OCC3OC(n2cnc1c(ncnc12)N)C(O)C3O"
  # ```
  #
  # One data block is one component; `components.cif` (all of them) and the
  # per-component files that RCSB serves read the same way. Fetching and the
  # local cache are in `bio-crystal/bio/structure/remote` (`CCD::Cache`).
  #
  # Units: coordinates are Å, `formula_weight` is g/mol as the dictionary
  # gives it, charges are in elementary charges. The dictionary has two sets
  # of coordinates: `model` (from the entry the component was first seen in)
  # and `ideal` (computed); either may be absent (`?`).
  #
  # Malformed files raise `Bio::ParseError` (`format` `"CCD"`): a block with
  # no `_chem_comp.id`, an atom without an ID or element, a coordinate or
  # charge that is not a number, a bond to an atom the component does not
  # define, a bond order other than `SING`, `DOUB`, `TRIP`, `QUAD`, and
  # duplicate atom IDs in one component.
  module CCD
    FORMAT = "CCD"

    enum Order
      Single
      Double
      Triple
      Quadruple

      # The conventional number: 1, 2, 3, 4.
      def to_i : Int32
        value + 1
      end
    end

    record Atom, id : String, element : String, charge : Int32, aromatic : Bool, leaving : Bool,
      model : Vec3?, ideal : Vec3?, alt_id : String?, stereo : String?

    record Bond, atom_1 : String, atom_2 : String, order : Order, aromatic : Bool, stereo : String?

    record Descriptor, type : String, program : String, version : String, value : String

    class Component
      getter id : String
      getter name : String
      getter type : String
      getter formula : String
      getter formula_weight : Float64?
      getter formal_charge : Int32
      getter parent : String?
      getter one_letter_code : String?
      getter three_letter_code : String?
      getter atoms : Array(Atom)
      getter bonds : Array(Bond)
      getter descriptors : Array(Descriptor)
      @index : Hash(String, Int32)

      def initialize(@id : String, @name : String, @type : String, @formula : String, @formula_weight : Float64?,
                     @formal_charge : Int32, @parent : String?, @one_letter_code : String?, @three_letter_code : String?,
                     @atoms : Array(Atom), @bonds : Array(Bond), @descriptors : Array(Descriptor))
        @index = {} of String => Int32
        @atoms.each_with_index { |a, i| @index[a.id] = i }
      end

      def atom(id : String) : Atom
        atom?(id) || raise KeyError.new("Component #{@id} has no atom #{id}")
      end

      def atom?(id : String) : Atom?
        @index[id]?.try { |i| @atoms[i] }
      end

      # The bond between two atoms, in either order.
      def bond?(a : String, b : String) : Bond?
        @bonds.find { |x| (x.atom_1 == a && x.atom_2 == b) || (x.atom_1 == b && x.atom_2 == a) }
      end

      def bond_order(a : String, b : String) : Order?
        bond?(a, b).try(&.order)
      end

      # The IDs of the atoms bonded to *id*, in bond-table order.
      def neighbors(id : String) : Array(String)
        @bonds.compact_map do |b|
          if b.atom_1 == id
            b.atom_2
          elsif b.atom_2 == id
            b.atom_1
          end
        end
      end

      # Whether the component is an amino acid, nucleotide, or other polymer
      # linking type (`_chem_comp.type` contains `LINKING`).
      def polymer_linking? : Bool
        @type.upcase.includes?("LINKING")
      end

      def peptide? : Bool
        @type.upcase.includes?("PEPTIDE LINKING")
      end

      def nucleotide? : Bool
        t = @type.upcase
        t.starts_with?("DNA LINKING") || t.starts_with?("RNA LINKING")
      end

      def water? : Bool
        {"HOH", "DOD"}.includes?(@id) || (@type.upcase == "NON-POLYMER" && @formula.strip.split.sort == ["H2", "O"])
      end

      # The first descriptor of *type* (`"SMILES"`, `"SMILES_CANONICAL"`,
      # `"InChI"`, `"InChIKey"`), preferring the one from *program* when given.
      def descriptor(type : String, program : String? = nil) : String?
        list = @descriptors.select { |d| d.type == type }
        pick = program ? list.find { |d| d.program.includes?(program) } : nil
        (pick || list.first?).try(&.value)
      end

      def smiles : String?
        descriptor("SMILES", "ACDLabs") || descriptor("SMILES")
      end

      def inchi : String?
        descriptor("InChI")
      end

      def inchi_key : String?
        descriptor("InChIKey")
      end

      # The element counts of the atoms (`{"C" => 10, ...}`), counting every
      # atom listed, hydrogens included.
      def element_counts : Hash(String, Int32)
        counts = {} of String => Int32
        @atoms.each { |a| counts[a.element] = (counts[a.element]? || 0) + 1 }
        counts
      end

      # The formula implied by the atom list in Hill order (C, H, then the
      # rest alphabetically), such as `"C10 H16 N5 O13 P3"`; compare it with
      # `formula`.
      def computed_formula : String
        counts = element_counts
        keys = counts.keys.sort
        ordered = if counts.has_key?("C")
                    ["C"] + (keys.includes?("H") ? ["H"] : [] of String) + keys.reject { |k| k == "C" || k == "H" }
                  else
                    keys
                  end
        ordered.map { |k| counts[k] == 1 ? k : "#{k}#{counts[k]}" }.join(' ')
      end
    end

    # Parses every component of *text*. Raises `Bio::ParseError`.
    def self.parse(text : String) : Array(Component)
      CIF.parse(text).map { |b| from_block(b) }
    end

    def self.parse_file(path : Path | String) : Array(Component)
      parse(File.read(path))
    end

    def self.parse(io : ::IO) : Array(Component)
      parse(io.gets_to_end)
    end

    # The component of the first data block, or `nil` for empty text.
    def self.parse_one(text : String) : Component?
      parse(text).first?
    end

    def self.from_block(b : CIF::DataBlock) : Component
      id = b.value("_chem_comp.id") || fail("Data block #{b.name} has no _chem_comp.id")
      atoms = atoms(b, id)
      bonds = bonds(b, id, atoms)
      weight = b.value("_chem_comp.formula_weight").try { |w| w.to_f? || fail("Component #{id}: bad formula weight #{w.inspect}") }
      charge = b.value("_chem_comp.pdbx_formal_charge").try { |c| c.to_i? || fail("Component #{id}: bad formal charge #{c.inspect}") } || 0
      Component.new(id, b.value("_chem_comp.name") || "", b.value("_chem_comp.type") || "", b.value("_chem_comp.formula") || "",
        weight, charge, present(b.value("_chem_comp.mon_nstd_parent_comp_id")), present(b.value("_chem_comp.one_letter_code")),
        present(b.value("_chem_comp.three_letter_code")), atoms, bonds, descriptors(b))
    end

    private def self.present(v : String?) : String?
      v.nil? || v == "?" || v == "." ? nil : v
    end

    private def self.fail(message : String) : NoReturn
      raise Bio::ParseError.new(message, format: FORMAT)
    end

    private def self.atoms(b : CIF::DataBlock, id : String) : Array(Atom)
      t = b["chem_comp_atom"]? || return [] of Atom
      seen = Set(String).new
      Array.new(t.size) do |r|
        aid = t.present(r, "atom_id") || fail("Component #{id}: atom row #{r + 1} has no atom_id")
        fail("Component #{id}: duplicate atom #{aid}") unless seen.add?(aid)
        element = t.present(r, "type_symbol") || fail("Component #{id}: atom #{aid} has no element")
        charge = if c = t.present(r, "charge")
                   c.to_i? || fail("Component #{id}: atom #{aid} has charge #{c.inspect}")
                 else
                   0
                 end
        Atom.new(aid, element.upcase, charge,
          flag(t, r, "pdbx_aromatic_flag"), flag(t, r, "pdbx_leaving_atom_flag"),
          coords(t, r, "model_cartn", id, aid), coords(t, r, "pdbx_model_cartn", id, aid, "_ideal"),
          t.present(r, "alt_atom_id"), t.present(r, "pdbx_stereo_config"))
      end
    end

    private def self.flag(t : CIF::Category, r : Int32, column : String) : Bool
      t.present(r, column).try(&.upcase) == "Y"
    end

    private def self.coords(t : CIF::Category, r : Int32, prefix : String, id : String, atom : String, suffix : String = "") : Vec3?
      vals = {"x", "y", "z"}.map { |ax| t.present(r, "#{prefix}_#{ax}#{suffix}") }
      return if vals.any?(&.nil?)
      nums = vals.map { |v| v.not_nil!.to_f? || fail("Component #{id}: atom #{atom} has coordinate #{v.inspect}") }
      Vec3.new(nums[0], nums[1], nums[2])
    end

    private def self.bonds(b : CIF::DataBlock, id : String, atoms : Array(Atom)) : Array(Bond)
      t = b["chem_comp_bond"]? || return [] of Bond
      known = Set(String).new(atoms.map(&.id))
      Array.new(t.size) do |r|
        a1 = t.present(r, "atom_id_1") || fail("Component #{id}: bond row #{r + 1} has no atom_id_1")
        a2 = t.present(r, "atom_id_2") || fail("Component #{id}: bond row #{r + 1} has no atom_id_2")
        fail("Component #{id}: bond #{a1}-#{a2} refers to an atom the component does not define") unless known.includes?(a1) && known.includes?(a2)
        order = case (t.present(r, "value_order") || "SING").upcase
                when "SING" then Order::Single
                when "DOUB" then Order::Double
                when "TRIP" then Order::Triple
                when "QUAD" then Order::Quadruple
                else             fail("Component #{id}: bond #{a1}-#{a2} has order #{t[r, "value_order"].inspect}")
                end
        Bond.new(a1, a2, order, flag(t, r, "pdbx_aromatic_flag"), t.present(r, "pdbx_stereo_config"))
      end
    end

    private def self.descriptors(b : CIF::DataBlock) : Array(Descriptor)
      t = b["pdbx_chem_comp_descriptor"]? || return [] of Descriptor
      Array.new(t.size) do |r|
        Descriptor.new(t.present(r, "type") || "", t.present(r, "program") || "", t.present(r, "program_version") || "", t.present(r, "descriptor") || "")
      end
    end
  end
end
