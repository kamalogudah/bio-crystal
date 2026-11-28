require "./entities"
require "./contacts"
require "./ccd"

module Bio::Structure
  # Perception of chemistry from coordinates: covalent bonds, charges at a
  # given pH, and the molecular entities of a model.
  #
  # ```
  # bonds = Bio::Structure::Chemistry.bonds(residue.atoms)
  # Bio::Structure::Chemistry.assign_orders(bonds, {"ATP" => component})
  # Bio::Structure::Chemistry.net_charge(chain, ph: 7.4)
  # Bio::Structure::Chemistry.entities(model).each { |e| puts "#{e.id} #{e.kind} #{e.name} x#{e.instances.size}" }
  # ```
  module Chemistry
    # Single-bond covalent radii in Å (Cordero et al., *Dalton Trans.* 2008,
    # 2832, as recalled; metals with a spin choice use the low-spin value).
    # Elements missing here use `DEFAULT_RADIUS`.
    COVALENT_RADII = {
      "H" => 0.31, "D" => 0.31, "B" => 0.84, "C" => 0.76, "N" => 0.71, "O" => 0.66, "F" => 0.57, "NA" => 1.66,
      "MG" => 1.41, "SI" => 1.11, "P" => 1.07, "S" => 1.05, "CL" => 1.02, "K" => 2.03, "CA" => 1.76,
      "MN" => 1.39, "FE" => 1.32, "CO" => 1.26, "NI" => 1.24, "CU" => 1.32, "ZN" => 1.22, "SE" => 1.20,
      "BR" => 1.20, "MO" => 1.54, "CD" => 1.44, "I" => 1.39, "HG" => 1.32,
    }
    DEFAULT_RADIUS = 1.5

    # A covalent bond between two atoms, its length in Å, and its order when
    # known (`nil` when only coordinates were used).
    record Bond, a : Atom, b : Atom, distance : Float64, order : CCD::Order? = nil do
      def includes?(atom : Atom) : Bool
        a.same?(atom) || b.same?(atom)
      end

      def other(atom : Atom) : Atom
        a.same?(atom) ? b : a
      end
    end

    # The bonds among *atoms* by distance: two atoms are bonded when they are
    # at least *min_distance* apart and at most the sum of their covalent
    # radii plus *tolerance* (0.45 Å by default). Hydrogen–hydrogen pairs are
    # never bonded. Atoms of one residue and of neighbouring residues are
    # all considered. Each bond appears once, ordered by the first atom's
    # position in *atoms*. Raises `ArgumentError` for a negative tolerance.
    #
    # This is a geometric rule: it finds the standard covalent bonds of a
    # well-refined structure but also bonds to metals within their coordination
    # sphere, and a clash closer than *min_distance* is skipped, not bonded.
    def self.bonds(atoms : Array(Atom), *, tolerance : Float64 = 0.45, min_distance : Float64 = 0.4) : Array(Bond)
      raise ArgumentError.new("Tolerance must be finite and not negative: #{tolerance}") unless tolerance.finite? && tolerance >= 0
      raise ArgumentError.new("Minimum distance must be finite and not negative: #{min_distance}") unless min_distance.finite? && min_distance >= 0
      return [] of Bond if atoms.size < 2
      max_r = atoms.max_of { |a| radius(a) }
      reach = 2 * max_r + tolerance
      grid = Contacts::Grid.new(atoms, reach)
      position = {} of UInt64 => Int32
      atoms.each_with_index { |a, i| position[a.object_id] = i }
      result = [] of Bond
      atoms.each_with_index do |a, i|
        found = [] of Bond
        ra = radius(a)
        grid.each_within(a.coord, reach) do |b, d|
          j = position[b.object_id]
          next if j <= i || d < min_distance
          next if hydrogen?(a) && hydrogen?(b)
          found << Bond.new(a, b, d) if d <= ra + radius(b) + tolerance
        end
        found.sort_by! { |x| position[x.b.object_id] }
        result.concat(found)
      end
      result
    end

    # The bonds among the atoms of *residues*.
    def self.bonds(residues : Array(Residue), **options) : Array(Bond)
      bonds(residues.flat_map(&.atoms), **options)
    end

    # The bonds of a residue taken from its Chemical Component Dictionary
    # entry: every dictionary bond whose two atoms the residue has, with the
    # dictionary's order. Names are matched exactly.
    def self.bonds(residue : Residue, component : CCD::Component) : Array(Bond)
      component.bonds.compact_map do |cb|
        a = residue[cb.atom_1]? || next
        b = residue[cb.atom_2]? || next
        Bond.new(a, b, a.coord.distance(b.coord), cb.order)
      end
    end

    # Bonds in *bonds* with the order from the component of each residue
    # (*components* by residue name), when both atoms are in the same residue
    # and the component defines the bond. Returns new bonds; bonds it cannot
    # decide keep their order.
    def self.assign_orders(bonds : Array(Bond), components : Hash(String, CCD::Component)) : Array(Bond)
      bonds.map do |b|
        ra = b.a.parent
        next b unless ra.same?(b.b.parent)
        comp = components[ra.resname]? || next b
        order = comp.bond_order(b.a.name, b.b.name) || next b
        Bond.new(b.a, b.b, b.distance, order)
      end
    end

    private def self.radius(a : Atom) : Float64
      COVALENT_RADII[a.element.upcase]? || DEFAULT_RADIUS
    end

    private def self.hydrogen?(a : Atom) : Bool
      e = a.element.upcase
      e == "H" || e == "D"
    end

    # ---- charges ----

    # Approximate side-chain and terminal pKa values used for the charge at
    # a pH. They are conventional textbook-range numbers (the set used by
    # several sequence-property calculators); they are not computed for the
    # environment of any residue. Replace them with the `pka:` argument.
    PKA = {
      "N-term" => 8.6, "C-term" => 3.6, "ASP" => 3.9, "GLU" => 4.1, "HIS" => 6.5, "CYS" => 8.5, "TYR" => 10.1,
      "LYS" => 10.8, "ARG" => 12.5,
    }

    # The atom that carries each ionizable side chain's charge, its sign
    # (+1 for a base, -1 for an acid).
    SIDE_CHAINS = {
      "ASP" => {"OD2", -1}, "GLU" => {"OE2", -1}, "CYS" => {"SG", -1}, "TYR" => {"OH", -1},
      "HIS" => {"ND1", 1}, "LYS" => {"NZ", 1}, "ARG" => {"CZ", 1},
    }

    # Charges of monatomic ions by element (the common oxidation state).
    ION_CHARGES = {
      "NA" => 1, "K" => 1, "LI" => 1, "CS" => 1, "RB" => 1, "MG" => 2, "CA" => 2, "ZN" => 2, "MN" => 2, "CD" => 2,
      "CO" => 2, "NI" => 2, "CU" => 2, "HG" => 2, "BA" => 2, "SR" => 2, "FE" => 2, "CL" => -1, "BR" => -1, "I" => -1, "F" => -1,
    }

    # The formal charge a structure file gives an atom (`"1+"`, `"2-"`,
    # `"-1"`, `"+2"`), `nil` when none or unreadable.
    def self.stated_charge(atom : Atom) : Int32?
      text = atom.charge.try(&.strip) || return
      if m = text.match(/\A([+-])?(\d+)([+-])?\z/)
        sign = m[1]? || m[3]? || "+"
        n = m[2].to_i
        sign == "-" ? -n : n
      end
    end

    # The fraction of a group that is charged at *ph*, by Henderson–Hasselbalch:
    # an acid with pKa gives `-1 / (1 + 10^(pKa - pH))`, a base
    # `+1 / (1 + 10^(pH - pKa))`.
    def self.group_charge(sign : Int32, pka : Float64, ph : Float64) : Float64
      if sign < 0
        -1.0 / (1.0 + 10.0 ** (pka - ph))
      else
        1.0 / (1.0 + 10.0 ** (ph - pka))
      end
    end

    # The charge of an amino acid residue at *ph* from its ionizable side
    # chain only (the termini are added by `net_charge`). Residues without an
    # ionizable side chain, and non-amino-acids, give 0.0.
    def self.side_chain_charge(residue : Residue, ph : Float64 = 7.0, pka : Hash(String, Float64) = PKA) : Float64
      info = SIDE_CHAINS[residue.resname]? || return 0.0
      value = pka[residue.resname]? || return 0.0
      group_charge(info[1], value, ph)
    end

    # The `{atom name, charge}` pairs of the groups of *residue* at *ph*: the
    # side-chain group, and with *n_terminus* / *c_terminus* the amino and
    # carboxyl ends (`N`, and `OXT` or `O`).
    def self.atom_charges(residue : Residue, ph : Float64 = 7.0, *, n_terminus : Bool = false, c_terminus : Bool = false,
                          pka : Hash(String, Float64) = PKA) : Array({String, Float64})
      result = [] of {String, Float64}
      if info = SIDE_CHAINS[residue.resname]?
        result << {info[0], side_chain_charge(residue, ph, pka)}
      end
      if n_terminus && residue.amino_acid? && (n_pka = pka["N-term"]?)
        result << {"N", group_charge(1, n_pka, ph)}
      end
      if c_terminus && residue.amino_acid? && (c_pka = pka["C-term"]?)
        result << {residue.has_atom?("OXT") ? "OXT" : "O", group_charge(-1, c_pka, ph)}
      end
      result
    end

    # The net charge of the polypeptides and ions of *chain* at *ph*, summing
    # the ionizable side chains, one amino and one carboxyl terminus for each
    # polypeptide segment, and `ION_CHARGES` for monatomic hetero residues. A
    # polypeptide segment ends where consecutive amino acids are not joined by
    # a peptide bond (C–N farther than 2.0 Å, or a missing atom) so a chain
    # with a gap counts a terminus pair on each side of it. Nucleic acids and
    # ligands are not counted. In Elementary charges.
    def self.net_charge(chain : Chain, *, ph : Float64 = 7.0, pka : Hash(String, Float64) = PKA) : Float64
      total = 0.0
      prev : Residue? = nil
      residues = chain.residues
      residues.each_with_index do |r, i|
        if r.amino_acid?
          start = prev.nil? || !peptide_bond?(prev, r)
          nxt = residues[i + 1]?
          finish = nxt.nil? || !nxt.amino_acid? || !peptide_bond?(r, nxt)
          atom_charges(r, ph, n_terminus: start, c_terminus: finish, pka: pka).each { |(_, c)| total += c }
          prev = r
        else
          prev = nil
          if r.hetero? && !r.water? && r.size == 1
            total += ION_CHARGES[r.atoms.first.element.upcase]? || 0
          end
        end
      end
      total
    end

    # The summed `net_charge` of the chains of *model*.
    def self.net_charge(model : Model, *, ph : Float64 = 7.0, pka : Hash(String, Float64) = PKA) : Float64
      model.chains.sum { |c| net_charge(c, ph: ph, pka: pka) }
    end

    private def self.peptide_bond?(a : Residue, b : Residue) : Bool
      c = a["C"]? || return false
      n = b["N"]? || return false
      c.coord.distance(n.coord) <= 2.0
    end

    # ---- entities ----

    enum EntityKind
      Polypeptide
      DNA
      RNA
      Hybrid # a nucleic acid chain of both DNA and RNA residues
      Branched
      NonPolymer
      Water
    end

    DNA_NAMES = %w[DA DC DG DT DU DI]
    RNA_NAMES = %w[A C G U I]
    # Residue names treated as saccharides for `Branched` entities.
    SUGAR_NAMES = %w[NAG NDG MAN BMA FUC FUL GAL GLA GLC BGC NGA SIA XYP XYS RIB ARA FRU A2G BGL FCA MAG MBG]

    # One instance of an entity: a chain and the residues of the entity in it.
    record Instance, chain : Chain, residues : Array(Residue)

    # A molecular entity: all instances (chains, ligand copies, waters) that
    # are chemically identical.
    class MolecularEntity
      getter id : Int32
      getter kind : EntityKind
      # The one-letter sequence of a polymer (`X` for unknown or modified
      # residues; `N` in nucleic acids), the residue names joined by `-` of a
      # branched entity, the residue name of a non-polymer, `HOH` for water.
      getter sequence : String
      getter instances : Array(Instance)

      def initialize(@id : Int32, @kind : EntityKind, @sequence : String, @instances : Array(Instance))
      end

      def name : String
        @sequence
      end

      def polymer? : Bool
        @kind.polypeptide? || @kind.dna? || @kind.rna? || @kind.hybrid?
      end

      def chain_ids : Array(String)
        @instances.map(&.chain.id).uniq!
      end

      def residue_count : Int32
        @instances.sum(&.residues.size)
      end
    end

    # Perceives the entities of *model*.
    #
    # - **Water**: `Residue#water?`; one entity.
    # - **Polymer**: in each chain, the amino-acid residues form a
    #   polypeptide and the residues named as DNA (`DA DC DG DT DU DI`) or
    #   RNA (`A C G U I`) a nucleic acid; a chain that has both a polypeptide
    #   and a nucleic acid gives two instances. Chains with the same kind
    #   and the same sequence are one entity; sequence differences, even one
    #   residue, make separate entities. Missing residues are not known to the
    #   model, so chains that differ only in how much of them was built are
    #   different entities.
    # - **Branched**: hetero residues named in `SUGAR_NAMES` that are
    #   bonded (by distance, `bonds`) to another sugar form one instance per
    #   connected group; groups with the same residue names are one entity.
    # - **NonPolymer**: every other hetero residue; one entity per residue name.
    #
    # Entities are numbered from 1 in the order polymers, branched,
    # non-polymers, water, each in order of first appearance.
    def self.entities(model : Model) : Array(MolecularEntity)
      polymers = {} of {EntityKind, String} => Array(Instance)
      polymer_order = [] of {EntityKind, String}
      others = {} of String => Array(Instance)
      other_order = [] of String
      waters = [] of Instance
      sugar_residues = [] of Residue
      model.chains.each do |chain|
        peptide = [] of Residue
        nucleic = [] of Residue
        chain.residues.each do |r|
          if r.water?
            waters << Instance.new(chain, [r])
          elsif (r.amino_acid? && !r.hetero?) || (r.hetero? && !r.water? && peptide_neighbor?(chain, r))
            peptide << r
          elsif (DNA_NAMES.includes?(r.resname) || RNA_NAMES.includes?(r.resname)) && !r.hetero?
            nucleic << r
          elsif SUGAR_NAMES.includes?(r.resname)
            sugar_residues << r
          else
            key = r.resname
            (others[key] ||= [] of Instance) << Instance.new(chain, [r])
            other_order << key unless other_order.includes?(key)
          end
        end
        unless peptide.empty?
          key = {EntityKind::Polypeptide, peptide.map(&.one_letter).join}
          (polymers[key] ||= [] of Instance) << Instance.new(chain, peptide)
          polymer_order << key unless polymer_order.includes?(key)
        end
        unless nucleic.empty?
          dna = nucleic.count { |r| DNA_NAMES.includes?(r.resname) }
          kind = dna == nucleic.size ? EntityKind::DNA : (dna == 0 ? EntityKind::RNA : EntityKind::Hybrid)
          seq = nucleic.map { |r| r.resname.lchop('D').chars.first? || 'N' }.join
          key = {kind, seq}
          (polymers[key] ||= [] of Instance) << Instance.new(chain, nucleic)
          polymer_order << key unless polymer_order.includes?(key)
        end
      end
      branched = {} of String => Array(Instance)
      branched_order = [] of String
      singles = [] of Residue
      sugar_groups(sugar_residues).each do |group|
        if group.size == 1
          singles << group[0]
        else
          key = group.map(&.resname).sort.join('-')
          (branched[key] ||= [] of Instance) << Instance.new(group[0].parent, group)
          branched_order << key unless branched_order.includes?(key)
        end
      end
      singles.each do |r|
        (others[r.resname] ||= [] of Instance) << Instance.new(r.parent, [r])
        other_order << r.resname unless other_order.includes?(r.resname)
      end
      result = [] of MolecularEntity
      polymer_order.each { |k| result << MolecularEntity.new(result.size + 1, k[0], k[1], polymers[k]) }
      branched_order.each { |k| result << MolecularEntity.new(result.size + 1, EntityKind::Branched, k, branched[k]) }
      other_order.each { |k| result << MolecularEntity.new(result.size + 1, EntityKind::NonPolymer, k, others[k]) }
      result << MolecularEntity.new(result.size + 1, EntityKind::Water, "HOH", waters) unless waters.empty?
      result
    end

    # A hetero amino acid residue (modified residue) counts as part of the
    # polypeptide when a neighbouring residue in the chain is joined to it by
    # a peptide bond.
    private def self.peptide_neighbor?(chain : Chain, r : Residue) : Bool
      list = chain.residues
      i = list.index { |x| x.same?(r) } || return false
      prev = list[i - 1]? if i > 0
      nxt = list[i + 1]?
      (prev && prev.amino_acid? && peptide_bond?(prev, r)) || (nxt && nxt.amino_acid? && peptide_bond?(r, nxt)) || false
    end

    # Connected groups of *residues* joined by a bond between any atoms.
    private def self.sugar_groups(residues : Array(Residue)) : Array(Array(Residue))
      return [] of Array(Residue) if residues.empty?
      atoms = residues.flat_map(&.atoms)
      owner = {} of UInt64 => Int32
      residues.each_with_index { |r, i| r.atoms.each { |a| owner[a.object_id] = i } }
      parent = Array.new(residues.size) { |i| i }
      find = uninitialized Proc(Int32, Int32)
      find = ->(x : Int32) { parent[x] == x ? x : (parent[x] = find.call(parent[x])) }
      bonds(atoms).each do |b|
        i = owner[b.a.object_id]
        j = owner[b.b.object_id]
        next if i == j
        parent[find.call(i)] = find.call(j)
      end
      groups = {} of Int32 => Array(Residue)
      residues.each_with_index { |r, i| (groups[find.call(i)] ||= [] of Residue) << r }
      groups.values
    end
  end
end
