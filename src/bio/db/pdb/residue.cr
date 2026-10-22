require "../../read_only"
require "./atom"
require "./utils"

module Bio
  class PDB
    # A residue: the atoms of one residue name, number, and insertion code
    # in a chain.
    #
    # ```
    # residue = chain["7"]
    # residue.res_name             # => "ALA"
    # residue["CA"].xyz            # => the alpha carbon's coordinates
    # residue.geometric_centre     # => the mean position of its atoms
    # residue.atoms.map(&.name)    # => ["N", "CA", "C", "O", "CB"]
    # ```
    #
    # `#id` is the residue number followed by the insertion code (`"7"`,
    # `"52A"`), which identifies the residue in its chain. A residue is
    # immutable; it takes its atoms when built and becomes their
    # `Record::ATOM#residue`. Residues sort by number and then insertion
    # code, but are equal only to themselves.
    #
    # ## Differences from BioRuby
    #
    # Residues are built with their atoms instead of with `addAtom`, the
    # residue number is required, and `#[]` raises `KeyError` for a missing
    # atom name (`#[]?` returns `nil`). `resName`, `resSeq`, and `iCode` are
    # `res_name`, `res_seq`, and `i_code`, and `hetatm` is `#hetatm?`.
    class Residue
      include Enumerable(Record::ATOM)
      include Comparable(Residue)
      include Utils

      getter res_name : String
      getter res_seq : Int32
      getter i_code : String?
      getter atoms : Slice(Record::ATOM)

      # The chain holding this residue, once one does.
      getter chain : Chain?

      # Raises `ArgumentError` if one of *atoms* already belongs to another
      # residue.
      def initialize(@res_name : String, @res_seq : Int32, i_code : String? = nil,
                     atoms : Enumerable(Record::ATOM) = Slice(Record::ATOM).empty)
        @i_code = i_code.try(&.strip).presence
        @atoms = Bio.read_only(atoms.map(&.as(Record::ATOM)))
        @atoms.each(&.attach(self))
      end

      # The residue ID of *atom*: its residue number and insertion code.
      def self.residue_id(atom : Record::ATOM) : String
        "#{atom.res_seq}#{atom.i_code}"
      end

      # The same as `.residue_id`.
      def self.get_residue_id_from_atom(atom : Record::ATOM) : String
        residue_id(atom)
      end

      # The residue number followed by the insertion code.
      def id : String
        "#{@res_seq}#{@i_code}"
      end

      # The same as `#id`.
      def residue_id : String
        id
      end

      # The first atom named *name*, or `nil`.
      def []?(name : String) : Record::ATOM?
        @atoms.find(&.name.==(name))
      end

      # The first atom named *name*. Raises `KeyError` if there is none.
      def [](name : String) : Record::ATOM
        self[name]? || raise KeyError.new("No atom #{name.inspect} in residue #{id}")
      end

      def each(& : Record::ATOM ->) : Nil
        @atoms.each { |atom| yield atom }
      end

      def each_atom(& : Record::ATOM ->) : Nil
        each { |atom| yield atom }
      end

      # The atoms for which the block is truthy.
      def find_atom(& : Record::ATOM -> _) : Array(Record::ATOM)
        @atoms.select { |atom| yield atom }.to_a
      end

      # Returns `true` for a `Heterogen`.
      def hetatm? : Bool
        false
      end

      def <=>(other : Residue) : Int32
        cmp = @res_seq <=> other.res_seq
        cmp == 0 ? @i_code.to_s <=> other.i_code.to_s : cmp
      end

      def ==(other : Residue) : Bool
        same?(other)
      end

      def hash(hasher)
        object_id.hash(hasher)
      end

      # :nodoc:
      #
      # Records *chain* as the chain holding this residue. Raises
      # `ArgumentError` if another chain already holds it.
      def attach(chain : Chain) : Nil
        if (current = @chain) && !current.same?(chain)
          raise ArgumentError.new("Residue #{id} already belongs to chain #{current.id.inspect}")
        end
        @chain = chain
      end

      # The atoms as PDB records, one line each.
      def to_s(io : IO) : Nil
        @atoms.each { |atom| atom.to_s(io) }
      end

      def inspect(io : IO) : Nil
        io << "#<" << self.class << " res_name=" << @res_name.inspect << " id=" << id.inspect
        io << " chain.id=" << @chain.try(&.id).inspect << " res_seq=" << @res_seq << " i_code="
        io << @i_code.inspect << " atoms.size=" << @atoms.size << '>'
      end
    end

    # A heterogen: a ligand, ion, modified residue, or water, made of
    # `HETATM` records.
    class Heterogen < Residue
      def hetatm? : Bool
        true
      end

      def each_hetatm(& : Record::ATOM ->) : Nil
        each { |atom| yield atom }
      end

      # The same as `#atoms`.
      def hetatms : Slice(Record::ATOM)
        atoms
      end

      # The same as `#id`.
      def heterogen_id : String
        id
      end
    end
  end
end
