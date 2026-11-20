require "../../read_only"
require "./chain"
require "./finders"
require "./utils"

module Bio
  class PDB
    # One model of a structure: the coordinates between a `MODEL` and its
    # `ENDMDL`, or every coordinate of a file without `MODEL` records.
    #
    # ```
    # model = structure[1]   # by serial number
    # model.chains.map(&.id) # => ["A"]
    # model.atoms.size       # => every residue atom of every chain
    # model.solvents.size    # => the waters (HOH heterogens)
    # ```
    #
    # `#serial` is the `MODEL` serial number, `nil` without one. A model is
    # immutable; it takes its chains when built and becomes their
    # `Chain#model`. Models sort by serial number, but are equal only to
    # themselves.
    #
    # ## Differences from BioRuby
    #
    # Models are built with their chains instead of with `addChain`, so
    # `rehash` is not needed, and `#[]` raises `KeyError` for a missing
    # chain (`#[]?` returns `nil`). `#solvents` is the `HOH` heterogens of
    # the chains, not a separate `Chain`, and there is no `addSolvent` or
    # `removeSolvent`.
    class Model
      include Enumerable(Chain)
      include Comparable(Model)
      include Utils
      include ResidueFinder
      include AtomFinder
      include HeterogenFinder
      include HetatmFinder

      getter serial : Int32?
      getter chains : Slice(Chain)

      # The structure holding this model, once one does.
      getter structure : PDB?

      @chain_index : Hash(String?, Chain)

      # Raises `ArgumentError` if one of *chains* already belongs to another
      # model.
      def initialize(@serial : Int32? = nil, chains : Enumerable(Chain) = Slice(Chain).empty)
        @chains = Bio.read_only(chains)
        @chain_index = {} of String? => Chain
        @chains.each { |chain| @chain_index[chain.id] ||= chain }
        @chains.each(&.attach(self))
      end

      # The same as `#serial`.
      def model_serial : Int32?
        @serial
      end

      # The chain with ID *id* (`nil` for a blank ID), or `nil`.
      def []?(id : String?) : Chain?
        @chain_index[id.try(&.strip).presence]?
      end

      # The chain with ID *id*. Raises `KeyError` if there is none.
      def [](id : String?) : Chain
        self[id]? || raise KeyError.new("No chain #{id.inspect} in model #{@serial.inspect}")
      end

      def each(& : Chain ->) : Nil
        @chains.each { |chain| yield chain }
      end

      def each_chain(& : Chain ->) : Nil
        each { |chain| yield chain }
      end

      # The chains for which the block is truthy.
      def find_chain(& : Chain -> _) : Array(Chain)
        @chains.select { |chain| yield chain }.to_a
      end

      # The water heterogens (`HOH`) of every chain.
      def solvents : Array(Heterogen)
        find_heterogen(&.res_name.==("HOH"))
      end

      def <=>(other : Model) : Int32
        (@serial || Int32::MIN) <=> (other.serial || Int32::MIN)
      end

      def ==(other : Model) : Bool
        same?(other)
      end

      def hash(hasher)
        object_id.hash(hasher)
      end

      # :nodoc:
      #
      # Records *structure* as the structure holding this model. Raises
      # `ArgumentError` if another structure already holds it.
      def attach(structure : PDB) : Nil
        if (current = @structure) && !current.same?(structure)
          raise ArgumentError.new("Model #{@serial.inspect} already belongs to a structure")
        end
        @structure = structure
      end

      # The chains as PDB records, between `MODEL` and `ENDMDL` lines when
      # the model has a serial number.
      def to_s(io : IO) : Nil
        io << "MODEL     " << @serial << '\n' if @serial
        @chains.each(&.to_s(io))
        io << "ENDMDL\n" if @serial
      end

      def inspect(io : IO) : Nil
        io << "#<" << self.class << " serial=" << @serial.inspect << " chains.size=" << @chains.size << '>'
      end
    end
  end
end
