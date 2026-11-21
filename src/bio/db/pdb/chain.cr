require "../../read_only"
require "../../data/aa"
require "../../sequence"
require "./finders"
require "./residue"
require "./utils"

module Bio
  class PDB
    # A chain: its residues (from `ATOM` records) and heterogens (from
    # `HETATM` records), in order of first appearance.
    #
    # ```
    # chain = structure.models.first["A"]
    # chain.residues.size                   # => 46
    # chain["16"].res_name                  # => "CYS"
    # chain.aaseq.to_s                      # => "TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN"
    # chain.heterogens.map(&.res_name).uniq # => ["HOH"]
    # ```
    #
    # `#id` is the chain identifier, `nil` for a blank one. A chain is
    # immutable; it takes its residues and heterogens when built and becomes
    # their `Residue#chain`. Residue IDs (see `Residue#id`) look residues up;
    # when two share an ID the first is found. Chains sort by ID, but are
    # equal only to themselves.
    #
    # ## Differences from BioRuby
    #
    # Chains are built with their residues instead of with `addResidue` and
    # `addLigand`, so `rehash` is not needed. `#[]` raises `KeyError` for a
    # missing residue (`#[]?` returns `nil`). `#aaseq` writes one letter per
    # residue: BioRuby's code to fill numbering gaps with `X` never runs, and
    # is not ported.
    class Chain
      include Enumerable(Residue)
      include Comparable(Chain)
      include Utils
      include AtomFinder
      include HetatmFinder

      getter id : String?
      getter residues : Slice(Residue)
      getter heterogens : Slice(Heterogen)

      # The model holding this chain, once one does.
      getter model : Model?

      @residue_index : Hash(String, Residue)
      @heterogen_index : Hash(String, Heterogen)

      # Raises `ArgumentError` if one of *residues* or *heterogens* already
      # belongs to another chain.
      def initialize(id : String?, residues : Enumerable(Residue) = Slice(Residue).empty,
                     heterogens : Enumerable(Heterogen) = Slice(Heterogen).empty)
        @id = id.try(&.strip).presence
        @residues = Bio.read_only(residues.map(&.as(Residue)))
        @heterogens = Bio.read_only(heterogens.map(&.as(Heterogen)))
        @residue_index = {} of String => Residue
        @heterogen_index = {} of String => Heterogen
        @residues.each { |residue| @residue_index[residue.id] ||= residue }
        @heterogens.each { |heterogen| @heterogen_index[heterogen.id] ||= heterogen }
        @residues.each(&.attach(self))
        @heterogens.each(&.attach(self))
      end

      # The same as `#id`.
      def chain_id : String?
        @id
      end

      # The residue with residue ID *id*, or `nil`.
      def []?(id : String) : Residue?
        @residue_index[id]?
      end

      # The residue with residue ID *id*. Raises `KeyError` if there is none.
      def [](id : String) : Residue
        self[id]? || raise KeyError.new("No residue #{id.inspect} in chain #{@id.inspect}")
      end

      # The same as `#[]?`.
      def get_residue_by_id(id : String) : Residue?
        self[id]?
      end

      # The heterogen with residue ID *id*, or `nil`.
      def get_heterogen_by_id(id : String) : Heterogen?
        @heterogen_index[id]?
      end

      def each(& : Residue ->) : Nil
        @residues.each { |residue| yield residue }
      end

      def each_residue(& : Residue ->) : Nil
        each { |residue| yield residue }
      end

      def each_heterogen(& : Heterogen ->) : Nil
        @heterogens.each { |heterogen| yield heterogen }
      end

      # The residues for which the block is truthy.
      def find_residue(& : Residue -> _) : Array(Residue)
        @residues.select { |residue| yield residue }.to_a
      end

      # The heterogens for which the block is truthy.
      def find_heterogen(& : Heterogen -> _) : Array(Heterogen)
        @heterogens.select { |heterogen| yield heterogen }.to_a
      end

      # The residues as a protein sequence: one letter per residue, `X` for
      # a residue name that is not a three-letter amino acid code.
      def aaseq : Sequence::AA
        Sequence::AA.new(String.build do |io|
          @residues.each { |residue| io << PDB.one_letter(residue.res_name) }
        end)
      end

      # The same as `#aaseq`.
      def atom_seq : Sequence::AA
        aaseq
      end

      def <=>(other : Chain) : Int32
        @id.to_s <=> other.id.to_s
      end

      def ==(other : Chain) : Bool
        same?(other)
      end

      def hash(hasher)
        object_id.hash(hasher)
      end

      # :nodoc:
      #
      # Records *model* as the model holding this chain. Raises
      # `ArgumentError` if another model already holds it.
      def attach(model : Model) : Nil
        if (current = @model) && !current.same?(model)
          raise ArgumentError.new("Chain #{@id.inspect} already belongs to model #{current.serial.inspect}")
        end
        @model = model
      end

      # The residues' atoms, a `TER` line, then the heterogens' atoms, as
      # BioRuby writes a chain.
      def to_s(io : IO) : Nil
        @residues.each(&.to_s(io))
        io << "TER\n"
        @heterogens.each(&.to_s(io))
      end

      def inspect(io : IO) : Nil
        io << "#<" << self.class << " id=" << @id.inspect << " model.serial=" << @model.try(&.serial).inspect
        io << " residues.size=" << @residues.size << " heterogens.size=" << @heterogens.size
        io << " aaseq=" << aaseq.to_s.inspect << '>'
      end
    end

    # The one-letter code of the three-letter amino acid *name*, or `'X'`.
    def self.one_letter(name : String) : Char
      name.size == 3 ? AminoAcid.to_1?(name) || 'X' : 'X'
    end
  end
end
