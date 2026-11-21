module Bio
  class PDB
    # Iteration and search over every model of a structure. Included in
    # `Bio::PDB`, which defines `each_model`.
    module ModelFinder
      # The models for which the block is truthy.
      def find_model(& : Model -> _) : Array(Model)
        found = [] of Model
        each_model { |model| found << model if yield model }
        found
      end
    end

    # Iteration and search over every chain of every model. Included in
    # `Bio::PDB`.
    module ChainFinder
      def each_chain(& : Chain ->) : Nil
        each_model { |model| model.each_chain { |chain| yield chain } }
      end

      # Every chain, in order.
      def chains : Array(Chain)
        found = [] of Chain
        each_chain { |chain| found << chain }
        found
      end

      # The chains for which the block is truthy.
      def find_chain(& : Chain -> _) : Array(Chain)
        found = [] of Chain
        each_chain { |chain| found << chain if yield chain }
        found
      end
    end

    # Iteration and search over the residues of every chain. Included in
    # `Model` and `Bio::PDB`.
    module ResidueFinder
      def each_residue(& : Residue ->) : Nil
        each_chain { |chain| chain.each_residue { |residue| yield residue } }
      end

      # Every residue (not heterogen), in order.
      def residues : Array(Residue)
        found = [] of Residue
        each_residue { |residue| found << residue }
        found
      end

      # The residues for which the block is truthy.
      def find_residue(& : Residue -> _) : Array(Residue)
        found = [] of Residue
        each_residue { |residue| found << residue if yield residue }
        found
      end
    end

    # Iteration and search over the heterogens of every chain. Included in
    # `Model` and `Bio::PDB`.
    module HeterogenFinder
      def each_heterogen(& : Heterogen ->) : Nil
        each_chain { |chain| chain.each_heterogen { |heterogen| yield heterogen } }
      end

      # Every heterogen, in order.
      def heterogens : Array(Heterogen)
        found = [] of Heterogen
        each_heterogen { |heterogen| found << heterogen }
        found
      end

      # The heterogens for which the block is truthy.
      def find_heterogen(& : Heterogen -> _) : Array(Heterogen)
        found = [] of Heterogen
        each_heterogen { |heterogen| found << heterogen if yield heterogen }
        found
      end
    end

    # Iteration and search over the atoms of every residue (`ATOM` records;
    # heterogen atoms are `HetatmFinder`'s). Included in `Chain`, `Model`,
    # and `Bio::PDB`.
    module AtomFinder
      def each_atom(& : Record::ATOM ->) : Nil
        each_residue { |residue| residue.each_atom { |atom| yield atom } }
      end

      # Every atom of every residue, in order.
      def atoms : Array(Record::ATOM)
        found = [] of Record::ATOM
        each_atom { |atom| found << atom }
        found
      end

      # The atoms for which the block is truthy.
      def find_atom(& : Record::ATOM -> _) : Array(Record::ATOM)
        found = [] of Record::ATOM
        each_atom { |atom| found << atom if yield atom }
        found
      end
    end

    # Iteration and search over the atoms of every heterogen. Included in
    # `Chain`, `Model`, and `Bio::PDB`.
    module HetatmFinder
      def each_hetatm(& : Record::ATOM ->) : Nil
        each_heterogen { |heterogen| heterogen.each_atom { |atom| yield atom } }
      end

      # Every atom of every heterogen, in order.
      def hetatms : Array(Record::ATOM)
        found = [] of Record::ATOM
        each_hetatm { |atom| found << atom }
        found
      end

      # The heterogen atoms for which the block is truthy.
      def find_hetatm(& : Record::ATOM -> _) : Array(Record::ATOM)
        found = [] of Record::ATOM
        each_hetatm { |atom| found << atom if yield atom }
        found
      end
    end
  end
end
