require "./common"

module Bio::KEGG
  # One entry of KEGG MODULE: a functional unit with its definition in KO
  # IDs and the orthologs, reactions, compounds, and pathways it involves.
  #
  # ```
  # mod = Bio::KEGG::MODULE.new(File.read("M00118.module"))
  # mod.definition                 # => "K00011 K01804 K00853 (K01786,K03080) ..."
  # mod.orthologs["K01786,K03080"] # => "L-ribulose-5-phosphate 4-epimerase [EC:5.1.3.4] [RN:R05850]"
  # mod.orthologs_as_array         # => ["K00011", "K00039", "K00853", ...]
  # ```
  class MODULE < Entry
    FORMAT_NAME = "KEGG MODULE"

    def name : String?
      fetch("NAME")
    end

    # The module in KO IDs: spaces join steps, commas alternatives, and `+`
    # and `-` subunits.
    def definition : String?
      fetch("DEFINITION")
    end

    # `CLASS` as one line.
    def keggclass : String?
      fetch("CLASS")
    end

    def pathways_as_strings : Array(String)
      field_lines("PATHWAY")
    end

    # `PATHWAY` lines as a hash from pathway (with the KO IDs on it) to name.
    def pathways_as_hash : Hash(String, String?)
      KEGG::Common.id_hash(pathways_as_strings)
    end

    # The same as `#pathways_as_hash`.
    def pathways : Hash(String, String?)
      pathways_as_hash
    end

    def orthologs_as_strings : Array(String)
      field_lines("ORTHOLOGY")
    end

    # `ORTHOLOGY` lines as a hash from KO IDs (`"K01786,K03080"`) to
    # definition.
    def orthologs_as_hash : Hash(String, String?)
      KEGG::Common.id_hash(orthologs_as_strings)
    end

    # The same as `#orthologs_as_hash`.
    def orthologs : Hash(String, String?)
      orthologs_as_hash
    end

    # Every KO ID in `ORTHOLOGY`, split at `+`, `-`, and `,`, sorted and
    # without duplicates.
    def orthologs_as_array : Array(String)
      orthologs_as_hash.keys.flat_map(&.split(/[+\-,]/, remove_empty: true)).sort!.uniq!
    end

    def reactions_as_strings : Array(String)
      field_lines("REACTION")
    end

    # `REACTION` lines as a hash from reaction IDs to equation.
    def reactions_as_hash : Hash(String, String?)
      KEGG::Common.id_hash(reactions_as_strings)
    end

    # The same as `#reactions_as_hash`.
    def reactions : Hash(String, String?)
      reactions_as_hash
    end

    def compounds_as_strings : Array(String)
      field_lines("COMPOUND")
    end

    # `COMPOUND` lines as a hash from compound ID to name.
    def compounds_as_hash : Hash(String, String?)
      KEGG::Common.id_hash(compounds_as_strings)
    end

    # The same as `#compounds_as_hash`.
    def compounds : Hash(String, String?)
      compounds_as_hash
    end
  end
end

Bio::FormatDetector.register(Bio::KEGG::MODULE::FORMAT_NAME) { |head| Bio::KEGG::MODULE.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::KEGG::MODULE::FORMAT_NAME, Bio::KEGG::MODULE)
