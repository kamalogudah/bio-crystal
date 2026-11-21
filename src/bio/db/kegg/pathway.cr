require "./common"

module Bio::KEGG
  # One entry of KEGG PATHWAY: a reference map (`map00030`), an organism's
  # map (`hsa00790`), or a KO, EC, or reaction map (`ko00312`, `ec00072`,
  # `rn00250`), with the genes, enzymes, compounds, and other entries on it.
  #
  # ```
  # pathway = Bio::KEGG::PATHWAY.new(File.read("map00030.pathway"))
  # pathway.name         # => "Pentose phosphate pathway"
  # pathway.compounds    # => {"C00022" => "Pyruvate", ...}
  # pathway.rel_pathways # => {"map00010" => "Glycolysis / Gluconeogenesis", ...}
  # ```
  #
  # `#pathways` reads `PATHWAY_MAP` and `#genes` reads `GENE`, as in BioRuby.
  class PATHWAY < Entry
    include KEGG::Common::DblinksAsHash
    include KEGG::Common::PathwaysAsHash
    include KEGG::Common::OrthologsAsHash
    include KEGG::Common::DiseasesAsHash
    include KEGG::Common::References
    include KEGG::Common::ModulesAsHash

    FORMAT_NAME = "KEGG PATHWAY"

    def name : String?
      fetch("NAME")
    end

    def description : String?
      fetch("DESCRIPTION")
    end

    # The same as `#description`.
    def definition : String?
      description
    end

    # `CLASS` as one line.
    def keggclass : String?
      fetch("CLASS")
    end

    def pathways_as_strings : Array(String)
      field_lines("PATHWAY_MAP")
    end

    def modules_as_strings : Array(String)
      field_lines("MODULE")
    end

    def diseases_as_strings : Array(String)
      field_lines("DISEASE")
    end

    def dblinks_as_strings : Array(String)
      field_lines("DBLINKS")
    end

    def orthologs_as_strings : Array(String)
      field_lines("ORTHOLOGY")
    end

    def organism : String?
      fetch("ORGANISM")
    end

    def genes_as_strings : Array(String)
      field_lines("GENE")
    end

    # `GENE` lines as a hash from gene ID to its names and orthologs.
    def genes_as_hash : Hash(String, String?)
      KEGG::Common.id_hash(genes_as_strings)
    end

    # The same as `#genes_as_hash`.
    def genes : Hash(String, String?)
      genes_as_hash
    end

    def enzymes_as_strings : Array(String)
      field_lines("ENZYME")
    end

    # The same as `#enzymes_as_strings`.
    def enzymes : Array(String)
      enzymes_as_strings
    end

    def reactions_as_strings : Array(String)
      field_lines("REACTION")
    end

    # `REACTION` lines as a hash from reaction ID to its equation or name.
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

    def rel_pathways_as_strings : Array(String)
      field_lines("REL_PATHWAY")
    end

    # `REL_PATHWAY` lines as a hash from pathway ID to name.
    def rel_pathways_as_hash : Hash(String, String?)
      KEGG::Common.id_hash(rel_pathways_as_strings)
    end

    # The same as `#rel_pathways_as_hash`.
    def rel_pathways : Hash(String, String?)
      rel_pathways_as_hash
    end

    # `KO_PATHWAY`: the matching KO map.
    def ko_pathway : String?
      fetch("KO_PATHWAY")
    end
  end
end

Bio::FormatDetector.register(Bio::KEGG::PATHWAY::FORMAT_NAME) { |head| Bio::KEGG::PATHWAY.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::KEGG::PATHWAY::FORMAT_NAME, Bio::KEGG::PATHWAY)
