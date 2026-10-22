require "./common"

module Bio::KEGG
  # One entry of KEGG ORTHOLOGY: a KO group with its definition, class,
  # pathways, modules, genes, links, and references.
  #
  # ```
  # ko = Bio::KEGG::ORTHOLOGY.new(File.read("K02338.orthology"))
  # ko.name                  # => "DPO3B, dnaN"
  # ko.names                 # => ["DPO3B", "dnaN"]
  # ko.genes["eco"]          # => ["b3701"]
  # ko.pathways_in_keggclass # => ["ko00230", "ko00240", ...]
  # ```
  class ORTHOLOGY < Entry
    include KEGG::Common::DblinksAsHash
    include KEGG::Common::GenesAsHash
    include KEGG::Common::PathwaysAsHash
    include KEGG::Common::ModulesAsHash
    include KEGG::Common::References

    FORMAT_NAME = "KEGG ORTHOLOGY"

    # `NAME` as written: gene names separated by `, `.
    def name : String?
      fetch("NAME")
    end

    def names : Array(String)
      name.try(&.split(", ")) || [] of String
    end

    def definition : String?
      fetch("DEFINITION")
    end

    # `CLASS` as one line.
    def keggclass : String?
      fetch("CLASS")
    end

    # Each class in `CLASS`, without the `[PATH:...]` link that ends it.
    def keggclasses : Array(String)
      keggclass.try(&.gsub(/ \[[^\]]+/, "").split(/\] ?/, remove_empty: true)) || [] of String
    end

    def pathways_as_strings : Array(String)
      field_lines("PATHWAY")
    end

    # The pathway IDs in the `[PATH:...]` links of `CLASS`.
    def pathways_in_keggclass : Array(String)
      keggclass.try(&.scan(/\[PATH:(.*?)\]/).map(&.[1])) || [] of String
    end

    def modules_as_strings : Array(String)
      field_lines("MODULE")
    end

    def dblinks_as_strings : Array(String)
      field_lines("DBLINKS")
    end

    def genes_as_strings : Array(String)
      field_lines("GENES")
    end
  end
end

Bio::FormatDetector.register(Bio::KEGG::ORTHOLOGY::FORMAT_NAME) { |head| Bio::KEGG::ORTHOLOGY.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::KEGG::ORTHOLOGY::FORMAT_NAME, Bio::KEGG::ORTHOLOGY)
