require "./common"

module Bio::KEGG
  # One entry of KEGG ENZYME: an EC number with its names, reactions,
  # substrates and products, and links to pathways, orthologs, and genes.
  #
  # ```
  # enzyme = Bio::KEGG::ENZYME.new(File.read("1.1.1.1.enzyme"))
  # enzyme.entry_id        # => "1.1.1.1"
  # enzyme.name            # => "alcohol dehydrogenase"
  # enzyme.iubmb_reactions # => ["an alcohol + NAD+ = an aldehyde or ketone + NADH + H+"]
  # enzyme.genes["hsa"]    # => ["124", "125", ...]
  # ```
  #
  # ## Differences from BioRuby
  #
  # `#entry` is `ENTRY` as written, and `#entry_id` is `nil` when it has no
  # `EC` number. Lists of a missing field are empty (BioRuby splits `""`).
  class ENZYME < Entry
    include KEGG::Common::DblinksAsHash
    include KEGG::Common::PathwaysAsHash
    include KEGG::Common::OrthologsAsHash
    include KEGG::Common::GenesAsHash

    FORMAT_NAME = "KEGG ENZYME"

    # The EC number after `EC` in `ENTRY`.
    def entry_id : String?
      entry.try(&.match(/EC (\S+)/)).try(&.[1])
    end

    # The EC number's name, the first of `#names`.
    def definition : String?
      name
    end

    # Whether `ENTRY` marks the EC number obsolete.
    def obsolete? : Bool
      entry.try(&.includes?("Obsolete")) || false
    end

    # `NAME` split at `;`.
    def names : Array(String)
      semicolon_list("NAME")
    end

    def name : String?
      names.first?
    end

    # Each line of `CLASS`, from the class down to the sub-subclass.
    def classes : Array(String)
      field_lines("CLASS")
    end

    # `SYSNAME`: the systematic name.
    def sysname : String?
      fetch("SYSNAME")
    end

    # `REACTION`: the IUBMB reaction.
    def reaction : String?
      fetch("REACTION")
    end

    # `ALL_REAC` as written.
    def all_reac : String?
      fetch("ALL_REAC")
    end

    # Reactions in `ALL_REAC` before `(other)`.
    def iubmb_reactions : Array(String)
      all_reac.try(&.sub(/;\s*\(other\).*/, "").split(/\s*;\s*/, remove_empty: true)) || [] of String
    end

    # Reactions in `ALL_REAC` after `(other)`.
    def kegg_reactions : Array(String)
      reac = all_reac || return [] of String
      return [] of String unless reac.includes?("(other)")
      reac.sub(/.*\(other\)\s*/, "").split(/\s*;\s*/, remove_empty: true)
    end

    def substrates : Array(String)
      semicolon_list("SUBSTRATE")
    end

    def products : Array(String)
      semicolon_list("PRODUCT")
    end

    def inhibitors : Array(String)
      semicolon_list("INHIBITOR")
    end

    def cofactors : Array(String)
      semicolon_list("COFACTOR")
    end

    def comment : String?
      fetch("COMMENT")
    end

    def pathways_as_strings : Array(String)
      field_lines("PATHWAY")
    end

    def orthologs_as_strings : Array(String)
      field_lines("ORTHOLOGY")
    end

    def genes_as_strings : Array(String)
      field_lines("GENES")
    end

    # Each line of `DISEASE`.
    def diseases : Array(String)
      field_lines("DISEASE")
    end

    # Each line of `MOTIF`.
    def motifs : Array(String)
      field_lines("MOTIF")
    end

    # PDB IDs in `STRUCTURES`, without the `PDB:` prefix.
    def structures : Array(String)
      fetch("STRUCTURES").try(&.sub(/\A(PDB: )*/, "").split) || [] of String
    end

    def dblinks_as_strings : Array(String)
      field_lines("DBLINKS")
    end
  end
end

Bio::FormatDetector.register(Bio::KEGG::ENZYME::FORMAT_NAME) { |head| Bio::KEGG::ENZYME.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::KEGG::ENZYME::FORMAT_NAME, Bio::KEGG::ENZYME)
