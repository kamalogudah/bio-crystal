require "./common"

module Bio::KEGG
  # One entry of KEGG COMPOUND: a small molecule with its names, formula,
  # mass, reactions, enzymes, pathways, links, and KCF structure.
  #
  # ```
  # compound = Bio::KEGG::COMPOUND.new(File.read("C00025.compound"))
  # compound.name    # => "L-Glutamate"
  # compound.formula # => "C5H9NO4"
  # compound.mass    # => 147.0532
  # ```
  #
  # ## Differences from BioRuby
  #
  # `#mass` is `nil` without a `MASS` field (BioRuby: `0.0`). `#kcf` is
  # `nil` when there is neither `ATOM` nor `BOND`.
  class COMPOUND < Entry
    include KEGG::Common::DblinksAsHash
    include KEGG::Common::PathwaysAsHash

    FORMAT_NAME = "KEGG COMPOUND"

    # `NAME` split at `;`.
    def names : Array(String)
      semicolon_list("NAME")
    end

    def name : String?
      names.first?
    end

    # The same as `#name`.
    def definition : String?
      name
    end

    def formula : String?
      fetch("FORMULA")
    end

    # `MASS` (or `EXACT_MASS` in newer entries) as a number.
    def mass : Float64?
      (fetch("MASS") || fetch("EXACT_MASS")).try(&.to_f?)
    end

    def remark : String?
      fetch("REMARK")
    end

    def comment : String?
      fetch("COMMENT")
    end

    # Glycan IDs in `GLYCAN`.
    def glycans : Array(String)
      word_list("GLYCAN")
    end

    # Reaction IDs in `REACTION`.
    def reactions : Array(String)
      word_list("REACTION")
    end

    # Reactant pair IDs in `RPAIR`.
    def rpairs : Array(String)
      word_list("RPAIR")
    end

    def pathways_as_strings : Array(String)
      field_lines("PATHWAY")
    end

    # EC numbers in `ENZYME`. Old entries write each with a name in
    # brackets, which is kept (`"1.4.1.2 (D)"`).
    def enzymes : Array(String)
      KEGG::Common.enzymes(fetch("ENZYME"))
    end

    def dblinks_as_strings : Array(String)
      field_lines("DBLINKS")
    end

    # The structure in KEGG Chemical Function format: the `ATOM` and `BOND`
    # fields as written.
    def kcf : String?
      [get("ATOM"), get("BOND")].compact.join.presence
    end
  end
end

Bio::FormatDetector.register(Bio::KEGG::COMPOUND::FORMAT_NAME) { |head| Bio::KEGG::COMPOUND.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::KEGG::COMPOUND::FORMAT_NAME, Bio::KEGG::COMPOUND)
