require "./common"

module Bio::KEGG
  # One entry of KEGG DRUG: a drug with its names, formula, mass, activity,
  # products, pathways, links, and KCF structure.
  #
  # ```
  # drug = Bio::KEGG::DRUG.new(File.read("D00063.drug"))
  # drug.names    # => ["Tobramycin (JP15/USP)", "TOB", "Tobracin (TN)", "Tobrex (TN)"]
  # drug.mass     # => 467.2585
  # drug.products # => ["TOBI (Novartis Pharma) ...", ...]
  # ```
  #
  # ## Differences from BioRuby
  #
  # `#mass` is `nil` without a `MASS` field (BioRuby: `0.0`), and `#kcf` is
  # `nil` when there is neither `ATOM` nor `BOND`.
  class DRUG < Entry
    include KEGG::Common::DblinksAsHash
    include KEGG::Common::PathwaysAsHash

    FORMAT_NAME = "KEGG DRUG"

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

    def activity : String?
      fetch("ACTIVITY")
    end

    def remark : String?
      fetch("REMARK")
    end

    def comment : String?
      fetch("COMMENT")
    end

    def pathways_as_strings : Array(String)
      field_lines("PATHWAY")
    end

    def dblinks_as_strings : Array(String)
      field_lines("DBLINKS")
    end

    # Each line of `PRODUCTS`, with continuation lines joined.
    def products : Array(String)
      field_lines("PRODUCTS")
    end

    # The structure in KEGG Chemical Function format: the `ATOM` and `BOND`
    # fields as written.
    def kcf : String?
      [get("ATOM"), get("BOND")].compact.join.presence
    end
  end
end

Bio::FormatDetector.register(Bio::KEGG::DRUG::FORMAT_NAME) { |head| Bio::KEGG::DRUG.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::KEGG::DRUG::FORMAT_NAME, Bio::KEGG::DRUG)
