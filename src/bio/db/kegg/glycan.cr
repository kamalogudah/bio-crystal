require "./common"

module Bio::KEGG
  # One entry of KEGG GLYCAN: a carbohydrate structure with its composition,
  # mass, class, reactions, enzymes, references, links, and KCF structure.
  #
  # ```
  # glycan = Bio::KEGG::GLYCAN.new(File.read("G00024.glycan"))
  # glycan.composition      # => {"Fuc" => 1, "Gal" => 2, "GlcNAc" => 3, ...}
  # glycan.mass             # => 1599.4
  # glycan.references.first # => "1 [PMID:12345678] Doe J. Title. Journal 1:2-3 (2001)"
  # ```
  #
  # ## Differences from BioRuby
  #
  # `#mass` is `nil` without a number in `MASS` (BioRuby: `0.0`), and `#kcf`
  # is `nil` when there is neither `NODE` nor `EDGE`.
  class GLYCAN < Entry
    include KEGG::Common::DblinksAsHash
    include KEGG::Common::PathwaysAsHash
    include KEGG::Common::OrthologsAsHash

    FORMAT_NAME = "KEGG GLYCAN"

    def name : String?
      fetch("NAME")
    end

    # The same as `#name`.
    def definition : String?
      name
    end

    # `COMPOSITION` (`"(Gal)2 (GlcNAc)3"`) as a hash from residue to count.
    def composition : Hash(String, Int32)
      text = fetch("COMPOSITION") || return {} of String => Int32
      text.scan(/\((\S+)\)(\d+)/).to_h { |match| {match[1], match[2].to_i} }
    end

    # The first number in `MASS`.
    def mass : Float64?
      fetch("MASS").try(&.[/[\d.]+/]?).try(&.to_f?)
    end

    # `CLASS` as one line.
    def keggclass : String?
      fetch("CLASS")
    end

    # Compound IDs in `COMPOUND`.
    def compounds : Array(String)
      word_list("COMPOUND")
    end

    # Reaction IDs in `REACTION`.
    def reactions : Array(String)
      word_list("REACTION")
    end

    def pathways_as_strings : Array(String)
      field_lines("PATHWAY")
    end

    # EC numbers in `ENZYME`, as `COMPOUND#enzymes`.
    def enzymes : Array(String)
      KEGG::Common.enzymes(fetch("ENZYME"))
    end

    def orthologs_as_strings : Array(String)
      field_lines("ORTHOLOGY")
    end

    def comment : String?
      fetch("COMMENT")
    end

    def remark : String?
      fetch("REMARK")
    end

    # Each reference in `REFERENCE` as one line: a line starting
    # `<number> [PMID` starts one, and other lines continue it.
    def references : Array(String)
      field_lines("REFERENCE").each_with_object([] of String) do |line, refs|
        if refs.empty? || line.matches?(/\A\d+\s+\[PMID/)
          refs << line
        else
          refs[-1] = "#{refs[-1]} #{line.strip}"
        end
      end
    end

    def dblinks_as_strings : Array(String)
      field_lines("DBLINKS")
    end

    # The structure in KEGG Chemical Function format: the `NODE` and `EDGE`
    # fields as written.
    def kcf : String?
      [get("NODE"), get("EDGE")].compact.join.presence
    end
  end
end

Bio::FormatDetector.register(Bio::KEGG::GLYCAN::FORMAT_NAME) { |head| Bio::KEGG::GLYCAN.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::KEGG::GLYCAN::FORMAT_NAME, Bio::KEGG::GLYCAN)
