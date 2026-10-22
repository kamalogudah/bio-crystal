require "./common"

module Bio::KEGG
  # One entry of KEGG REACTION: a reaction with its equation, reactant
  # pairs, enzymes, pathways, and orthologs.
  #
  # ```
  # reaction = Bio::KEGG::REACTION.new(File.read("R00006.reaction"))
  # reaction.equation # => "C00900 + C00011 <=> 2 C00022"
  # reaction.rpairs   # => {"RP00440" => {"C00022_C00900", "main"}, ...}
  # reaction.enzymes  # => ["2.2.1.6"]
  # ```
  #
  # ## Differences from BioRuby
  #
  # `#rpairs_as_hash` values are tuples `{name, type}` instead of arrays,
  # with `nil` for a missing part.
  class REACTION < Entry
    include KEGG::Common::PathwaysAsHash
    include KEGG::Common::OrthologsAsHash

    FORMAT_NAME = "KEGG REACTION"

    def name : String?
      fetch("NAME")
    end

    def definition : String?
      fetch("DEFINITION")
    end

    # The reaction in compound IDs.
    def equation : String?
      fetch("EQUATION")
    end

    def rpairs_as_strings : Array(String)
      field_lines("RPAIR")
    end

    # `RPAIR` lines (`"RP: RP00440  C00022_C00900 main"`) as a hash from
    # reactant pair ID to its compound pair and type.
    def rpairs_as_hash : Hash(String, {String?, String?})
      rpairs_as_strings.each_with_object({} of String => {String?, String?}) do |line, hash|
        words = line.split
        words.shift if words.first?.try(&.ends_with?(':'))
        id = words[0]? || next
        hash[id] = {words[1]?, words[2]?}
      end
    end

    # The same as `#rpairs_as_hash`.
    def rpairs : Hash(String, {String?, String?})
      rpairs_as_hash
    end

    # Every word of `RPAIR`.
    def rpairs_as_tokens : Array(String)
      word_list("RPAIR")
    end

    def pathways_as_strings : Array(String)
      field_lines("PATHWAY")
    end

    # EC numbers in `ENZYME`.
    def enzymes : Array(String)
      word_list("ENZYME")
    end

    def orthologs_as_strings : Array(String)
      field_lines("ORTHOLOGY")
    end
  end
end

Bio::FormatDetector.register(Bio::KEGG::REACTION::FORMAT_NAME) { |head| Bio::KEGG::REACTION.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::KEGG::REACTION::FORMAT_NAME, Bio::KEGG::REACTION)
