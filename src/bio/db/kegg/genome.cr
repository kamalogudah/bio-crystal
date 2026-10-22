require "./common"

module Bio::KEGG
  # One entry of KEGG GENOME: an organism's genome, with its taxonomy,
  # chromosomes, plasmids, statistics, and references.
  #
  # ```
  # genome = Bio::KEGG::GENOME.new(File.read("T00070.genome"))
  # genome.entry_id          # => "T00070"
  # genome.taxid             # => "TAX:176299"
  # genome.chromosomes.first # => {"CHROMOSOME" => "Circular", "SEQUENCE" => "RS:NC_003062", "LENGTH" => "2841580"}
  # genome.nalen             # => 5674258
  # ```
  #
  # `PLASMID` lines have a shorter tag column (`PLASMID  Ti; Circular`); the
  # tag is `PLASMID` and the rest of the line its value.
  #
  # ## Differences from BioRuby
  #
  # `#taxonomy`, `#chromosomes`, and `#plasmids` give `nil` or no entry for
  # what is missing (BioRuby: `""`). `#statistics` gives only the counts
  # present, as `Int64`s; `#nalen`, `#num_gene`, and `#num_rna` are `nil`
  # when absent (BioRuby: `0.0`).
  class GENOME < Entry
    include KEGG::Common::References

    FORMAT_NAME = "KEGG GENOME"

    def name : String?
      fetch("NAME")
    end

    def definition : String?
      fetch("DEFINITION")
    end

    # The same as `#definition`.
    def organism : String?
      definition
    end

    # `TAXONOMY` as `"taxid"` (the first line) and `"lineage"` (the `LINEAGE`
    # subfield); empty if the entry has no `TAXONOMY`.
    def taxonomy : Hash(String, String)
      text = get("TAXONOMY") || return {} of String => String
      taxid, lineage = subfields(text) + ["", ""]
      {"taxid" => joined(taxid), "lineage" => joined(lineage)}
    end

    def taxid : String?
      taxonomy["taxid"]?.presence
    end

    def lineage : String?
      taxonomy["lineage"]?.presence
    end

    def data_source : String?
      fetch("DATA_SOURCE")
    end

    # `ORIGINAL_DB` as one line.
    def original_db : String?
      fetch("ORIGINAL_DB")
    end

    # Each line of `ORIGINAL_DB`.
    def original_databases : Array(String)
      field_lines("ORIGINAL_DB")
    end

    def disease : String?
      fetch("DISEASE")
    end

    def comment : String?
      fetch("COMMENT")
    end

    # Each `CHROMOSOME` field as a hash from subfield tag (`"CHROMOSOME"`,
    # `"SEQUENCE"`, `"LENGTH"`, ...) to its value.
    def chromosomes : Array(Hash(String, String))
      fields("CHROMOSOME").map { |text| subfield_hash(text) }
    end

    # Each `PLASMID` field, as `#chromosomes`.
    def plasmids : Array(Hash(String, String))
      fields("PLASMID").map { |text| subfield_hash(text) }
    end

    # Counts from `STATISTICS`: `"num_nuc"` (nucleotides), `"num_gene"`
    # (protein genes), and `"num_rna"` (RNA genes), for those present.
    def statistics : Hash(String, Int64)
      hash = {} of String => Int64
      get("STATISTICS").try &.each_line do |line|
        if match = line.match(/nucleotides:\s+(\d+)/)
          hash["num_nuc"] = match[1].to_i64
        elsif match = line.match(/protein genes:\s+(\d+)/)
          hash["num_gene"] = match[1].to_i64
        elsif match = line.match(/RNA genes:\s+(\d+)/)
          hash["num_rna"] = match[1].to_i64
        end
      end
      hash
    end

    # The number of nucleotides.
    def nalen : Int64?
      statistics["num_nuc"]?
    end

    # The same as `#nalen`.
    def length : Int64?
      nalen
    end

    def num_gene : Int64?
      statistics["num_gene"]?
    end

    def num_rna : Int64?
      statistics["num_rna"]?
    end

    protected def tag_get(line : String) : String
      line.starts_with?(/PLASMID\s/) ? "PLASMID" : super
    end

    protected def tag_cut(line : String) : String
      if match = line.match(/\APLASMID\s+/)
        match.post_match.chomp
      else
        super
      end
    end

    private def subfield_hash(text : String) : Hash(String, String)
      subfields(text).to_h { |part| {tag_get(part), joined(part)} }
    end

    # A subfield's lines without their tag column, joined with single spaces.
    private def joined(part : String) : String
      part.lines.map { |line| tag_cut(line) }.join(' ').split.join(' ')
    end
  end
end

Bio::FormatDetector.register(Bio::KEGG::GENOME::FORMAT_NAME) { |head| Bio::KEGG::GENOME.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::KEGG::GENOME::FORMAT_NAME, Bio::KEGG::GENOME)
