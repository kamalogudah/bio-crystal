require "../../location"
require "./common"

module Bio::KEGG
  # One entry of KEGG GENES: a gene of one organism, with its orthology,
  # pathways, position, motifs, links, and sequences.
  #
  # ```
  # gene = Bio::KEGG::GENES.new(File.read("b0529.gene"))
  # gene.entry_id  # => "b0529"
  # gene.division  # => "CDS"
  # gene.names     # => ["folD", "ads"]
  # gene.eclinks   # => ["1.5.1.5", "3.5.4.9"]
  # gene.locations # => Bio::Locations of "complement(556098..556964)"
  # gene.aaseq.seq # => "MAAKIIDG..."
  # ```
  #
  # `#to_biosequence` gives the nucleotide sequence, or the amino acid
  # sequence when there is none, with the entry ID, definition, and links.
  #
  # ## Differences from BioRuby
  #
  # `#entry` splits the `ENTRY` line at whitespace instead of at fixed
  # columns. `#codon_usage` keys are lowercase codons as in BioRuby, with
  # `Int32` counts; an entry without `CODON_USAGE` gives an empty hash.
  # `#aalen` and `#ntlen` are `nil` without a sequence (BioRuby: `0`).
  class GENES < Entry
    include KEGG::Common::DblinksAsHash
    include KEGG::Common::PathwaysAsHash
    include KEGG::Common::OrthologsAsHash
    include KEGG::Common::DiseasesAsHash

    FORMAT_NAME = "KEGG GENES"

    # The `ENTRY` line split into `"id"`, `"division"` (the gene type, such
    # as `"CDS"`), and `"organism"`; empty if the entry has no `ENTRY`.
    def entry_hash : Hash(String, String)
      words = entry.try(&.split(limit: 3)) || return {} of String => String
      {"id" => words[0]? || "", "division" => words[1]? || "", "organism" => words[2]? || ""}
    end

    # The gene type, such as `"CDS"` or `"tRNA"`.
    def division : String?
      entry_hash["division"]?.presence
    end

    # The organism column of `ENTRY` (`"E.coli"` or a genome ID such as
    # `"T00007"`).
    def organism : String?
      entry_hash["organism"]?.presence
    end

    # `NAME` as written: gene names separated by `, `.
    def name : String?
      fetch("NAME")
    end

    # The gene names.
    def names_as_array : Array(String)
      name.try(&.split(", ")) || [] of String
    end

    # The same as `#names_as_array`.
    def names : Array(String)
      names_as_array
    end

    # The same as `#names_as_array`.
    def genes : Array(String)
      names_as_array
    end

    # The first gene name.
    def gene : String?
      names_as_array.first?
    end

    def definition : String?
      fetch("DEFINITION")
    end

    # EC numbers in the definition, from `[EC:...]` or `(EC:...)`.
    def eclinks : Array(String)
      text = definition || return [] of String
      list = text.match(/\[EC:([^\]]+)\]/).try(&.[1]) || text.match(/\(EC:([^)]+)\)/).try(&.[1])
      list.try(&.split) || [] of String
    end

    def orthologs_as_strings : Array(String)
      field_lines("ORTHOLOGY")
    end

    # `PATHWAY` as one line.
    def pathway : String?
      fetch("PATHWAY")
    end

    def pathways_as_strings : Array(String)
      field_lines("PATHWAY")
    end

    def networks_as_strings : Array(String)
      field_lines("NETWORK")
    end

    def diseases_as_strings : Array(String)
      field_lines("DISEASE")
    end

    def drug_targets_as_strings : Array(String)
      field_lines("DRUG_TARGET")
    end

    # `CLASS` as one line.
    def keggclass : String?
      fetch("CLASS")
    end

    # Each class in `CLASS`, without the `[PATH:...]` link that ends it.
    def keggclasses : Array(String)
      keggclass.try(&.gsub(/ \[[^\]]+/, "").split(/\] ?/, remove_empty: true)) || [] of String
    end

    # `POSITION` without whitespace, such as `"complement(556098..556964)"`
    # or `"1:complement(1..9)"` with a chromosome.
    def position : String?
      fetch("POSITION").try(&.delete(&.ascii_whitespace?))
    end

    # The chromosome before `:` in `#position`, or the whole position when it
    # has no range.
    def chromosome : String?
      pos = position || return
      if pos.includes?(':')
        pos.split(':', 2).first
      elsif !pos.includes?("..")
        pos
      end
    end

    # `#position` without the chromosome: a GenBank location.
    def gbposition : String?
      position.try(&.sub(/\A.*?:/, ""))
    end

    # `#gbposition` parsed as `Bio::Locations`. Raises `Bio::LocationError`
    # if it is not a valid location.
    def locations : Locations?
      gbposition.try { |pos| Locations.parse(pos) }
    end

    def motifs_as_strings : Array(String)
      field_lines("MOTIF")
    end

    # `MOTIF` as a hash from database to motif IDs; lines without a
    # `database:` prefix continue the previous database.
    def motifs_as_hash : Hash(String, Array(String))
      hash = {} of String => Array(String)
      db = ""
      motifs_as_strings.each do |line|
        text = line
        if line.matches?(/\A\S+:/)
          db, _, text = line.partition(':')
        end
        (hash[db] ||= [] of String).concat(text.split)
      end
      hash
    end

    # The same as `#motifs_as_hash`.
    def motifs : Hash(String, Array(String))
      motifs_as_hash
    end

    # The same as `#motifs_as_hash`.
    def motif : Hash(String, Array(String))
      motifs_as_hash
    end

    def dblinks_as_strings : Array(String)
      field_lines("DBLINKS")
    end

    # PDB IDs in `STRUCTURE`, without the `PDB:` prefix.
    def structure : Array(String)
      fetch("STRUCTURE").try(&.sub(/\A(PDB: )*/, "").split) || [] of String
    end

    # The same as `#structure`.
    def structures : Array(String)
      structure
    end

    # `CODON_USAGE` as a hash from lowercase codon (`"ttt"`, `"ttc"`, ...,
    # in `tcag` order) to count.
    def codon_usage : Hash(String, Int32)
      list = cu_list
      hash = {} of String => Int32
      return hash if list.empty?
      bases = "tcag"
      bases.each_char_with_index do |first, i|
        bases.each_char_with_index do |second, j|
          bases.each_char_with_index do |third, k|
            list[i * 16 + j * 4 + k]?.try { |count| hash["#{first}#{second}#{third}"] = count }
          end
        end
      end
      hash
    end

    # The count of codon *codon* in `CODON_USAGE`, or `nil`.
    def codon_usage(codon : String) : Int32?
      codon_usage[codon.downcase]?
    end

    # `CODON_USAGE` counts in order: every four-column group after the tag
    # column on the lines after the first.
    def cu_list : Array(Int32)
      text = get("CODON_USAGE") || return [] of Int32
      text.lines.skip(1).flat_map do |line|
        data = line.size > 11 ? line[11..] : ""
        data.scan(/..../).map(&.[0].strip.to_i)
      end
    end

    # The amino acid sequence in `AASEQ`.
    def aaseq : Sequence::AA
      Sequence::AA.new(fetch("AASEQ", skip: 1) || "")
    end

    # The length written on the `AASEQ` line.
    def aalen : Int32?
      fetch("AASEQ").try(&.[/\d+/]?).try(&.to_i?)
    end

    # The nucleotide sequence in `NTSEQ`.
    def ntseq : Sequence::NA
      Sequence::NA.new(fetch("NTSEQ", skip: 1) || "")
    end

    # The same as `#ntseq`.
    def naseq : Sequence::NA
      ntseq
    end

    # The length written on the `NTSEQ` line.
    def ntlen : Int32?
      fetch("NTSEQ").try(&.[/\d+/]?).try(&.to_i?)
    end

    # The same as `#ntlen`.
    def nalen : Int32?
      ntlen
    end

    def to_biosequence : Sequence
      residues = exists?("NTSEQ") ? ntseq.seq : aaseq.seq
      links = dblinks_as_hash.flat_map { |db, ids| ids.map { |id| Sequence::DBLink.new(db, id) } }
      Sequence.new(residues, entry_id: entry_id, definition: definition, dblinks: links,
        molecule_type: exists?("NTSEQ") ? "DNA" : (exists?("AASEQ") ? "protein" : nil))
    end
  end
end

Bio::FormatDetector.register(Bio::KEGG::GENES::FORMAT_NAME) { |head| Bio::KEGG::GENES.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::KEGG::GENES::FORMAT_NAME, Bio::KEGG::GENES)
