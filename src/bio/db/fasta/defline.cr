require "set"

module Bio
  # Parses the identifiers and description out of a FASTA definition line
  # (the header without, or with, its `>`).
  #
  # ```
  # rub = Bio::FastaDefline.new(">gi|671595|emb|CAA85678.1| rubisco large subunit [Perovskia abrotanoides]")
  # rub.entry_id    # => "gi|671595"
  # rub.gi          # => "671595"
  # rub.get("emb")  # => "CAA85678.1"
  # rub.acc_version # => "CAA85678.1"
  # rub.accession   # => "CAA85678"
  # rub.description # => "rubisco large subunit [Perovskia abrotanoides]"
  # rub.list_ids    # => [["gi", "671595"], ["emb", "CAA85678.1", nil], ["Perovskia abrotanoides"]]
  # ```
  #
  # The parser never rejects a header: text it does not recognize is kept as
  # the description, and `#to_s` gives back the header with runs of spaces
  # after the identifiers collapsed. It reads only what the header says; it
  # never looks anything up.
  #
  # ## Recognized variants
  #
  # A header can hold several deflines separated by Ctrl-A (`\x01`), as NCBI's
  # non-redundant databases write them. Each is read with the first of these
  # rules that matches; `#entry_id` comes from the first defline.
  #
  # | Variant | Example | Entry ID | Description |
  # | --- | --- | --- | --- |
  # | NCBI identifiers (`db\|id\|...`) | `gi\|671595\|emb\|CAA85678.1\| rubisco` | `gi\|671595` | `rubisco` |
  # | UniProtKB (`sp`, `tr`) | `sp\|P05100\|3MG1_ECOLI DNA-3-... OS=...` | `sp\|P05100\|3MG1_ECOLI` | `DNA-3-... OS=...` |
  # | ENA (`ENA\|accession\|version`) | `ENA\|MN908947\|MN908947.3 SARS-CoV-2` | `ENA\|MN908947\|MN908947.3` | `SARS-CoV-2` |
  # | Colon-separated (KEGG, `db:id`) | `sce:YBR160W  CDC28 [EC:2.7.1.-]` | `sce:YBR160W` | `CDC28 [EC:2.7.1.-]` |
  # | One word, then text | `NM_000546.6 Homo sapiens TP53` | `NM_000546.6` | `Homo sapiens TP53` |
  #
  # NCBI identifiers are read from left to right with `NSIDS`, which gives
  # the fields each database code takes (`gi|671595`, `emb|CAA85678.1|locus`,
  # `sp|accession|name`, `pdb|1ABC|A`, ...). The first token that is not a
  # known code ends the identifiers; it is kept as an uncontrolled ID (`ucid`),
  # and any tokens after it go to the start of the description. The entry ID
  # is the first database code with its fields.
  #
  # The description is also searched for:
  #
  # * EC numbers written `EC:1.2.3.4` (or with `-` for a field), listed as
  #   `["EC", "1.2.3.4"]`;
  # * after NCBI identifiers, bracketed text starting with a capital letter,
  #   such as an organism (`[Cavia]`), listed as a one-element ID and the
  #   first one returned by `get("organism")`;
  # * after colon-separated identifiers, bracketed `db:id` pairs and bracketed
  #   single uppercase words (`[SP:CC28_YEAST]`, `[X80034]`).
  #
  # Accessions come from the `accession` and `acc_version` fields (see
  # `#accessions`); ENA headers and a first word that is a versioned
  # INSDC or RefSeq accession (`NM_000546.6`, `MN908947.3`) give them too.
  # `#uniprot` splits a UniProtKB description into its `OS=`, `OX=`, `GN=`,
  # `PE=`, and `SV=` fields.
  #
  # Not recognized: UniRef and UniParc headers (read as one word and text),
  # PDB `>101M_1 mol:protein` headers (likewise), and NCBI's obsolete `bbs`
  # and `pat` variants beyond their listed fields.
  #
  # ## Differences from BioRuby
  #
  # The NCBI, colon, and one-word rules give the same `#entry_id`,
  # `#list_ids`, `#description`, `#id_strings`, `#words`, `#get`, and
  # `#get_by_type` results as BioRuby's `Bio::FastaDefline`. In addition, `ENA`
  # is a known code, `#accessions` has no duplicates and includes a versioned
  # accession given as the first word, and `#uniprot` is new. BioRuby's
  # `method_missing` lookups (`defline.sp`) are `get("sp")`. An empty header has
  # a `nil` entry ID and an empty description.
  class FastaDefline
    # The fields each NCBI database code takes, in order, from NCBI's
    # `formatdb` documentation and WU-BLAST, as listed by BioRuby, plus `ENA`.
    NSIDS = {
      # NCBI and WU-BLAST
      "gi"  => {"gi"},
      "gb"  => {"acc_version", "locus"},
      "emb" => {"acc_version", "locus"},
      "dbj" => {"acc_version", "locus"},
      "sp"  => {"accession", "entry_id"},
      "tr"  => {"accession", "entry_id"},
      "pdb" => {"entry_id", "chain"},
      "bbs" => {"number"},
      "gnl" => {"database", "entry_id"},
      "ref" => {"acc_version", "locus"},
      "lcl" => {"entry_id"},
      # WU-BLAST and NCBI
      "pir" => {"accession", "entry_id"},
      "prf" => {"accession", "entry_id"},
      "pat" => {"country", "number", "serial"},
      # WU-BLAST only
      "bbm" => {"number"},
      "gim" => {"number"},
      "gp"  => {"acc_version", "locus"},
      "oth" => {"accession", "name", "release"},
      "tpd" => {"accession", "name"},
      "tpe" => {"accession", "name"},
      "tpg" => {"accession", "name"},
      # RIKEN FANTOM
      "ri" => {"entry_id", "rearray_id", "len"},
      # European Nucleotide Archive browser downloads
      "ENA" => {"accession", "acc_version"},
    }

    # Words `#words` leaves out, compared case-insensitively.
    KILL_WORDS = Set{
      "an", "the", "this", "that",
      "is", "are", "were", "was", "be", "can", "may", "might",
      "as", "at", "by", "for", "in", "of", "on", "to", "with",
      "from", "and", "or", "not",
      "dna", "rna", "mrna", "cdna", "orf",
      "aa", "nt", "pct", "id", "ec", "sp", "subsp",
      "similar", "involved", "identical", "identity",
      "cds", "clone", "library", "contig", "contigs",
      "homolog", "homologue", "homologs", "homologous",
      "protein", "proteins", "gene", "genes",
      "product", "products", "sequence", "sequences",
      "strain", "strains", "region", "regions",
    }

    # Patterns of words `#words` leaves out by default: short numbers and
    # percentages, and ID-like words (`L3P`, `CC28_YEAST`), which
    # `#id_strings` collects instead.
    KILL_PATTERNS = [
      /\A\d{1,3}%?\z/,
      ID_LIKE_WORD,
      ID_WITH_UNDERSCORE,
    ]

    # :nodoc:
    ID_LIKE_WORD = /\A[A-Z][A-Za-z0-9_]*[0-9]+[A-Za-z0-9_]+\z/
    # :nodoc:
    ID_WITH_UNDERSCORE = /\A[A-Z][A-Z0-9]*_[A-Z0-9_]+\z/

    # :nodoc:
    NSID_LINE = /\A>?\s*((?:[^|\s]*\|)+\S+)\s*(.*)\z/
    # :nodoc:
    COLON_LINE = /\A>?\s*([a-zA-Z0-9]+:\S+)\s*(.*)\z/
    # :nodoc:
    WORD_LINE = /\A>?\s*(\S+)(?:\s+(.+))?\z/
    # :nodoc:
    EC_NUMBER = /EC:((:?[\-\d]+\.){3}(:?[\-\d]+))/i
    # :nodoc:
    BRACKETED = /\[([^\]]*)\]/
    # :nodoc:
    WORD_SEPARATORS = /[.,;:()\[\]{}<>"'`~\/|?!&@# \x00-\x1f\x7f]+/
    # :nodoc:
    # An INSDC or RefSeq accession with its version, such as `MN908947.3`,
    # `AAB29504.1`, `NM_000546.6`, or `NZ_CP012345.1`.
    VERSIONED_ACCESSION = /\A(?:[A-Z]{2}_[A-Z]{0,4}|[A-Z]{1,6})\d{5,}\.\d+\z/

    # One defline: how its identifiers are joined, the identifier groups, and
    # its description.
    private record Line, separator : String, groups : Array(Array(String?)), description : String

    # Every ID found, in header order. A list with a database code holds the
    # code and its fields (`nil` where a field is empty, as in `pir||I51898`);
    # a one-element list is an uncontrolled ID or bracketed text.
    getter list_ids : Array(Array(String?))

    # The identifier of the first defline: its first database code with its
    # fields (`gi|671595`), its `db:id`, or its first word. `nil` for an empty
    # header.
    getter entry_id : String?

    @lines = [] of Line
    @info = {} of String => String
    @versioned_accessions = [] of String

    # Parses *header*, with or without its leading `>`.
    def initialize(header : String)
      @list_ids = [] of Array(String?)
      @entry_id = nil
      # A bare `>` is an empty header, not an ID.
      return if header.lchop('>').blank?
      header.split('\u0001').each { |line| add_defline(line) }
    end

    # The header rebuilt from the parsed deflines, joined by `\x01`.
    # Whitespace between the identifiers and the description becomes one
    # space, and surrounding whitespace is dropped.
    def to_s(io : IO) : Nil
      @lines.each_with_index do |line, index|
        io << '\u0001' if index > 0
        ids = line.groups.join(line.separator, &.join(line.separator))
        io << "#{ids} #{line.description}".strip
      end
    end

    # The description of the first defline: the text after its identifiers.
    def description : String
      @lines.first?.try(&.description) || ""
    end

    # The description of every defline, in order.
    def descriptions : Array(String)
      @lines.map(&.description)
    end

    # Every ID-like string: the fields of `#list_ids`, one-element IDs made of
    # letters, digits, `.`, `-`, and `_`, then ID-like words of the
    # descriptions (`L3P`, `CC28_YEAST`) in sorted order.
    def id_strings : Array(String)
      strings = [] of String
      @list_ids.each do |ids|
        if ids.size >= 2
          ids.each(within: 1..) { |id| strings << id if id }
        elsif (id = ids.first) && id.matches?(/\A[A-Za-z0-9.\-_]+\z/)
          strings << id
        end
      end
      words(true, [] of Regex).each do |word|
        strings << word if word.matches?(ID_LIKE_WORD) || word.matches?(ID_WITH_UNDERSCORE)
      end
      strings
    end

    # The distinct words of all descriptions, sorted, without one-letter
    # words, `KILL_WORDS`, or words matching `KILL_PATTERNS`. Words are
    # split at whitespace and punctuation other than `-`, `_`, `=`, `+`, `*`,
    # `$`, and `%`, and leading `$*-+` and trailing `$*-=` are trimmed.
    # Words are lower-cased unless *case_sensitive*.
    def words(case_sensitive : Bool = false) : Array(String)
      words(case_sensitive, KILL_PATTERNS)
    end

    private def words(case_sensitive : Bool, kill_patterns : Array(Regex)) : Array(String)
      words = descriptions.join(' ').split(WORD_SEPARATORS).compact_map do |word|
        word = word.sub(/\A[$*\-+]+/, "").sub(/[$*\-=]+\z/, "")
        next if word.size <= 1 || KILL_WORDS.includes?(word.downcase)
        next if kill_patterns.any? { |pattern| word.matches?(pattern) }
        case_sensitive ? word : word.downcase
      end
      words.sort!.uniq!
    end

    # Returns the ID for database code *database*, or `nil`.
    #
    # The keys `"organism"` (first bracketed capitalized text), `"ec"` (the
    # first complete EC number, else the first one), and `"ucid"` (the first
    # uncontrolled ID) come first. Otherwise the first `#list_ids` entry for
    # *database* gives its only field, or of several fields the first
    # non-`nil` one of `acc_version`, `entry_id`, `locus`, `accession`, and
    # `number`, else the first non-`nil` field.
    #
    # ```
    # defline = Bio::FastaDefline.new("sce:YBR160W  CDC28 [EC:2.7.1.-] [SP:CC28_YEAST]")
    # defline.get("sce") # => "YBR160W"
    # defline.get("SP")  # => "CC28_YEAST"
    # defline.get("EC")  # => "2.7.1.-"
    # ```
    def get(database : String) : String?
      if value = @info[database]?
        return value
      end
      ids = @list_ids.find { |list| list.first == database } || return
      return ids.last if ids.size <= 2

      if fields = NSIDS[database]?
        {"acc_version", "entry_id", "locus", "accession", "number"}.each do |type|
          if (index = fields.index(type)) && (id = ids[index + 1]?)
            return id
          end
        end
      end
      ids.each(within: 1..) { |id| return id if id }
      nil
    end

    # Returns the field named *type* (`"accession"`, `"locus"`, ... see
    # `NSIDS`) of the first `#list_ids` entry whose database has that field,
    # even if the field is empty.
    def get_by_type(type : String) : String?
      @list_ids.each do |ids|
        if (fields = NSIDS[ids.first]?) && (index = fields.index(type))
          return ids[index + 1]?
        end
      end
      nil
    end

    # Returns every non-empty field named one of *types*, in `#list_ids`
    # order and, within an entry, in the order of *types*.
    def get_all_by_type(*types : String) : Array(String)
      found = [] of String
      @list_ids.each do |ids|
        fields = NSIDS[ids.first]? || next
        types.each do |type|
          if (index = fields.index(type)) && (id = ids[index + 1]?)
            found << id
          end
        end
      end
      found
    end

    # The first `locus` field, or `nil`.
    def locus : String?
      get_by_type("locus")
    end

    # The first NCBI GI number, or `nil`.
    def gi : String?
      get_by_type("gi")
    end

    # The first accession with its version (`CAA85678.1`), or `nil`: an
    # `acc_version` field, else a versioned accession given as the first word.
    def acc_version : String?
      get_by_type("acc_version") || @versioned_accessions.first?
    end

    # Every accession without its version, in header order and without
    # duplicates: the `accession` and `acc_version` fields, then versioned
    # accessions given as the first word.
    def accessions : Array(String)
      ids = get_all_by_type("accession", "acc_version")
      ids.concat(@versioned_accessions)
      ids.map!(&.sub(/\..*\z/, "")).uniq!
    end

    # The accession of `#acc_version` without its version, else the first of
    # `#accessions`, or `nil`.
    def accession : String?
      if version = acc_version
        version.split('.').first? || version
      else
        accessions.first?
      end
    end

    # The fields of a UniProtKB header
    # (`>sp|P05100|3MG1_ECOLI name OS=organism OX=taxon GN=gene PE=1 SV=1`),
    # or `nil` if the first defline does not start with `sp|` or `tr|` and both
    # IDs.
    def uniprot : UniProt?
      line = @lines.first? || return
      group = line.groups.first? || return
      database = group[0]? || return
      return unless database == "sp" || database == "tr"
      accession = group[1]? || return
      entry_name = group[2]? || return
      UniProt.parse(database, accession, entry_name, line.description)
    end

    # The parts of a UniProtKB FASTA header, as UniProt documents them.
    # Fields missing from the header are `nil`; isoform headers, for example,
    # have no `PE=` or `SV=`.
    #
    # ```
    # Bio::FastaDefline.new("sp|P04637|P53_HUMAN Cellular tumor antigen p53 OS=Homo sapiens OX=9606 GN=TP53 PE=1 SV=4").uniprot
    # # => Bio::FastaDefline::UniProt(reviewed: true, accession: "P04637", entry_name: "P53_HUMAN",
    # #      protein_name: "Cellular tumor antigen p53", organism: "Homo sapiens", taxonomy_id: "9606",
    # #      gene: "TP53", protein_existence: 1, sequence_version: 4)
    # ```
    record UniProt,
      # `true` for Swiss-Prot (`sp`), `false` for TrEMBL (`tr`).
      reviewed : Bool,
      accession : String,
      entry_name : String,
      # The text before the first field (`OS=`, ...).
      protein_name : String,
      organism : String? = nil,
      taxonomy_id : String? = nil,
      gene : String? = nil,
      # The protein existence level, 1 to 5.
      protein_existence : Int32? = nil,
      sequence_version : Int32? = nil do
      # :nodoc:
      FIELD = /(?:\A|\s)(OS|OX|GN|PE|SV)=/

      # :nodoc:
      def self.parse(database : String, accession : String, entry_name : String, description : String) : UniProt
        starts = [] of {String, Int32, Int32}
        description.scan(FIELD) do |match|
          starts << {match[1], match.begin(0), match.end(0)}
        end
        fields = {} of String => String
        starts.each_with_index do |(key, _, value_start), index|
          value_end = starts[index + 1]?.try(&.[1]) || description.size
          fields[key] ||= description[value_start...value_end].strip
        end
        name = description[0...(starts.first?.try(&.[1]) || description.size)].strip
        new(database == "sp", accession, entry_name, name, fields["OS"]?, fields["OX"]?, fields["GN"]?,
          fields["PE"]?.try(&.to_i?), fields["SV"]?.try(&.to_i?))
      end
    end

    private def add_defline(text : String) : Nil
      if match = NSID_LINE.match(text)
        line = add_ncbi_ids(match[1], match[2])
      elsif match = COLON_LINE.match(text)
        line = add_colon_ids(match[1], match[2])
      elsif match = WORD_LINE.match(text)
        word = match[1]
        description = match[2]? || ""
        @list_ids << [word.chomp('.')] of String?
        @versioned_accessions << word if word.matches?(VERSIONED_ACCESSION)
        add_ec_numbers(description)
        line = Line.new("", [[word] of String?], description)
      else
        add_ec_numbers(text)
        line = Line.new("", [[text] of String?], "")
      end
      @lines << line
      if @entry_id.nil? && (id = line.groups.first?.try(&.join(line.separator))) && !id.blank?
        @entry_id = id
      end
    end

    private def add_ncbi_ids(ids : String, description : String) : Line
      tokens = ids.split('|')
      # Like Ruby's String#split: trailing empty fields are dropped, then one
      # is kept for a trailing `|` (`emb|CAA85678.1|` has an empty locus).
      while tokens.last? == ""
        tokens.pop
      end
      tokens << "" if ids.ends_with?('|')
      groups = parse_nsids(tokens)
      description = "#{tokens.join('|')} #{description}" unless tokens.empty?
      add_ec_numbers(description)
      bracketed(description).each do |text|
        if !ec_number(text) && text.matches?(/\A[A-Z]/)
          @list_ids << [text] of String?
          @info["organism"] ||= text
        end
      end
      groups = [[ids] of String?] if groups.empty?
      Line.new("|", groups, description)
    end

    private def add_colon_ids(ids : String, description : String) : Line
      group = colon_ids(ids)
      add_ec_numbers(description)
      bracketed(description).each do |text|
        if !ec_number(text) && text.includes?(':')
          colon_ids(text)
        elsif match = text.match(/\A\s*([A-Z][A-Z0-9_.]+)\s*\z/)
          @list_ids << [match[1]] of String?
        end
      end
      Line.new(":", [group], description)
    end

    # Splits `db:id` at the first colon and lists it.
    private def colon_ids(text : String) : Array(String?)
      group = text.split(':', 2).map(&.as(String?))
      group << nil if group.size < 2
      @list_ids << group
      group
    end

    # Reads database codes and their fields from the front of *tokens*,
    # leaving the tokens that follow the identifiers.
    private def parse_nsids(tokens : Array(String)) : Array(Array(String?))
      groups = [] of Array(String?)
      while token = tokens.shift?
        if fields = NSIDS[token]?
          group = [token] of String?
          fields.size.times do
            break if tokens.empty?
            if NSIDS.has_key?(tokens.first)
              break
            end
            id = tokens.shift
            group << (id.empty? ? nil : id)
          end
          groups << group
        else
          unless token.empty?
            groups << [token] of String?
            @info["ucid"] ||= token
          end
          break
        end
      end
      @list_ids.concat(groups)
      groups
    end

    private def add_ec_numbers(text : String) : Nil
      text.scan(EC_NUMBER) do |match|
        number = match[1]
        @info["ec"] = number if (current = @info["ec"]?).nil? || current.includes?('-')
        @list_ids << ["EC", number] of String?
      end
    end

    private def ec_number(text : String) : String?
      text.scan(EC_NUMBER).last?.try(&.[1])
    end

    private def bracketed(text : String) : Array(String)
      text.scan(BRACKETED).map(&.[1])
    end
  end
end
