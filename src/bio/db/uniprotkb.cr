require "log"
require "../db"
require "../errors"
require "../format_detector"
require "../io/flat_file"
require "../sequence"
require "./tagged"
require "./fasta"
require "./insdc/feature_table"
require "./embl/common"

module Bio
  # One UniProtKB entry (Swiss-Prot or TrEMBL): the protein flat-file
  # format of UniProt, which shares EMBL's line codes.
  #
  # ```
  # Bio::FlatFile.open(Bio::UniProtKB, "uniprot_sprot.dat.gz") do |file|
  #   file.each do |entry|
  #     entry.entry_id     # => "1A_AMVLE"
  #     entry.accession    # => "P03589"
  #     entry.protein_name # => "Replication protein 1a"
  #     entry.gene_names   # => [nil]
  #     entry.ox           # => {"NCBI_TaxID" => ["12322"]}
  #     entry.to_biosequence.output(:fasta)
  #   end
  # end
  # ```
  #
  # Entries are read one at a time from any `IO`, so memory is bounded by
  # the largest entry. `Bio::SPTR`, `Bio::SwissProt`, `Bio::TrEMBL`, and
  # `Bio::UniProt` are aliases of this class, as BioRuby makes (or
  # deprecates) them: Swiss-Prot and TrEMBL entries have the same layout,
  # told apart by `#data_class` (`"Reviewed"` or `"Unreviewed"`).
  #
  # ## Fields
  #
  # Every supported field is parsed when the entry is created, so malformed
  # input raises there. The method names are BioRuby's.
  #
  # | Line | Methods |
  # | --- | --- |
  # | `ID` | `#id_line` (`IdLine`), `#entry_id`, `#data_class`, `#molecule_type` (before release 9.0), `#sequence_length` |
  # | `AC` | `#accessions`, `#accession` |
  # | `DT` | `#dt`, `#date_created`, `#date_sequence`, `#date_modified`, `#sequence_version`, `#entry_version`, `#release_created`, `#release_modified` |
  # | `DE` | `#definition`, `#de` (`ProteinName`s), `#protein_name`, `#synonyms`, `#flags` |
  # | `GN` | `#gn` (`Gene`s), `#gene_names`, `#gene_name` |
  # | `OS`, `OG`, `OC` | `#species`, `#os`, `#organelle`, `#classification` |
  # | `OX`, `OH` | `#ox`, `#oh` (`Host`s) |
  # | `RN` ... `RL` | `#references` (`Bio::Reference`) |
  # | `CC` | `#comment` (the text), `#cc` (by topic), `#cc(topic)` |
  # | `DR` | `#dblinks`, `#dr` (grouped) |
  # | `PE` | `#protein_existence`, `#pe` |
  # | `KW` | `#keywords` |
  # | `FT` | `#features` (`Bio::Feature`) |
  # | `SQ` | `#seq`, `#aaseq`, `#sq_length`, `#molecular_weight`, `#crc64` |
  #
  # Evidence tags (`{ECO:0000255|HAMAP-Rule:MF_04099}`) are removed from
  # every parsed value; the text accessors (`get`, `fetch`, `#comment`)
  # keep them. Lines with no method here (`OH` aside, these are rare) are
  # kept as text.
  #
  # ### Not supported
  #
  # These BioRuby features are not ported; the text stays reachable through
  # `get`, `fetch`, and `#cc(topic)`:
  #
  # * the structured readers of individual comment topics (`ALTERNATIVE
  #   PRODUCTS`, `INTERACTION`, `MASS SPECTROMETRY`, `DATABASE`, `WEB
  #   RESOURCE`, ...): `#cc(topic)` gives each block's text;
  # * the evidence tags as separate values (`RN_Evidence`, `OX` `_Evidence`,
  #   the third item of a `DE` pair, ...);
  # * the `HI` line (`hi`), the `diff` of variant features, and the
  #   `ft(key)` hash keyed by feature (use `features.select`);
  # * `RC` tokens (`STRAIN`, `TISSUE`, ...) as hashes: the `RC` text is the
  #   reference's single comment;
  # * a writer: records convert with `#to_biosequence` and can be written as
  #   FASTA, GenBank (GenPept), or EMBL, but not as UniProtKB.
  #
  # ### References
  #
  # As in `Bio::EMBL`, except that `RX   PubMed=...; DOI=...;` is read, and
  # `RP` (the scope, such as `"NUCLEOTIDE SEQUENCE [GENOMIC RNA]"`, without
  # its final `.`) is kept as `sequence_position`.
  #
  # ### Feature table
  #
  # Since release 2019_11 `FT` lines have the INSDC layout (key at column 6,
  # location and qualifiers at column 22) and are read as in `Bio::GenBank`;
  # a location such as `?..10` or `P12345:1..10` is kept as written. Earlier
  # entries have the key, `FROM`, and `TO` in columns and a description;
  # they read as a feature at `FROM..TO` (or `FROM` when both are equal)
  # with a quoted `/note` holding the description and an `/id` holding any
  # `/FTId=`. The layout is chosen by the first `FT` line: a key followed by
  # one location, or by two positions.
  #
  # ## Errors
  #
  # Malformed input raises `Bio::ParseError` with the format
  # (`"UniProtKB"`), the line number and byte offset, and the entry ID once
  # the `ID` line is read. With `lenient: true` each is logged to `Log`
  # (source `bio.uniprotkb`) and recovered from. The cases shared with
  # `Bio::EMBL` (`ID` placement, references, `DR`, the feature table,
  # sequence bytes, and lengths) recover as it documents; besides them:
  #
  # | Malformed input | Strict | Lenient |
  # | --- | --- | --- |
  # | Bytes that are not valid UTF-8 | raises | replaces each with U+FFFD |
  # | An `ID` line that is not `ID   name class; [type;] n AA.` | raises | keeps the fields it could read |
  # | A `DT` line without a date or of an unknown kind | raises | ignores the line |
  # | A `DE` line that is not a category, `Flags:`, or `name=value` | raises | ignores the line |
  # | An `OH` line that is not `NCBI_TaxID=n; name.` | raises | skips the host |
  # | A comment block without `-!- TOPIC:` | raises | leaves it out of `#cc` |
  # | An old-layout `FT` line without a key and two positions | raises | skips the line |
  # | An `SQ` line that is not `SEQUENCE n AA; n MW; crc CRC64;` | raises | ignores the counts |
  # | A sequence line ending with a number (EMBL layout) | raises | drops the digits |
  #
  # ## Conversion
  #
  # `#to_biosequence` gives a `Bio::Sequence` with `seq`, `entry_id`,
  # `definition` (the `DE` text without evidence tags), `molecule_type`
  # `"protein"`, `data_class`, `date_created`, `date_modified` (the last
  # annotation change), `release_created` and `release_modified` (entries
  # before release 7.0), `sequence_version`, `entry_version`,
  # `primary_accession`, `secondary_accessions`, `id_namespace`
  # (`"UniProtKB"`), `keywords`, `species`, `classification`, `organelle`,
  # `comments` (the `CC` text), `references`, `dblinks` (each `DR` line,
  # every `;`-separated field after the identifier a secondary identifier),
  # and `features`.
  #
  # ## Detection
  #
  # Requiring this file registers `"UniProtKB"` (an `ID` line whose length
  # is in `AA`) with `Bio::FormatDetector` and this class with
  # `Bio::FlatFile::AutoDetect`.
  class UniProtKB < EMBLDB
    include EMBLDB::Common

    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "UniProtKB"

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.uniprotkb")

    # The `ID` line: entry name, data class, the molecule type of entries
    # before release 9.0 (`"PRT"`), and the length in amino acids.
    record IdLine, entry_id : String? = nil, data_class : String? = nil, molecule_type : String? = nil,
      length : Int64? = nil

    # One `RecName`, `AltName`, or `SubName` of the `DE` lines: its
    # category, its `name=value` pairs in order (`{"Full", "..."}`,
    # `{"EC", "3.6.4.-"}`), and the `Includes` or `Contains` section it is
    # in (`nil` for the entry's own names).
    record ProteinName, category : String, names : Slice({String, String}), section : String?

    # One gene of the `GN` lines.
    record Gene, name : String?, synonyms : Slice(String), loci : Slice(String), orfs : Slice(String)

    # One `OH` line: the host's NCBI taxonomy ID and name.
    record Host, taxonomy_id : String, name : String?

    # :nodoc:
    DATE = /\A(\d{1,2}-[A-Z]{3}-\d{4})[,\s]\s*(.*)\z/

    # Position of the entry in the input it was read from.
    getter line_number : Int64
    getter byte_offset : Int64

    # The parsed `ID` line.
    getter id_line : IdLine = IdLine.new

    # The `DT` lines without their line code, by kind: `"created"`,
    # `"sequence"`, and `"annotation"`.
    getter dt = {} of String => String

    getter date_created : String?

    # The date of the last sequence change.
    getter date_sequence : String?

    # The date of the last annotation change.
    getter date_modified : String?

    # The releases of entries before UniProtKB release 7.0, whose `DT` lines
    # give them (`Rel. 48`).
    getter release_created : String?
    getter release_modified : String?

    getter sequence_version : Int32?
    getter entry_version : Int32?

    # The `DE` names, or empty for the layout before release 14.0.
    getter de : Slice(ProteinName) = Slice(ProteinName).empty

    # The `Flags:` of the `DE` lines, such as `"Fragment"`.
    getter flags : Slice(String) = Slice(String).empty

    # The `GN` genes, in order.
    getter gn : Slice(Gene) = Slice(Gene).empty

    # The `OX` cross-references by database: `{"NCBI_TaxID" => ["9606"]}`.
    getter ox = {} of String => Array(String)

    # The `OH` hosts, in order.
    getter oh : Slice(Host) = Slice(Host).empty

    # The comment blocks by topic, each block's text with whitespace
    # collapsed, without the copyright notice.
    getter cc = {} of String => Array(String)

    # The length on the `SQ` line.
    getter sq_length : Int64?

    # The molecular weight on the `SQ` line, in daltons.
    getter molecular_weight : Int64?

    # The CRC64 checksum on the `SQ` line, as written.
    getter crc64 : String?

    # Parses *entry*, the text of one UniProtKB entry. *line_number* and
    # *byte_offset* are its position in a larger input, for errors.
    #
    # Raises `Bio::ParseError` if *entry* is malformed (see "Errors"), or
    # logs and recovers with *lenient*.
    def initialize(entry : String, *, lenient : Bool = false, line_number : Int64 = 1_i64,
                   byte_offset : Int64 = 0_i64)
      @line_number = line_number
      @byte_offset = byte_offset
      entry = TaggedFields.checked_encoding(entry, format: FORMAT_NAME, line_number: line_number,
        byte_offset: byte_offset, lenient: lenient, log: Log)
      super(entry, TAG_SIZE, format: FORMAT_NAME, line_number: line_number, byte_offset: byte_offset)
      parse_common(lenient)
      parse_dates
      parse_description
      parse_genes
      parse_ox
      parse_hosts
      parse_topics
      parse_sequence.try { |(text, at_line, at_offset)| parse_sq_header(text, at_line, at_offset) }
      check_length(@id_line.length, "ID", @id_line_number, @id_offset)
    end

    # A splitter that cuts input at `ID` lines and `//` terminators.
    def self.flat_file_splitter : FlatFile::Splitter
      FlatFile::Delimited.new(FORMAT_NAME, header: "ID ", terminator: "//", log: Log)
    end

    # Parses one raw entry.
    def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : UniProtKB
      new(entry.to_s, lenient: lenient, line_number: entry.line_number, byte_offset: entry.byte_offset)
    end

    def format_name : String
      FORMAT_NAME
    end

    private def log : ::Log
      Log
    end

    private def dr_link(text : String) : Sequence::DBLink
      Sequence::DBLink.parse_uniprot_dr_line(text)
    end

    private def numbered_sequence? : Bool
      false
    end

    private def uniprot? : Bool
      true
    end

    # The entry name, for example `"P53_HUMAN"`.
    def entry_id : String?
      @id_line.entry_id
    end

    # :ditto:
    def entry_name : String?
      entry_id
    end

    # :ditto:
    def entry : String?
      entry_id
    end

    # `"Reviewed"` (Swiss-Prot) or `"Unreviewed"` (TrEMBL); `"STANDARD"` or
    # `"PRELIMINARY"` before release 9.0.
    def data_class : String?
      @id_line.data_class
    end

    # The molecule type of the `ID` line before release 9.0 (`"PRT"`), or
    # `nil`. `#to_biosequence` gives `"protein"`.
    def molecule_type : String?
      @id_line.molecule_type
    end

    # :ditto:
    def molecule : String?
      molecule_type
    end

    # The sequence length on the `ID` line.
    def sequence_length : Int64?
      @id_line.length
    end

    # :ditto:
    def aalen : Int64?
      sequence_length
    end

    # The recommended name: the first `Full` name of a `RecName` or
    # `SubName` outside `Includes` and `Contains`. For the layout before
    # release 14.0, the `DE` text before its first `(` or `[`, with
    # `" (Fragment)"` added for fragments. `nil` without a `DE` line.
    def protein_name : String?
      if @de.empty?
        text = @definition || return
        head = text.partition('[')[0]
        name = head.partition('(')[0].strip.chomp('.').strip
        head.matches?(/fragment/i) ? "#{name} (Fragment)" : name
      else
        @de.each do |item|
          next unless item.section.nil? && item.category.in?("RecName", "SubName")
          item.names.each { |(kind, value)| return value if kind == "Full" }
        end
        nil
      end
    end

    # The other names of the protein, as BioRuby gives them: the `DE` names
    # other than `#protein_name` outside `Includes` and `Contains`, with an
    # `EC` number as `"EC 1.2.3.4"` and `Allergen` and `CD_antigen` names
    # prefixed (`"Allergen=Bla g 1"`). For the layout before release 14.0,
    # the text in parentheses outside `[...]`, except `Fragment`.
    def synonyms : Array(String)
      main = protein_name
      if @de.empty?
        text = (@definition || "").gsub(/\[.*\]/, "")
        text.scan(/\(([^)]+)/).map(&.[1].strip).reject(&.matches?(/fragment/i))
      else
        names = [] of String
        @de.each do |item|
          next unless item.section.nil?
          item.names.each do |(kind, value)|
            next if value == main
            names << case kind
            when "EC"                     then "EC #{value}"
            when "Allergen", "CD_antigen" then "#{kind}=#{value}"
            else                               value
            end
          end
        end
        names
      end
    end

    # The name of each gene in `#gn`.
    def gene_names : Array(String?)
      @gn.map(&.name).to_a
    end

    # The first gene name.
    def gene_name : String?
      @gn.first?.try(&.name)
    end

    # The `PE` line without its final `;`, for example
    # `"3: Inferred from homology"`.
    def pe : String?
      fetch("PE").try(&.chomp(';').strip.presence)
    end

    # The protein existence level of the `PE` line, 1 to 5.
    def protein_existence : Int32?
      pe.try(&.partition(':')[0].strip.to_i32?)
    end

    # The blocks of comment *topic* (`"FUNCTION"`, `"SUBUNIT"`, ...), or
    # `nil` if there is none.
    def cc(topic : String) : Array(String)?
      @cc[topic]?
    end

    # The residues as a `Bio::Sequence::AA`.
    def aaseq : Sequence::AA
      Sequence::AA.new(@seq)
    end

    # `"UniProtKB"`.
    def id_namespace : String
      "UniProtKB"
    end

    def_to_biosequence :entry_id, :definition, :data_class, :date_created, :date_modified,
      :release_created, :release_modified, :sequence_version, :entry_version, :primary_accession,
      :secondary_accessions, :id_namespace, :keywords, :species, :classification, :organelle,
      :references, :dblinks, :features, seq: @seq, molecule_type: "protein", comments: @comment

    # `ID   P53_HUMAN   Reviewed;   393 AA.`, or before release 9.0
    # `ID   P53_HUMAN   STANDARD;   PRT;   393 AA.`.
    private def parse_id_line(line : String, line_number : Int64, byte_offset : Int64) : Nil
      parts = line[2..].split(';').map(&.strip)
      words = parts.first?.try(&.split) || [] of String
      length = /\A(\d+) AA\.\z/.match(parts.last? || "").try(&.[1].to_i64?)
      @id_line = IdLine.new(words[0]?, words[1]?, parts.size == 3 ? parts[1].presence : nil, length)
      unless words.size == 2 && length && parts.size.in?(2, 3)
        recover parse_error("Expected 'ID   name class; n AA.'", line_number, byte_offset, words[0]?),
          "kept the fields that could be read"
      end
    end

    private def parse_dates : Nil
      each_field_at("DT") do |text, line_number, byte_offset, crlf|
        each_line_at(text, line_number, byte_offset, crlf) do |line, at_line, at_offset|
          data = tag_cut(line).strip
          kind = nil
          if match = DATE.match(data)
            note = match[2]
            release = /Rel\.\s*([^,)\s]+)/.match(note).try(&.[1])
            version = /version\s+(\d+)/i.match(note).try(&.[1].to_i32?)
            kind = if note.includes?("integrated") || note.includes?("Created")
                     @date_created = match[1]
                     @release_created = release
                     "created"
                   elsif note.includes?("sequence version") || note.includes?("Last sequence update")
                     @date_sequence = match[1]
                     @sequence_version = version
                     "sequence"
                   elsif note.includes?("entry version") || note.includes?("Last annotation update")
                     @date_modified = match[1]
                     @release_modified = release
                     @entry_version = version
                     "annotation"
                   end
          end
          if kind
            @dt[kind] = data
          else
            recover parse_error("Expected a DT line of the creation, sequence, or entry version, found #{data.inspect}",
              at_line, at_offset), "ignored the line"
          end
        end
      end
    end

    # The `DE` layout since release 14.0: `RecName:`, `AltName:`, and
    # `SubName:` start a name, `Includes:` and `Contains:` a section,
    # `Flags:` lists flags, and other lines are `name=value;`.
    private def parse_description : Nil
      text = get("DE") || return
      return unless tag_cut(text.each_line.first? || "").strip.matches?(/\A(RecName|AltName|SubName):/)

      items = [] of {String, Array({String, String}), String?}
      flags = [] of String
      section = nil
      each_field_at("DE") do |field, line_number, byte_offset, crlf|
        each_line_at(field, line_number, byte_offset, crlf) do |line, at_line, at_offset|
          content = tag_cut(line).strip
          if match = /\A(Includes|Contains):\z/.match(content)
            section = match[1]
          elsif match = /\AFlags:\s*(.*)\z/.match(content)
            flags.concat(split_list(match[1]))
          elsif match = /\A(RecName|AltName|SubName):\s*(.*)\z/.match(content)
            items << {match[1], [] of {String, String}, section}
            add_name(items, match[2], at_line, at_offset) unless match[2].empty?
          else
            add_name(items, content, at_line, at_offset)
          end
        end
      end
      @de = Bio.read_only(items.map { |(category, names, part)| ProteinName.new(category, Bio.read_only(names), part) })
      @flags = Bio.read_only(flags)
    end

    private def add_name(items : Array({String, Array({String, String}), String?}), content : String,
                         line_number : Int64, byte_offset : Int64) : Nil
      match = /\A([^=\s]+)=(.*)\z/.match(content)
      if match.nil? || items.empty?
        recover parse_error("Expected a DE category or 'name=value;', found #{content.inspect}", line_number,
          byte_offset), "ignored the line"
        return
      end
      items.last[1] << {match[1], strip_evidence(match[2].chomp(';').strip)}
    end

    # Genes are separated by a line holding `and`. The layout before
    # UniProt release 2.0 (`GN   CECA1 AND (HOGE OR FUGA).`) has no `=`;
    # each `AND` part is a gene named by its first alternative, the others
    # its synonyms.
    private def parse_genes : Nil
      text = get("GN") || return
      lines = text.each_line.map { |line| tag_cut(line).strip }.to_a
      genes = [] of Gene
      unless lines.any?(&.includes?('='))
        lines.join(' ').chomp('.').split(/\s+AND\s+/).each do |part|
          names = part.delete("()").split(/\s+OR\s+/).map(&.strip).reject(&.empty?)
          genes << Gene.new(names.first?, Bio.read_only(names.skip(1)), Slice(String).empty, Slice(String).empty)
        end
        @gn = Bio.read_only(genes)
        return
      end

      records = [[] of String]
      lines.each { |line| line == "and" ? records << [] of String : records.last << line }
      records.each do |record|
        next if record.empty?
        name = nil
        lists = Hash(String, Array(String)).new { |hash, key| hash[key] = [] of String }
        record.join(' ').split(/;(?![^{]*\})/).each do |item|
          key, equals, value = item.strip.partition('=')
          next if equals.empty?
          if key == "Name"
            name = strip_evidence(value)
          else
            lists[key].concat(value.split(/,(?![^{]*\})/).map { |entry| strip_evidence(entry.strip) }.reject(&.empty?))
          end
        end
        genes << Gene.new(name, Bio.read_only(lists["Synonyms"]), Bio.read_only(lists["OrderedLocusNames"]),
          Bio.read_only(lists["ORFNames"]))
      end
      @gn = Bio.read_only(genes)
    end

    private def parse_ox : Nil
      text = fetch("OX") || return
      text.chomp('.').split(/;(?![^{]*\})/).each do |item|
        database, equals, ids = item.strip.partition('=')
        next if equals.empty?
        list = @ox[database.strip] ||= [] of String
        list.concat(ids.split(/,(?![^{]*\})/).map { |id| strip_evidence(id.strip) }.reject(&.empty?))
      end
    end

    private def parse_hosts : Nil
      hosts = [] of Host
      each_field_at("OH") do |text, line_number, byte_offset, crlf|
        items = [] of {String, Int64, Int64}
        each_line_at(text, line_number, byte_offset, crlf) do |line, at_line, at_offset|
          data = tag_cut(line).strip
          next if data.empty?
          if data.starts_with?("NCBI_TaxID=") || items.empty?
            items << {data, at_line, at_offset}
          else
            items[-1] = {"#{items[-1][0]} #{data}", items[-1][1], items[-1][2]}
          end
        end
        items.each do |(item, at_line, at_offset)|
          if match = /\ANCBI_TaxID=(\d+)(?:\s*\{[^{}]*\})?;\s*(.*?)\.?\z/.match(item)
            hosts << Host.new(match[1], strip_evidence(match[2]).presence)
          else
            recover parse_error("Expected 'NCBI_TaxID=n; name.' in OH, found #{item.inspect}", at_line, at_offset),
              "skipped the host"
          end
        end
      end
      @oh = Bio.read_only(hosts)
    end

    # Blocks start with `-!- TOPIC:`; the copyright notice between two
    # lines of dashes is left out.
    private def parse_topics : Nil
      blocks = [] of {Array(String), Int64, Int64}
      notice = false
      each_field_at("CC") do |text, line_number, byte_offset, crlf|
        each_line_at(text, line_number, byte_offset, crlf) do |line, at_line, at_offset|
          data = tag_cut(line).strip
          if data.matches?(/\A-{10,}\z/)
            notice = !notice
          elsif notice || data.empty?
            # Inside the copyright notice.
          elsif data.starts_with?("-!-")
            blocks << {[data.lchop("-!-").strip], at_line, at_offset}
          elsif blocks.empty?
            blocks << {[data], at_line, at_offset}
          else
            blocks.last[0] << data
          end
        end
      end
      blocks.each do |(lines, at_line, at_offset)|
        body = lines.reduce("") { |text, line| text.empty? || text.ends_with?('-') ? text + line : "#{text} #{line}" }
        if match = /\A([A-Z][A-Z ]*[A-Z]):\s*(.*)\z/.match(body)
          (@cc[match[1]] ||= [] of String) << match[2]
        else
          recover parse_error("Expected a comment block to start with '-!- TOPIC:'", at_line, at_offset),
            "left it out of the topics"
        end
      end
    end

    # The `FT` layout since release 2019_11 is an INSDC feature table; the
    # earlier one has positions in columns and a description.
    private def parse_features : Array(Feature)
      features = [] of Feature
      report = ->(message : String, line_number : Int64, byte_offset : Int64, action : String) do
        recover parse_error(message, line_number, byte_offset), action
      end
      each_field_at("FT") do |text, line_number, byte_offset, crlf|
        first = text.each_line.first? || ""
        if first[2..].split.size >= 3
          features.concat(parse_legacy_features(text, line_number, byte_offset, crlf))
        else
          features.concat(parse_feature_table(text, line_number, byte_offset, crlf, report))
        end
      end
      features
    end

    private def parse_legacy_features(text : String, line_number : Int64, byte_offset : Int64, crlf : Bool) : Array(Feature)
      items = [] of {String, String, Array(String), String?}
      each_line_at(text, line_number, byte_offset, crlf) do |line, at_line, at_offset|
        if line.size > TAG_SIZE && !line[TAG_SIZE].ascii_whitespace?
          if match = /\AFT   (\S+)\s+(\S+)\s+(\S+)\s*(.*)\z/.match(line)
            items << {match[1], match[2] == match[3] ? match[2] : "#{match[2]}..#{match[3]}", [match[4].strip], nil}
          else
            recover parse_error("Expected a feature key and two positions", at_line, at_offset), "skipped the line"
          end
        elsif items.empty?
          recover parse_error("Feature description before the first feature key", at_line, at_offset),
            "skipped the line"
        else
          data = tag_cut(line).strip
          if data.starts_with?("/FTId=")
            key, position, description, _ = items[-1]
            items[-1] = {key, position, description, data.lchop("/FTId=").chomp('.')}
          else
            items[-1][2] << data
          end
        end
      end
      items.map do |(key, position, description, id)|
        qualifiers = [] of Feature::Qualifier
        note = description.join(' ').split.join(' ')
        qualifiers << Feature::Qualifier.new("note", note, quoted: true) unless note.empty?
        id.try { |value| qualifiers << Feature::Qualifier.new("id", value, quoted: true) }
        Feature.new(key, position, qualifiers)
      end
    end

    # `SEQUENCE   393 AA;  43653 MW;  AD5C149FD8106131 CRC64;`
    private def parse_sq_header(text : String, line_number : Int64, byte_offset : Int64) : Nil
      match = /\ASEQUENCE\s+(\d+)\s+AA;\s*(\d+)\s+MW;\s*([0-9A-F]+)\s+CRC64;\z/.match(text)
      unless match
        recover parse_error("Expected 'SQ   SEQUENCE n AA; n MW; crc CRC64;', found #{text.inspect}", line_number,
          byte_offset), "ignored the counts"
        return
      end
      @sq_length = match[1].to_i64?
      @molecular_weight = match[2].to_i64?
      @crc64 = match[3]
      check_length(@sq_length, "SQ", line_number, byte_offset)
    end

    # Returns `true` if *head* starts with an `ID` line whose length is in
    # `AA`.
    def self.detect?(head : Bytes) : Bool
      EMBLDB.id_unit(head) == "AA"
    end
  end

  # BioRuby's former Swiss-Prot and TrEMBL class, now this one.
  alias SPTR = UniProtKB

  # Swiss-Prot (reviewed) entries; `#data_class` is `"Reviewed"`.
  alias SwissProt = UniProtKB

  # TrEMBL (unreviewed) entries; `#data_class` is `"Unreviewed"`.
  alias TrEMBL = UniProtKB

  # The name BioRuby also gives `Bio::UniProtKB`.
  alias UniProt = UniProtKB
end

Bio::FormatDetector.register(Bio::UniProtKB::FORMAT_NAME) { |head| Bio::UniProtKB.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::UniProtKB::FORMAT_NAME, Bio::UniProtKB)
