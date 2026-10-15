module Bio
  class NCBIDB < DB
    # The parsing that `Bio::GenBank` and `Bio::GenPept` share, as in
    # BioRuby's `Bio::NCBIDB::Common`. See `Bio::GenBank` for the fields, the
    # rules, and what is malformed.
    #
    # Everything is parsed when the entry is created, so malformed input
    # raises (or, with `lenient: true`, is logged) there, with its position.
    # The tag accessors of `Bio::NCBIDB` (`get`, `fetch`, `fields`, ...) also
    # reach fields this module does not interpret.
    module Common
      # Width of the tag column.
      TAG_SIZE = 12

      # The `SOURCE` field: the common name on the `SOURCE` line, the
      # organism, and its lineage as written (with the final `.`).
      record Source, common_name : String?, organism : String?, taxonomy : String?

      # :nodoc:
      JOURNAL = /\A(.*) (\d+) \((\d+)\), (\d+-\d+) \((\d+)\)\z/

      @lenient = false
      @locus = GenBank::Locus.new
      @locus_line = 1_i64
      @locus_offset = 0_i64
      @definition : String? = nil
      @accessions = Slice(String).empty
      @versions = Slice(String).empty
      @keywords = Slice(String).empty
      @source = Source.new(nil, nil, nil)
      @classification = Slice(String).empty
      @comment : String? = nil
      @references = Slice(Reference).empty
      @dblinks = Slice(Sequence::DBLink).empty
      @features = Slice(Feature).empty
      @origin : String? = nil
      @seq = ""

      # The format name used in errors.
      abstract def format_name : String

      # The parsed `LOCUS` line.
      getter locus : GenBank::Locus

      # The `DEFINITION`, with each run of whitespace as one space.
      getter definition : String?

      # The `ACCESSION` numbers, in order.
      getter accessions : Slice(String)

      # The words of the `VERSION` field: the versioned accession, then the
      # `GI:` number if there is one.
      getter versions : Slice(String)

      # The `KEYWORDS`, without the final `.`; empty for `KEYWORDS    .`.
      getter keywords : Slice(String)

      # The `SOURCE` field.
      getter source : Source

      # The taxonomic lineage of `ORGANISM`, from the broadest group.
      getter classification : Slice(String)

      # The `COMMENT` text, with the tag column removed and line breaks kept.
      getter comment : String?

      # The `REFERENCE` blocks, in order.
      getter references : Slice(Reference)

      # The `DBLINK` cross-references, one per identifier.
      getter dblinks : Slice(Sequence::DBLink)

      # The feature table, in order.
      getter features : Slice(Feature)

      # The text after the `ORIGIN` tag (usually none), or `nil` if the
      # entry has no `ORIGIN`.
      getter origin : String?

      # The residues after `ORIGIN`, as written (GenBank writes lower case),
      # without numbers or whitespace. Empty if there is no `ORIGIN`.
      getter seq : String

      # The locus name. See `GenBank::Locus#entry_id`.
      def entry_id : String?
        @locus.entry_id
      end

      # The sequence length on the `LOCUS` line.
      def length : Int64?
        @locus.length
      end

      # `"linear"` or `"circular"`, from the `LOCUS` line.
      def circular : String?
        @locus.circular
      end

      def division : String?
        @locus.division
      end

      # The `LOCUS` date as written, for example `"23-MAR-2010"`.
      def date : String?
        @locus.date
      end

      # The same as `#date`: the date of the last modification. BioRuby
      # returns a `Date`; this keeps the text, as `Bio::Sequence` does.
      def date_modified : String?
        @locus.date
      end

      # The number of residues read.
      def seq_len : Int32
        @seq.bytesize
      end

      def topology : Topology
        @locus.topology
      end

      def strandedness : Sequence::Strandedness?
        @locus.strandedness
      end

      # The molecule type: the `LOCUS` molecule type, or `"protein"` for a
      # length in `aa`.
      def molecule_type : String?
        @locus.unit == "aa" ? "protein" : @locus.natype
      end

      # The first word of `VERSION`, for example `"U49845.1"`.
      def acc_version : String?
        @versions.first?
      end

      # The accession: `#acc_version` without its version, or the first
      # `ACCESSION` number if there is no `VERSION`.
      def accession : String?
        acc_version.try(&.split('.').first) || @accessions.first?
      end

      # The version number of `#acc_version`, or `nil` if it has none.
      def version : Int32?
        acc_version.try { |text| text.includes?('.') ? text.split('.').last.to_i32? : nil }
      end

      # The `GI:` word of `VERSION`, for example `"GI:1293613"`. NCBI stopped
      # assigning GI numbers in 2016, so newer entries have none.
      def gi : String?
        @versions.find(&.starts_with?("GI:"))
      end

      # The accession as `Bio::Sequence#primary_accession`.
      def primary_accession : String?
        accession
      end

      # The `ACCESSION` numbers other than `#accession`.
      def secondary_accessions : Array(String)
        primary = accession
        @accessions.reject(&.==(primary))
      end

      # The GI number as `DBLink.new("GI", number)`, if there is one.
      def other_seqids : Array(Sequence::DBLink)
        links = [] of Sequence::DBLink
        gi.try { |text| text[3..].presence.try { |number| links << Sequence::DBLink.new("GI", number) } }
        links
      end

      # `"RefSeq"` for an accession with an underscore (`NM_000518`), and
      # `"GenBank"` for any other, as in BioRuby; `nil` without an accession.
      def id_namespace : String?
        accession.try { |text| text.includes?('_') ? "RefSeq" : "GenBank" }
      end

      # The `NID` field (obsolete), or `nil`.
      def nid : String?
        fetch("NID")
      end

      # The `SEGMENT` field as `"m/n"`, or `nil`.
      def segment : String?
        fetch("SEGMENT").try(&.scan(/\d+/).map(&.[0]).join('/'))
      end

      # The `DBLINK` identifiers grouped by database, as BioRuby returns them.
      def dblink : Hash(String, Array(String))
        hash = {} of String => Array(String)
        @dblinks.each { |link| (hash[link.database] ||= [] of String) << link.id }
        hash
      end

      # The common name on the `SOURCE` line.
      def common_name : String?
        @source.common_name
      end

      # :ditto:
      def vernacular_name : String?
        common_name
      end

      # The `ORGANISM` name.
      def organism : String?
        @source.organism
      end

      # The lineage as written, for example `"Eukaryota; Fungi; Saccharomyces."`.
      def taxonomy : String?
        @source.taxonomy
      end

      # The `CONTIG` instructions with whitespace removed, as in
      # `"join(CP009273.1:1..233524,gap(100),CP009274.1:1..500000)"`, or
      # `nil`. Assembly records give their sequence here instead of in
      # `ORIGIN`.
      def contig : String?
        text = get("CONTIG") || return
        String.build do |io|
          text.each_line { |line| tag_cut(line).each_char { |char| io << char unless char.ascii_whitespace? } }
        end.presence
      end

      # The `BASE COUNT` field (obsolete since GenBank release 138.0) as
      # counts by base. Empty if there is none; counts too large for an
      # `Int32` are left out.
      def basecount : Hash(String, Int32)
        counts = {} of String => Int32
        get("BASE COUNT").try(&.scan(/(\d+) (\w)/).each do |match|
          match[1].to_i32?.try { |count| counts[match[2]] = count }
        end)
        counts
      end

      # Yields each `CDS` feature.
      def each_cds(& : Feature ->) : Nil
        @features.each { |feature| yield feature if feature.feature == "CDS" }
      end

      # Yields each `gene` feature.
      def each_gene(& : Feature ->) : Nil
        @features.each { |feature| yield feature if feature.feature == "gene" }
      end

      private def parse_common(lenient : Bool) : Nil
        @lenient = lenient
        parse_locus
        @definition = fetch("DEFINITION").presence
        @accessions = Bio.read_only(fetch("ACCESSION").try(&.split) || [] of String)
        @versions = Bio.read_only(fetch("VERSION").try(&.split) || [] of String)
        @keywords = Bio.read_only(parse_keywords)
        parse_source
        @comment = parse_comment
        @references = Bio.read_only(parse_references)
        @dblinks = Bio.read_only(parse_dblinks)
        @features = Bio.read_only(parse_features)
        parse_origin
      end

      private def parse_error(message : String, line_number : Int64, byte_offset : Int64,
                              entry_id : String? = @locus.entry_id) : ParseError
        ParseError.new(message, format: format_name, line_number: line_number, byte_offset: byte_offset,
          entry_id: entry_id)
      end

      # Raises *error* in strict mode; logs it with the recovery *action* in
      # lenient mode.
      private def recover(error : ParseError, action : String) : Nil
        raise error unless @lenient
        GenBank::Log.warn(exception: error) { "#{error.message}; #{action}" }
      end

      # Yields each line of a field's text with its position.
      private def each_line_at(text : String, line_number : Int64, byte_offset : Int64, crlf : Bool, &) : Nil
        ending = crlf ? 2 : 1
        text.each_line(chomp: true) do |line|
          yield line, line_number, byte_offset
          line_number += 1
          byte_offset += line.bytesize + ending
        end
      end

      # A subfield's text without tag columns, whitespace collapsed.
      private def collapse(text : String) : String
        String.build { |io| text.each_line { |line| io << tag_cut(line) << ' ' } }.split.join(' ')
      end

      private def parse_locus : Nil
        found = 0
        each_field_at("LOCUS") do |text, line_number, byte_offset|
          found += 1
          if found > 1
            raise parse_error("Expected one #{format_name} record, found more", line_number, byte_offset)
          end
          @locus_line = line_number
          @locus_offset = byte_offset
          line = text.each_line(chomp: true).first? || ""
          name = line.split[1]?
          @locus = GenBank::Locus.parse(line) do |message|
            recover parse_error(message, line_number, byte_offset, name), "kept the fields that could be read"
          end
        end
        if found == 0
          each_field_at(tags.first? || "") do |_, line_number, byte_offset|
            recover parse_error("Expected a LOCUS line", line_number, byte_offset), "read the entry without one"
            break
          end
        elsif tags.first? != "LOCUS"
          each_field_at(tags.first) do |_, line_number, byte_offset|
            recover parse_error("Expected the entry to start with its LOCUS line", line_number, byte_offset),
              "read the fields before it"
            break
          end
        end
      end

      private def parse_keywords : Array(String)
        text = fetch("KEYWORDS") || return [] of String
        text.chomp('.').split(';').map(&.strip).reject(&.empty?)
      end

      # The first `ORGANISM` line is the organism; the lineage starts at the
      # first later line that has a `;` or ends with `.`, and lines before it
      # continue a long organism name.
      private def parse_source : Nil
        text = get("SOURCE") || return
        parts = subfields(text)
        common_name = parts.first?.try { |part| collapse(part).presence }
        organism = taxonomy = nil
        parts.each do |part|
          lines = part.each_line(chomp: true).to_a
          next unless tag_get(lines.first? || "") == "ORGANISM"
          names = [] of String
          lineage = [] of String
          lines.each_with_index do |line, index|
            data = tag_cut(line).strip
            next if data.empty?
            if index == 0 || (lineage.empty? && !data.includes?(';') && !data.ends_with?('.'))
              names << data
            else
              lineage << data
            end
          end
          organism = names.join(' ').split.join(' ').presence
          taxonomy = lineage.join(' ').split.join(' ').presence
        end
        @source = Source.new(common_name, organism, taxonomy)
        @classification = Bio.read_only(
          taxonomy.try(&.chomp('.').split(';').map(&.strip).reject(&.empty?)) || [] of String)
      end

      private def parse_comment : String?
        lines = [] of String
        fields("COMMENT").each do |text|
          text.each_line { |line| lines << tag_cut(line).rstrip }
        end
        lines.join('\n').strip('\n').presence
      end

      private def parse_references : Array(Reference)
        references = [] of Reference
        each_field_at("REFERENCE") do |text, line_number, byte_offset|
          references << parse_reference(text, line_number, byte_offset)
        end
        references
      end

      private def parse_reference(text : String, line_number : Int64, byte_offset : Int64) : Reference
        number = position = title = journal = volume = issue = pages = medline = pubmed = nil
        year = nil
        authors = [] of String
        remarks = [] of String
        subfields(text).each do |part|
          content = collapse(part)
          case tag_get(part.each_line(chomp: true).first? || "")
          when "REFERENCE"
            number, position = parse_reference_line(content, line_number, byte_offset)
          when "AUTHORS"
            authors = parse_authors(content)
          when "TITLE"
            title = content.presence
          when "JOURNAL"
            if match = JOURNAL.match(content)
              journal, volume, issue, pages, year = match[1], match[2], match[3], match[4], match[5].to_i32?
            else
              journal = content.presence
            end
          when "MEDLINE"
            medline = content.presence
          when "PUBMED"
            pubmed = content.presence
          when "REMARK"
            remarks << content if content.presence
          end
        end
        Reference.new(authors: authors, title: title, journal: journal, volume: volume, issue: issue,
          pages: pages, year: year, pubmed: pubmed, medline: medline, embl_gb_record_number: number,
          sequence_position: position, comments: remarks)
      end

      # Reads `1  (bases 1 to 10; 20 to 30)` as `{1, "1-10, 20-30"}`.
      private def parse_reference_line(content : String, line_number : Int64, byte_offset : Int64) : {Int32?, String?}
        match = /\A(\d+)(?:\s*\((.*)\))?\z/.match(content)
        unless match
          recover parse_error("Expected a reference number and an optional (bases a to b) position",
            line_number, byte_offset), "ignored the reference line"
          return {nil, nil}
        end

        number = match[1].to_i32?
        inner = match[2]?
        return {number, nil} if inner.nil? || inner == "sites"
        if span = /\A(?:bases|residues)\s+(.+)\z/.match(inner)
          ranges = span[1].split(/\s*;\s*/).map(&.sub(/\A(\d+)\s+to\s+(\d+)\z/, "\\1-\\2"))
          {number, ranges.join(", ")}
        else
          recover parse_error("Unexpected reference position #{inner.inspect}", line_number, byte_offset),
            "ignored the position"
          {number, nil}
        end
      end

      # `Roemer,T., Madden,K. and Snyder,M.` gives `["Roemer, T.", "Madden, K.", "Snyder, M."]`.
      private def parse_authors(content : String) : Array(String)
        names = content.split(", ")
        if last = names.pop?
          names.concat(last.split(/\s+and\s+/))
        end
        names.map(&.strip.sub(',', ", ")).reject(&.empty?)
      end

      # Each item is `database: id, id, ...`; a line ending in `,` continues
      # on the next.
      private def parse_dblinks : Array(Sequence::DBLink)
        links = [] of Sequence::DBLink
        each_field_at("DBLINK") do |text, line_number, byte_offset, crlf|
          items = [] of {String, Int64, Int64}
          each_line_at(text, line_number, byte_offset, crlf) do |line, at_line, at_offset|
            data = tag_cut(line).strip
            next if data.empty?
            if (last = items.last?) && last[0].ends_with?(',')
              items[-1] = {"#{last[0]} #{data}", last[1], last[2]}
            else
              items << {data, at_line, at_offset}
            end
          end
          items.each do |(item, at_line, at_offset)|
            database, colon, ids = item.partition(':')
            database = database.strip
            identifiers = ids.split(',').map(&.strip).reject(&.empty?)
            if colon.empty? || database.empty? || identifiers.empty?
              recover parse_error("Expected 'database: identifier' in DBLINK, found #{item.inspect}", at_line, at_offset),
                "skipped it"
              next
            end
            identifiers.each { |id| links << Sequence::DBLink.new(database, id) }
          end
        end
        links
      end

      private def parse_features : Array(Feature)
        features = [] of Feature
        report = ->(message : String, line_number : Int64, byte_offset : Int64, action : String) do
          recover parse_error(message, line_number, byte_offset), action
        end
        each_field_at("FEATURES") do |text, line_number, byte_offset, crlf|
          features.concat(INSDC::FeatureTableParser.new(report).parse(text, line_number, byte_offset, crlf))
        end
        features
      end

      private def parse_origin : Nil
        found = false
        residues = String::Builder.new
        each_field_at("ORIGIN") do |text, line_number, byte_offset, crlf|
          header = !found
          found = true
          each_line_at(text, line_number, byte_offset, crlf) do |line, at_line, at_offset|
            if header
              @origin = tag_cut(line).strip
              header = false
            else
              parse_sequence_line(line, at_line, at_offset, residues)
            end
          end
        end
        return unless found

        @seq = residues.to_s
        if (length = @locus.length) && length != @seq.bytesize
          recover parse_error("LOCUS length #{length} differs from the #{@seq.bytesize} residues after ORIGIN",
            @locus_line, @locus_offset), "kept the residues"
        end
      end

      # A sequence line is the one-based position of its first residue, then
      # residues in groups separated by spaces.
      private def parse_sequence_line(line : String, line_number : Int64, byte_offset : Int64, residues : String::Builder) : Nil
        bytes = line.to_slice
        index = check_sequence_position(line, line_number, byte_offset, residues.bytesize + 1)
        while index < bytes.size
          byte = bytes[index]
          unless byte == ' '.ord || byte == '\t'.ord
            if Fasta::BYTE_CLASS.unsafe_fetch(byte) == Fasta::BYTE_RESIDUE
              residues.write_byte(byte)
            else
              recover parse_error("Invalid sequence character #{Fasta.describe_byte(byte)}", line_number,
                byte_offset + index), "dropped the byte"
            end
          end
          index += 1
        end
      end

      # Checks that *line* starts with the position *expected* and returns
      # the index after it.
      private def check_sequence_position(line : String, line_number : Int64, byte_offset : Int64, expected : Int32) : Int32
        bytes = line.to_slice
        start = 0
        while start < bytes.size && bytes[start] == ' '.ord
          start += 1
        end
        stop = start
        while stop < bytes.size && bytes[stop].unsafe_chr.ascii_number?
          stop += 1
        end
        if stop == start
          recover parse_error("Expected the position of the first residue at the start of a sequence line",
            line_number, byte_offset + start), "read the line as residues"
        elsif line[start...stop].to_i64? != expected
          recover parse_error("Sequence line starts at #{line[start...stop]}, expected #{expected}",
            line_number, byte_offset + start), "ignored the position"
        end
        stop
      end
    end
  end
end
