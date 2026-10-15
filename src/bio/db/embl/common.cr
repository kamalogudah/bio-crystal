module Bio
  abstract class EMBLDB < DB
    # The unit word at the end of the `ID` line in *head*, the first bytes
    # of an input (`"BP"` for EMBL, `"AA"` for UniProtKB), or `nil` if the
    # first non-blank line is not an `ID` line ending in a length.
    def self.id_unit(head : Bytes) : String?
      start = head.index { |byte| !byte.unsafe_chr.ascii_whitespace? } || return
      stop = head.index('\n'.ord.to_u8, start) || return
      line = String.new(head[start, stop - start]).rstrip
      return unless line.starts_with?("ID ") && line.valid_encoding?
      /\d+ (BP|AA)\.\z/.match(line).try(&.[1])
    end

    # The parsing that `Bio::EMBL` and `Bio::UniProtKB` share, as in
    # BioRuby's `Bio::EMBLDB::Common`: accessions, description, keywords,
    # organism, references, database links, comments, feature table, and
    # sequence lines. See `Bio::EMBL` for the fields, the rules, and what is
    # malformed.
    #
    # Everything is parsed when the entry is created, so malformed input
    # raises (or, with `lenient: true`, is logged) there, with its position.
    # The tag accessors of `Bio::EMBLDB` (`get`, `fetch`, `fields`, ...) also
    # reach fields this module does not interpret.
    module Common
      # Width of the line-code column (`"ID   "`).
      TAG_SIZE = 5

      # The `OS` line: the scientific name, then the names in parentheses at
      # its end, in order (`Homo sapiens (Human)` gives `"Homo sapiens"` and
      # `["Human"]`).
      record Organism, name : String, common_names : Slice(String)

      # :nodoc:
      #
      # `Proc. Natl. Acad. Sci. U.S.A. 99(24):15501-15506(2002).`: journal,
      # volume, optional issue, pages, and year.
      JOURNAL = /\A(.*\S) +(\d+) *(?:\(([^()]+)\))? *[:,] *([A-Za-z\d]+(?:-[A-Za-z\d]+)?) *\((\d{4})\)\.?\z/

      # :nodoc:
      #
      # A UniProtKB evidence tag, such as ` {ECO:0000255|HAMAP-Rule:MF_04099}`.
      EVIDENCE = /\s*\{ECO:[^{}]*\}/

      @lenient = false
      @id_line_number = 1_i64
      @id_offset = 0_i64
      @accessions = Slice(String).empty
      @definition : String? = nil
      @keywords = Slice(String).empty
      @species : String? = nil
      @classification = Slice(String).empty
      @organelle : String? = nil
      @comment : String? = nil
      @references = Slice(Reference).empty
      @dblinks = Slice(Sequence::DBLink).empty
      @features = Slice(Feature).empty
      @seq = ""
      @sequence_found = false

      # The format name used in errors.
      abstract def format_name : String

      # The entry name used in errors, once the `ID` line is read.
      abstract def entry_id : String?

      # Where lenient-mode warnings go.
      private abstract def log : ::Log

      # Reads one `DR` line's text into a link.
      private abstract def dr_link(text : String) : Sequence::DBLink

      # Whether each sequence line ends with the number of residues so far
      # (EMBL does, UniProtKB does not).
      private abstract def numbered_sequence? : Bool

      # Whether the entry is UniProtKB's: `OS` and `OG` end with a `.` that
      # is not part of the text, and values may end in evidence tags.
      private abstract def uniprot? : Bool

      # Parses the `ID` line, the first line of *text*, at *line_number* and
      # *byte_offset*.
      private abstract def parse_id_line(line : String, line_number : Int64, byte_offset : Int64) : Nil

      # The `AC` numbers, in order.
      getter accessions : Slice(String)

      # The `DE` text, with each run of whitespace as one space.
      getter definition : String?

      # The `KW` keywords, without the final `.`; empty for `KW   .`.
      getter keywords : Slice(String)

      # The `OS` text, with each run of whitespace as one space.
      getter species : String?

      # The `OC` lineage, from the broadest group, without the final `.`.
      getter classification : Slice(String)

      # The `OG` text (`"Plastid:Chloroplast"`), or `nil`.
      getter organelle : String?

      # The `CC` text, with the line code removed and line breaks kept.
      getter comment : String?

      # The references (`RN`, `RC`, `RP`, `RX`, `RG`, `RA`, `RT`, `RL`), in
      # order.
      getter references : Slice(Reference)

      # The `DR` cross-references, one per line.
      getter dblinks : Slice(Sequence::DBLink)

      # The feature table, in order.
      getter features : Slice(Feature)

      # The residues after `SQ`, as written, without numbers or whitespace.
      # Empty if there is no `SQ`.
      getter seq : String

      # The same as `#accessions`.
      def ac : Slice(String)
        @accessions
      end

      # The first `AC` number.
      def accession : String?
        @accessions.first?
      end

      # The first `AC` number, as `Bio::Sequence#primary_accession`.
      def primary_accession : String?
        accession
      end

      # The `AC` numbers after the first.
      def secondary_accessions : Slice(String)
        @accessions.empty? ? @accessions : @accessions[1..]
      end

      # :ditto:
      def description : String?
        @definition
      end

      # The same as `#keywords`.
      def kw : Slice(String)
        @keywords
      end

      # The same as `#classification`.
      def oc : Slice(String)
        @classification
      end

      # The `OS` line read as an `Organism`, or `nil` without one.
      def os : Organism?
        text = @species || return
        names = [] of String
        while match = /\s*\(([^()]*)\)\z/.match(text)
          break if match.begin(0) == 0
          names.unshift(match[1])
          text = text[0, match.begin(0)]
        end
        Organism.new(text, Bio.read_only(names))
      end

      # The `DR` links grouped by database, each as its identifier and
      # secondary identifiers, as BioRuby's `dr` returns them.
      def dr : Hash(String, Array(Array(String)))
        hash = {} of String => Array(Array(String))
        @dblinks.each { |link| (hash[link.database] ||= [] of Array(String)) << [link.id] + link.secondary_ids.to_a }
        hash
      end

      # Yields each `CDS` feature.
      def each_cds(& : Feature ->) : Nil
        @features.each { |feature| yield feature if feature.feature == "CDS" }
      end

      # Yields each `gene` feature.
      def each_gene(& : Feature ->) : Nil
        @features.each { |feature| yield feature if feature.feature == "gene" }
      end

      # The number of residues read.
      def seq_len : Int32
        @seq.bytesize
      end

      private def parse_common(lenient : Bool) : Nil
        @lenient = lenient
        parse_id
        @accessions = Bio.read_only(fetch("AC").try { |text| split_list(text) } || [] of String)
        @definition = fetch("DE").try { |text| strip_evidence(text).presence }
        @keywords = Bio.read_only(parse_keywords)
        @species = fetch("OS").try { |text| (uniprot? ? text.chomp('.') : text).presence }
        @classification = Bio.read_only(fetch("OC").try { |text| split_list(text.chomp('.')) } || [] of String)
        @organelle = fetch("OG").try { |text| (uniprot? ? text.chomp('.') : text).presence }
        @comment = parse_comment
        @references = Bio.read_only(parse_references)
        @dblinks = Bio.read_only(parse_dblinks)
        @features = Bio.read_only(parse_features)
      end

      private def parse_error(message : String, line_number : Int64, byte_offset : Int64,
                              entry_id : String? = self.entry_id) : ParseError
        ParseError.new(message, format: format_name, line_number: line_number, byte_offset: byte_offset,
          entry_id: entry_id)
      end

      # Raises *error* in strict mode; logs it with the recovery *action* in
      # lenient mode.
      private def recover(error : ParseError, action : String) : Nil
        raise error unless @lenient
        log.warn(exception: error) { "#{error.message}; #{action}" }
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

      # *text* without UniProtKB evidence tags (`{ECO:...}`); EMBL text is
      # returned unchanged.
      private def strip_evidence(text : String) : String
        uniprot? ? text.gsub(EVIDENCE, "").strip : text
      end

      # Splits a `;`-separated list, dropping empty items and evidence tags.
      private def split_list(text : String) : Array(String)
        text.split(';').map { |item| strip_evidence(item.strip) }.reject(&.empty?)
      end

      private def parse_id : Nil
        found = 0
        each_field_at("ID") do |text, line_number, byte_offset|
          found += 1
          if found > 1
            raise parse_error("Expected one #{format_name} record, found more", line_number, byte_offset)
          end
          @id_line_number = line_number
          @id_offset = byte_offset
          parse_id_line(text.each_line(chomp: true).first? || "", line_number, byte_offset)
        end
        if found == 0
          each_field_at(tags.first? || "") do |_, line_number, byte_offset|
            recover parse_error("Expected an ID line", line_number, byte_offset), "read the entry without one"
            break
          end
        elsif tags.first? != "ID"
          each_field_at(tags.first) do |_, line_number, byte_offset|
            recover parse_error("Expected the entry to start with its ID line", line_number, byte_offset),
              "read the fields before it"
            break
          end
        end
      end

      private def parse_keywords : Array(String)
        text = fetch("KW") || return [] of String
        split_list(text.chomp('.'))
      end

      private def parse_comment : String?
        lines = [] of String
        fields("CC").each do |text|
          text.each_line { |line| lines << tag_cut(line).rstrip }
        end
        lines.join('\n').strip('\n').presence
      end

      # Every reference line code shares the field `R`; each `RN` line
      # starts a reference.
      private def parse_references : Array(Reference)
        references = [] of Reference
        each_field_at("R") do |text, line_number, byte_offset, crlf|
          lines = [] of {String, String, Int64, Int64}
          each_line_at(text, line_number, byte_offset, crlf) do |line, at_line, at_offset|
            code = tag_get(line)
            if code == "RN" && !lines.empty?
              references << parse_reference(lines)
              lines.clear
            end
            lines << {code, tag_cut(line).strip, at_line, at_offset}
          end
          references << parse_reference(lines) unless lines.empty?
        end
        references
      end

      private def parse_reference(lines : Array({String, String, Int64, Int64})) : Reference
        number, texts = group_reference_lines(lines)
        comment = collapse_lines(texts["RC"])
        groups = texts["RG"].map(&.chomp(';').strip).reject(&.empty?)
        title = collapse_lines(texts["RT"]).try { |text| text.chomp(';').strip.lchop('"').rchop('"').strip.presence }
        journal, volume, issue, pages, year = parse_journal(collapse_lines(texts["RL"]))
        ids = {} of String => String
        texts["RX"].each { |item| parse_rx(item).each { |(database, id)| ids[database.upcase] = id } }
        Reference.new(authors: parse_authors(collapse_lines(texts["RA"]) || "") + groups, title: title,
          journal: journal, volume: volume, issue: issue, pages: pages, year: year, pubmed: ids["PUBMED"]?,
          medline: ids["MEDLINE"]?, doi: ids["DOI"]?, embl_gb_record_number: number,
          sequence_position: collapse_lines(texts["RP"]).try(&.chomp('.').presence),
          comments: comment ? [comment] : [] of String)
      end

      # The `RN` number and the text of each other line, by line code.
      private def group_reference_lines(lines : Array({String, String, Int64, Int64})) : {Int32?, Hash(String, Array(String))}
        number = nil
        texts = Hash(String, Array(String)).new { |hash, key| hash[key] = [] of String }
        first = lines.first
        unless first[0] == "RN"
          recover parse_error("Expected a reference to start with its RN line", first[2], first[3]),
            "read the reference without a number"
        end
        lines.each do |(code, data, line_number, byte_offset)|
          case code
          when "RN"
            if match = /\A\[(\d+)\]/.match(strip_evidence(data))
              number = match[1].to_i32?
            else
              recover parse_error("Expected a reference number in brackets, found #{data.inspect}", line_number,
                byte_offset), "ignored the number"
            end
          when "RC", "RP", "RX", "RG", "RA", "RT", "RL"
            texts[code] << data
          else
            recover parse_error("Unknown reference line code #{code.inspect}", line_number, byte_offset),
              "ignored the line"
          end
        end
        {number, texts}
      end

      # Splits an `RL` text into journal, volume, issue, pages, and year when
      # it has that form; otherwise all of it is the journal.
      private def parse_journal(text : String?) : {String?, String?, String?, String?, Int32?}
        return {text, nil, nil, nil, nil} unless text && (match = JOURNAL.match(text))
        {match[1], match[2], match[3]?, match[4], match[5].to_i32?}
      end

      # Lines joined with spaces and whitespace collapsed, or `nil` for none.
      private def collapse_lines(lines : Array(String)) : String?
        lines.join(' ').split.join(' ').presence
      end

      # EMBL writes `DOI; 10.1/x.` and UniProtKB `PubMed=1; DOI=10.1/x;`.
      private def parse_rx(text : String) : Array({String, String})
        if text.includes?('=')
          text.scan(/([A-Za-z]+)=([^;]+);?/).map { |match| {match[1], strip_evidence(match[2].strip)} }
        elsif match = /\A([A-Za-z]+);\s*(.+?)\.?\z/.match(text)
          [{match[1], match[2]}]
        else
          [] of {String, String}
        end
      end

      # `Terai Y., Mayer W.E.;` gives `["Terai, Y.", "Mayer, W.E."]`: a comma
      # goes before the last word of each name.
      private def parse_authors(content : String) : Array(String)
        content.chomp(';').split(/,\s+/).map(&.strip.sub(/ ([^ ]+)\z/, ", \\1")).reject(&.empty?)
      end

      private def parse_dblinks : Array(Sequence::DBLink)
        links = [] of Sequence::DBLink
        each_field_at("DR") do |text, line_number, byte_offset, crlf|
          each_line_at(text, line_number, byte_offset, crlf) do |line, at_line, at_offset|
            data = tag_cut(line).strip
            next if data.empty?
            begin
              links << dr_link(data)
            rescue ArgumentError
              recover parse_error("Expected 'database; identifier' in DR, found #{data.inspect}", at_line, at_offset),
                "skipped it"
            end
          end
        end
        links
      end

      private def parse_features : Array(Feature)
        features = [] of Feature
        report = ->(message : String, line_number : Int64, byte_offset : Int64, action : String) do
          recover parse_error(message, line_number, byte_offset), action
        end
        each_field_at("FT") do |text, line_number, byte_offset, crlf|
          features.concat(parse_feature_table(text, line_number, byte_offset, crlf, report))
        end
        features
      end

      # Reads `FT` lines as an INSDC feature table: with the line code
      # blanked, the key is at column 6 and qualifiers at column 22, as in
      # GenBank.
      private def parse_feature_table(text : String, line_number : Int64, byte_offset : Int64, crlf : Bool,
                                      report : INSDC::FeatureTableParser::Report) : Array(Feature)
        blanked = String.build do |io|
          text.each_line(chomp: false) { |line| io << "  " << line[2..] }
        end
        INSDC::FeatureTableParser.new(report).parse(blanked, line_number, byte_offset, crlf, header: false)
      end

      # Reads the residues after the `SQ` line into `#seq`. Returns the `SQ`
      # line's text and position, or `nil` if there is none.
      private def parse_sequence : {String, Int64, Int64}?
        header = nil
        residues = String::Builder.new
        each_field_at("SQ") do |text, line_number, byte_offset, crlf|
          each_line_at(text, line_number, byte_offset, crlf) do |line, at_line, at_offset|
            if header.nil?
              header = {tag_cut(line).strip, at_line, at_offset}
            elsif tag_get(line) == "SQ"
              raise parse_error("Expected one SQ line", at_line, at_offset)
            else
              parse_sequence_line(line, at_line, at_offset, residues)
            end
          end
        end
        @seq = residues.to_s
        @sequence_found = !header.nil?
        header
      end

      # A sequence line is residues in groups separated by spaces; in EMBL,
      # then the number of residues up to the end of the line.
      private def parse_sequence_line(line : String, line_number : Int64, byte_offset : Int64,
                                      residues : String::Builder) : Nil
        bytes = line.to_slice
        stop = bytes.size
        while stop > 0 && bytes[stop - 1].unsafe_chr.ascii_whitespace?
          stop -= 1
        end
        stop = check_residue_count(line, stop, line_number, byte_offset, residues) if numbered_sequence?
        index = 0
        while index < stop
          byte = bytes[index]
          unless byte.unsafe_chr.ascii_whitespace?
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

      # Checks the residue count that ends an EMBL sequence line (its text
      # ends at *stop*) and returns where the residues end.
      private def check_residue_count(line : String, stop : Int32, line_number : Int64, byte_offset : Int64,
                                      residues : String::Builder) : Int32
        bytes = line.to_slice
        start = stop
        while start > 0 && bytes[start - 1].unsafe_chr.ascii_number?
          start -= 1
        end
        if start == stop || (start > 0 && !bytes[start - 1].unsafe_chr.ascii_whitespace?)
          recover parse_error("Expected the number of residues so far at the end of a sequence line",
            line_number, byte_offset + stop), "read the line without it"
          return stop
        end
        count = line.byte_slice(start, stop - start)
        expected = residues.bytesize.to_i64 + count_residues(bytes[0, start])
        if count.to_i64? != expected
          recover parse_error("Sequence line ends at #{count}, expected #{expected}", line_number, byte_offset + start),
            "ignored the number"
        end
        start
      end

      private def count_residues(bytes : Bytes) : Int64
        bytes.count { |byte| Fasta::BYTE_CLASS.unsafe_fetch(byte) == Fasta::BYTE_RESIDUE }.to_i64
      end

      # Checks that the residue count matches *length*, given on the line at
      # *line_number* and *byte_offset* (*where* names it).
      private def check_length(length : Int64?, where : String, line_number : Int64, byte_offset : Int64) : Nil
        return unless @sequence_found && length && length != @seq.bytesize
        recover parse_error("#{where} length #{length} differs from the #{@seq.bytesize} residues after SQ",
          line_number, byte_offset), "kept the residues"
      end
    end
  end
end
