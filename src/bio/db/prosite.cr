require "log"
require "../errors"
require "../sequence"
require "../format_detector"
require "../io/flat_file"
require "./tagged"

module Bio
  # One entry of PROSITE (`prosite.dat`): a pattern, rule, or profile
  # (matrix) with its statistics, comments, and Swiss-Prot cross-references.
  #
  # ```
  # entry = Bio::PROSITE.new(File.read("PS00001.prosite"))
  # entry.name              # => "ASN_GLYCOSYLATION"
  # entry.division          # => "PATTERN"
  # entry.pattern           # => "N-{P}-[ST]-{P}."
  # entry.re                # => /N[^P][ST][^P]/i
  # entry.total             # => {2156, 1915}
  # entry.list_truepositive # => ["P12345", ...]
  #
  # Bio::PROSITE.pa2re("<M-x(2,3)-[DE]>") # => /^M.{2,3}[DE]$/i
  # Bio::FlatFile.open(Bio::PROSITE, "prosite.dat") { |file| file.each { |e| puts e.ac } }
  # ```
  #
  # Entries use EMBL-style two-letter line codes with a 5-column tag and end
  # at `//`. When read through `Bio::FlatFile`, the release notes at the
  # start of `prosite.dat` (an entry of `CC` lines only) are skipped.
  # Requiring this file registers `"PROSITE"` (the first `ID` line ends in
  # `PATTERN.`, `RULE.`, or `MATRIX.`) with `Bio::FormatDetector` and this
  # class with `Bio::FlatFile::AutoDetect`.
  #
  # ## Patterns
  #
  # `.pa2re` converts a pattern to a case-insensitive `Regex`: `x` is any
  # residue, `[...]` any of, `{...}` none of, `(n)` and `(n,m)` repeat the
  # element before them, `<` and `>` anchor the pattern to the N- and
  # C-terminus, and `>` inside the last brackets (`[G>]`) accepts the
  # C-terminus there. Elements are separated by `-`, and a final `.` and any
  # whitespace are ignored. Anything else raises `PatternError`, which gives
  # the 1-based column of the problem.
  #
  # ## Differences from BioRuby
  #
  # A missing field is `nil`, an empty array, or an empty hash (BioRuby:
  # `""` or a crash). `#statistics` (`NR`) values are tuples: `#release` is
  # `{release, sequences}` and `#total`, `#positive`, `#unknown`, and
  # `#false_pos` are `{hits, sequences}`. `#site`, `#max_repeat`, and
  # `#taxon_range` are `nil` without their comment (BioRuby: `[0, nil]`, `0`,
  # `nil`), and `#skip_flag?` is a `Bool`. `RU` lines are read as `#rule`
  # (BioRuby files them under its reference code `R`). `.pa2re` validates
  # the pattern instead of rewriting it textually, and translates `[G>]`.
  class PROSITE < EMBLDB
    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "PROSITE"

    # Width of the line code column.
    TAG_SIZE = 5

    # The line that ends each entry.
    TERMINATOR = "//"

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.prosite")

    # Raised by `PROSITE.pa2re` for a pattern it cannot read.
    class PatternError < ParseError
      # The pattern as given.
      getter pattern : String
      # The 1-based column of the problem in `#pattern`.
      getter column : Int32

      def initialize(message : String, @pattern : String, @column : Int32, *, line_number : Int64? = nil,
                     entry_id : String? = nil)
        super("#{message} at column #{@column} of #{@pattern.inspect}", format: "PROSITE pattern",
          line_number: line_number, entry_id: entry_id)
      end
    end

    # Splits `prosite.dat`, skipping blocks that hold only `CC` lines (the
    # release notes at its start).
    class Splitter < FlatFile::Splitter
      def initialize(log : ::Log = Log)
        super(FORMAT_NAME, log: log)
        @entries = FlatFile::Delimited.new(FORMAT_NAME, terminator: TERMINATOR, log: log)
      end

      def next_entry(input : FlatFile::Buffer, lenient : Bool = false) : FlatFile::RawEntry?
        loop do
          entry = @entries.next_entry(input, lenient) || return
          return entry unless entry.to_s.each_line.all? { |line| line.starts_with?("CC") || line.rstrip == TERMINATOR || line.blank? }
        end
      end
    end

    # Position of the entry in the input it was read from.
    getter line_number : Int64
    getter byte_offset : Int64

    # Parses *entry*, the text of one entry. *line_number* and *byte_offset*
    # are its position in a larger input, for errors. With *lenient*,
    # invalid UTF-8 is logged and replaced instead of raising.
    def initialize(entry : String, *, lenient : Bool = false, line_number : Int64 = 1_i64,
                   byte_offset : Int64 = 0_i64)
      @line_number = line_number
      @byte_offset = byte_offset
      entry = TaggedFields.checked_encoding(entry, format: FORMAT_NAME, line_number: line_number,
        byte_offset: byte_offset, lenient: lenient, log: Log)
      super(entry, TAG_SIZE, format: FORMAT_NAME, line_number: line_number, byte_offset: byte_offset)
    end

    def self.flat_file_splitter : FlatFile::Splitter
      Splitter.new
    end

    # Parses one raw entry.
    def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : PROSITE
      new(entry.to_s, lenient: lenient, line_number: entry.line_number, byte_offset: entry.byte_offset)
    end

    # Returns `true` if the first line of *head* after any `CC` release
    # notes is a PROSITE `ID` line.
    def self.detect?(head : Bytes) : Bool
      String.new(head).each_line do |line|
        next if line.blank? || line.starts_with?("CC") || line.rstrip == TERMINATOR
        return line.rstrip.matches?(/\AID   [-A-Za-z0-9_.]+; (?:PATTERN|RULE|MATRIX)\.\z/)
      end
      false
    end

    def format_name : String
      FORMAT_NAME
    end

    # The entry name in `ID`, such as `"ASN_GLYCOSYLATION"`.
    def name : String?
      id_parts[0]?
    end

    # The entry type in `ID`: `"PATTERN"`, `"RULE"`, or `"MATRIX"`.
    def division : String?
      id_parts[1]?
    end

    # The accession in `AC`, such as `"PS00001"`.
    def ac : String?
      fetch("AC").try(&.chomp(';'))
    end

    # The same as `#ac`.
    def entry_id : String?
      ac
    end

    # `DT`: creation and update dates.
    def dt : String?
      fetch("DT")
    end

    # The same as `#dt`.
    def date : String?
      dt
    end

    # `DE`: the description.
    def de : String?
      fetch("DE")
    end

    # The same as `#de`.
    def definition : String?
      de
    end

    # `PA`: the pattern, without whitespace.
    def pa : String?
      fetch("PA").try(&.delete(&.ascii_whitespace?))
    end

    # The same as `#pa`.
    def pattern : String?
      pa
    end

    # `MA`: the profile, as one line.
    def ma : String?
      fetch("MA")
    end

    # The same as `#ma`.
    def profile : String?
      ma
    end

    # `RU`: the rule.
    def ru : String?
      fetch("RU")
    end

    # The same as `#ru`.
    def rule : String?
      ru
    end

    # `NR` as written: a hash from key (`"RELEASE"`, `"TOTAL"`,
    # `"POSITIVE"`, ...) to value (`"40.7,103373"`, `"1121(1121)"`, ...).
    def nr : Hash(String, String)
      slash_pairs("NR")
    end

    # The same as `#nr`.
    def statistics : Hash(String, String)
      nr
    end

    # `/RELEASE=`: the Swiss-Prot release and its number of sequences.
    def release : {String, Int32}?
      text = nr["RELEASE"]? || return
      rel, _, count = text.partition(',')
      count.to_i?.try { |number| {rel, number} }
    end

    def swissprot_release_number : String?
      release.try(&.[0])
    end

    def swissprot_release_sequences : Int32?
      release.try(&.[1])
    end

    {% for key, method in {"TOTAL" => "total", "POSITIVE" => "positive", "UNKNOWN" => "unknown", "FALSE_POS" => "false_pos"} %}
      # `/{{ key.id }}=`: the number of hits and of sequences hit.
      def {{ method.id }} : {Int32, Int32}?
        hits_and_sequences(nr[{{ key }}]?)
      end
    {% end %}

    def total_hits : Int32?
      total.try(&.[0])
    end

    def total_sequences : Int32?
      total.try(&.[1])
    end

    def positive_hits : Int32?
      positive.try(&.[0])
    end

    def positive_sequences : Int32?
      positive.try(&.[1])
    end

    def unknown_hits : Int32?
      unknown.try(&.[0])
    end

    def unknown_sequences : Int32?
      unknown.try(&.[1])
    end

    def false_positive_hits : Int32?
      false_pos.try(&.[0])
    end

    def false_positive_sequences : Int32?
      false_pos.try(&.[1])
    end

    # `/FALSE_NEG=`: the number of false negative sequences.
    def false_neg : Int32?
      nr["FALSE_NEG"]?.try(&.to_i?)
    end

    # The same as `#false_neg`.
    def false_negative_hits : Int32?
      false_neg
    end

    # `/PARTIAL=`: the number of partial sequences hit.
    def partial : Int32?
      nr["PARTIAL"]?.try(&.to_i?)
    end

    # `CC` as a hash from key (`"TAXO-RANGE"`, `"MAX-REPEAT"`, `"SITE"`, ...)
    # to value; a repeated key keeps its last value.
    def cc : Hash(String, String)
      slash_pairs("CC")
    end

    # The same as `#cc`.
    def comment : Hash(String, String)
      cc
    end

    # `/TAXO-RANGE=` as written, such as `"??E?V"`.
    def taxon_range : String?
      cc["TAXO-RANGE"]?
    end

    # The taxa of `#taxon_range` in words: `"archaebacteria"`,
    # `"bacteriophages"`, `"eukaryotes"`, `"prokaryotes"`, and
    # `"eukaryotic viruses"`.
    def taxon_range_expanded : Array(String)
      (taxon_range || "").each_char.compact_map do |code|
        case code
        when 'A' then "archaebacteria"
        when 'B' then "bacteriophages"
        when 'E' then "eukaryotes"
        when 'P' then "prokaryotes"
        when 'V' then "eukaryotic viruses"
        end
      end.to_a
    end

    # `/MAX-REPEAT=`.
    def max_repeat : Int32?
      cc["MAX-REPEAT"]?.try(&.to_i?)
    end

    # `/SITE=`: a position in the pattern and its description.
    def site : {Int32, String?}?
      text = cc["SITE"]? || return
      position, _, description = text.partition(',')
      position.to_i?.try { |number| {number, description.presence} }
    end

    # Whether `/SKIP-FLAG=TRUE`.
    def skip_flag? : Bool
      cc["SKIP-FLAG"]? == "TRUE"
    end

    # `DR` as a hash from Swiss-Prot accession to its entry name and flag
    # (`T` true positive, `F` false negative, `P` potential hit, `?`
    # unknown, `N` false positive).
    def dr : Hash(String, {String, String})
      text = fetch("DR") || return {} of String => {String, String}
      text.scan(/(\w+)\s*, (\w+)\s*, (.);/).to_h { |match| {match[1], {match[2], match[3]}} }
    end

    # The same as `#dr`.
    def sp_xref : Hash(String, {String, String})
      dr
    end

    # The accessions (or entry names, *by_name*) of `DR` references with
    # *flag*.
    def list_xref(flag : String, by_name : Bool = false) : Array(String)
      dr.compact_map { |accession, (entry_name, xflag)| (by_name ? entry_name : accession) if xflag == flag }
    end

    def list_truepositive(by_name : Bool = false) : Array(String)
      list_xref("T", by_name)
    end

    def list_falsenegative(by_name : Bool = false) : Array(String)
      list_xref("F", by_name)
    end

    # References flagged `P`, as in BioRuby, where `P` marks potential hits
    # (PROSITE's false positives are `N`).
    def list_falsepositive(by_name : Bool = false) : Array(String)
      list_xref("P", by_name)
    end

    def list_potentialhit(by_name : Bool = false) : Array(String)
      list_xref("P", by_name)
    end

    def list_unknown(by_name : Bool = false) : Array(String)
      list_xref("?", by_name)
    end

    # PDB IDs in `3D`.
    def pdb_xref : Array(String)
      fetch("3D").try(&.split(/;\s*/, remove_empty: true)) || [] of String
    end

    # The PDOC documentation accession in `DO`.
    def pdoc_xref : String?
      fetch("DO").try(&.chomp(';'))
    end

    # ProRule accessions in `PR` (e.g. `["PRU00498"]`).
    def prorule_xref : Array(String)
      fetch("PR").try(&.split(/;\s*/, remove_empty: true)) || [] of String
    end

    # `#pattern` as a `Regex` (see `.pa2re`), or `nil` without a pattern.
    # Raises `PatternError` with the entry's accession if it is invalid.
    def re : Regex?
      pattern = pa || return
      PROSITE.pa2re(pattern, entry_id: ac)
    end

    # The same as `.pa2re`.
    def pa2re(pattern : String) : Regex
      PROSITE.pa2re(pattern, entry_id: ac)
    end

    # The entry as a `Bio::Sequence` with no residues.
    def to_biosequence : Sequence
      Sequence.new("", entry_id: entry_id, definition: definition)
    end

    # Converts the PROSITE *pattern* to a case-insensitive `Regex` (see
    # [Patterns](#patterns)). Raises `PatternError`, with *entry_id* when
    # given, if the pattern is not valid.
    #
    # ```
    # Bio::PROSITE.pa2re("[AC]-x-V-x(4)-{ED}.") # => /[AC].V.{4}[^ED]/i
    # ```
    def self.pa2re(pattern : String, *, entry_id : String? = nil) : Regex
      Regex.new(PatternParser.new(pattern, entry_id).to_regex_source, Regex::Options::IGNORE_CASE)
    end

    private def id_parts : Array(String)
      fetch("ID").try(&.chomp('.').split("; ")) || [] of String
    end

    # `/KEY=value;` pairs of a field.
    private def slash_pairs(tag : String) : Hash(String, String)
      text = fetch(tag) || return {} of String => String
      text.scan(%r{/(\S+?)=([^;]+);}).to_h { |match| {match[1], match[2]} }
    end

    private def hits_and_sequences(text : String?) : {Int32, Int32}?
      match = text.try(&.match(/\A(\d+)\((\d+)\)\z/)) || return
      {match[1].to_i, match[2].to_i}
    end

    # `RU` is the rule here, not a reference line as in EMBL.
    private def line_code(line : String) : String?
      return if line[0].ascii_whitespace?
      tag_get(line)
    end

    # Reads a PROSITE pattern element by element.
    private struct PatternParser
      def initialize(pattern : String, @entry_id : String?)
        @pattern = pattern
        @text = pattern.gsub(/\s/, "")
        @text = @text.rchop('.')
        @pos = 0
      end

      def to_regex_source : String
        raise error("Empty pattern", 0) if @text.empty?
        String.build do |io|
          if peek == '<'
            io << '^'
            @pos += 1
          end
          loop do
            element(io)
            break if @pos >= @text.size
            case peek
            when '>'
              @pos += 1
              io << '$'
              raise error("Unexpected #{peek.inspect} after '>'", @pos) if @pos < @text.size
              break
            when '-'
              @pos += 1
              raise error("Missing element after '-'", @pos) if @pos >= @text.size
            else
              raise error("Expected '-' between elements, found #{peek.inspect}", @pos)
            end
          end
        end
      end

      private def element(io : IO) : Nil
        start = @pos
        char = peek
        case char
        when 'x', 'X'
          @pos += 1
          io << '.'
        when '['
          body, c_term = residues(']')
          if c_term
            raise error("'>' inside brackets is only allowed in the last element", start) unless @pos >= @text.size || peek == '.'
            if body.empty?
              io << '$'
            else
              io << "(?:[" << body << "]|$)"
            end
            return
          end
          io << '[' << body << ']'
        when '{'
          body, _ = residues('}', allow_c_term: false)
          io << "[^" << body << ']'
        else
          raise error("Expected a residue, 'x', '[', or '{', found #{char.inspect}", start) unless residue?(char)
          @pos += 1
          io << char.upcase
        end
        repetition(io)
      end

      # Residues up to *close*, and whether a `>` ended them.
      private def residues(close : Char, *, allow_c_term : Bool = true) : {String, Bool}
        open_at = @pos
        @pos += 1
        body = String::Builder.new
        c_term = false
        loop do
          raise error("Missing #{close.inspect}", open_at) if @pos >= @text.size
          char = peek
          @pos += 1
          break if char == close
          if char == '>' && allow_c_term && peek? == close
            c_term = true
          elsif residue?(char)
            body << char.upcase
          else
            raise error("Unexpected #{char.inspect} inside #{@text[open_at]}...#{close}", @pos - 1)
          end
        end
        text = body.to_s
        raise error("Empty #{@text[open_at]}#{close}", open_at) if text.empty? && !c_term
        {text, c_term}
      end

      private def repetition(io : IO) : Nil
        return unless peek? == '('
        open_at = @pos
        close = @text.index(')', @pos) || raise error("Missing ')'", open_at)
        body = @text[@pos + 1...close]
        unless body.matches?(/\A\d+(?:,\d+)?\z/)
          raise error("Repetition must be (n) or (n,m), found (#{body})", open_at)
        end
        low, _, high = body.partition(',')
        if !high.empty? && high.to_i < low.to_i
          raise error("Repetition (#{body}) has its maximum below its minimum", open_at)
        end
        io << '{' << body << '}'
        @pos = close + 1
      end

      private def residue?(char : Char) : Bool
        char.ascii_letter? && char != 'x' && char != 'X'
      end

      private def peek : Char
        @text[@pos]
      end

      private def peek? : Char?
        @text[@pos]?
      end

      # An error at *index* of the cleaned text, reported as a column of the
      # pattern as given.
      private def error(message : String, index : Int32) : PatternError
        PatternError.new(message, @pattern, column_of(index), entry_id: @entry_id)
      end

      private def column_of(index : Int32) : Int32
        seen = 0
        @pattern.each_char_with_index do |char, column|
          next if char.ascii_whitespace?
          return column + 1 if seen == index
          seen += 1
        end
        @pattern.size + 1
      end
    end
  end
end

Bio::FormatDetector.register(Bio::PROSITE::FORMAT_NAME) { |head| Bio::PROSITE.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::PROSITE::FORMAT_NAME, Bio::PROSITE)
