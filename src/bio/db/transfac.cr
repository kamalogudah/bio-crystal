require "log"
require "../errors"
require "../reference"
require "../sequence"
require "../format_detector"
require "../io/flat_file"
require "./tagged"

module Bio
  # One entry of the TRANSFAC transcription factor database: a matrix,
  # binding site, factor, cell, class, or gene.
  #
  # ```
  # entry = Bio::TRANSFAC.auto(File.read("M99001.transfac")) # a TRANSFAC::MATRIX
  # entry.ac                                                 # => "M99001"
  # entry.id                                                 # => "V$DEMO_01"
  # entry.dt                                                 # => ["01.01.2000 (created); xyz.", ...]
  # matrix = entry.as(Bio::TRANSFAC::MATRIX)
  # matrix.matrix_header # => ["A", "C", "G", "T"]
  # matrix.ma[0]         # => [1.0, 2.0, 2.0, 2.0]
  # matrix.consensus     # => "NNGNAWGYAT"
  # Bio::FlatFile.foreach("matrix.dat") { |e| puts e.entry_id }
  # ```
  #
  # Entries use EMBL-style line codes in a 4-column tag (`AC  M00001`), `XX`
  # spacer lines, and end at `//`. Every line keeps its own code: unlike
  # EMBL, `RE` (a site's gene region) is not a reference line. A matrix is
  # a `P0` (or `PO`) header of base letters and one numbered row per
  # position (`01  1 2 2 2  N`): counts or frequencies, then the consensus
  # letter.
  #
  # `.auto` picks the class from the accession's prefix: `M` matrix, `R`
  # site, `T` factor, `G` gene, `C` class, and digits for a cell; anything
  # else stays a plain `TRANSFAC`. Requiring this file registers
  # `"TRANSFAC"` (the first line after any `VV` release header is `AC  ` and
  # an accession) with `Bio::FormatDetector` and the class with
  # `Bio::FlatFile::AutoDetect`, whose entries come from `.auto`; the
  # release header block is skipped. A malformed matrix row raises
  # `Bio::ParseError` (format `"TRANSFAC"`) with its line and the accession.
  #
  # TRANSFAC data is licensed by its distributor, so the specs use
  # original, invented entries in the public TRANSFAC 7.0 layout; no
  # TRANSFAC records are included.
  #
  # ## Differences from BioRuby
  #
  # Fields that hold one item per line (`DT`, `BF`, `DR`, `BS`, ...) are
  # arrays of lines; text fields (`DE`, `CC`, `NA`, ...) are joined `String`s
  # or `nil`. References are `Bio::Reference`s (`#references`); the raw
  # `RN`, `RA`, `RT`, and `RL` lines are `#rn`, `#ra`, `#rt`, and `#rl`.
  # `MATRIX#ma` is rows of `Float64` (BioRuby: a Ruby `Matrix` of integers
  # built from every numbered line, including other fields), with
  # `#matrix_header` and `#consensus`; `MATRIX#bf` reads `BF` (BioRuby read
  # a lowercase `bf` tag that never occurs). `FACTOR#in` is `#interacting_factors`,
  # since `in` is a keyword.
  class TRANSFAC < EMBLDB
    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "TRANSFAC"

    # Width of the line code column.
    TAG_SIZE = 4

    # The line that ends each entry.
    TERMINATOR = "//"

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.transfac")

    # Splits TRANSFAC flat files, skipping blocks without an `AC` line (the
    # `VV` release header at the start).
    class Splitter < FlatFile::Splitter
      def initialize(log : ::Log = Log)
        super(FORMAT_NAME, log: log)
        @entries = FlatFile::Delimited.new(FORMAT_NAME, terminator: TERMINATOR, log: log)
      end

      def next_entry(input : FlatFile::Buffer, lenient : Bool = false) : FlatFile::RawEntry?
        loop do
          entry = @entries.next_entry(input, lenient) || return
          return entry if entry.to_s.each_line.any?(&.starts_with?("AC  "))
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

    # Parses *entry* as the class its accession names (see above).
    def self.auto(entry : String, *, lenient : Bool = false, line_number : Int64 = 1_i64,
                  byte_offset : Int64 = 0_i64) : TRANSFAC
      accession = entry.each_line.find(&.starts_with?("AC  ")).try(&.[4..].strip) || ""
      case accession
      when /\AM\d/ then MATRIX.new(entry, lenient: lenient, line_number: line_number, byte_offset: byte_offset)
      when /\AR\d/ then SITE.new(entry, lenient: lenient, line_number: line_number, byte_offset: byte_offset)
      when /\AT\d/ then FACTOR.new(entry, lenient: lenient, line_number: line_number, byte_offset: byte_offset)
      when /\AG\d/ then GENE.new(entry, lenient: lenient, line_number: line_number, byte_offset: byte_offset)
      when /\AC\d/ then CLASS.new(entry, lenient: lenient, line_number: line_number, byte_offset: byte_offset)
      when /\A\d/  then CELL.new(entry, lenient: lenient, line_number: line_number, byte_offset: byte_offset)
      else              TRANSFAC.new(entry, lenient: lenient, line_number: line_number, byte_offset: byte_offset)
      end
    end

    def self.flat_file_splitter : FlatFile::Splitter
      Splitter.new
    end

    # Parses one raw entry with `.auto`.
    def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : TRANSFAC
      auto(entry.to_s, lenient: lenient, line_number: entry.line_number, byte_offset: entry.byte_offset)
    end

    # Returns `true` if the first line of *head* after any `VV` release
    # header is an `AC` line with an accession.
    def self.detect?(head : Bytes) : Bool
      String.new(head).each_line do |line|
        next if line.blank? || line.starts_with?("VV  ") || line.rstrip.in?("XX", TERMINATOR)
        return line.rstrip.matches?(/\AAC  [A-Za-z0-9][-A-Za-z0-9_.$]*\z/)
      end
      false
    end

    def format_name : String
      FORMAT_NAME
    end

    # Every line keeps its own code.
    private def line_code(line : String) : String?
      return if line[0].ascii_whitespace?
      tag_get(line)
    end

    # The contents of each line with *tag*, stripped, in entry order.
    def lines(tag : String) : Array(String)
      fields(tag).flat_map { |text| text.lines.map { |line| tag_cut(line).strip } }
    end

    # `AC`: the accession, such as `"M00001"`.
    def ac : String?
      fetch("AC")
    end

    # The same as `#ac`.
    def entry_id : String?
      ac
    end

    # `ID`: the identifier, such as `"V$MYOD_01"`.
    def id : String?
      fetch("ID")
    end

    # `DT`: the creation and update lines.
    def dt : Array(String)
      lines("DT")
    end

    # The same as `#dt`.
    def date : Array(String)
      dt
    end

    # `DE`: the short description.
    def de : String?
      fetch("DE")
    end

    # The same as `#de`.
    def definition : String?
      de
    end

    # `CC`: comments.
    def cc : String?
      fetch("CC")
    end

    # The same as `#cc`.
    def comment : String?
      cc
    end

    # `OS`: the species.
    def os : String?
      fetch("OS")
    end

    # The same as `#os`.
    def org_species : String?
      os
    end

    # `OC`: the taxonomic classification.
    def oc : String?
      fetch("OC")
    end

    # The same as `#oc`.
    def org_class : String?
      oc
    end

    # `RN` lines: the reference numbers.
    def rn : Array(String)
      lines("RN")
    end

    # `RA` lines: the reference authors.
    def ra : Array(String)
      lines("RA")
    end

    # `RT` lines: the reference titles.
    def rt : Array(String)
      lines("RT")
    end

    # `RL` lines: the reference locations.
    def rl : Array(String)
      lines("RL")
    end

    # The references, one per `RN` line, with the `RA` authors (split at
    # commas), `RT` title, and `RL` location as the journal, and the
    # PubMed ID of an `RX  PUBMED: n.` line.
    def references : Array(Reference)
      groups = [] of Hash(String, Array(String))
      @fields.each do |(tag, text)|
        next unless tag.in?("RN", "RA", "RT", "RL", "RX")
        text.each_line do |line|
          groups << {} of String => Array(String) if tag == "RN" || groups.empty?
          (groups[-1][tag] ||= [] of String) << tag_cut(line).strip
        end
      end
      groups.map do |group|
        authors = group["RA"]?.try(&.join(' ').split(/,\s*/).map(&.strip).reject(&.empty?))
        pubmed = group["RX"]?.try(&.join(' ').match(/PUBMED:\s*(\d+)/)).try(&.[1])
        location = group["RL"]?.try(&.join(' '))
        year = location.try(&.match(/\((\d{4})\)/)).try(&.[1].to_i)
        Reference.new(authors: authors || [] of String, title: group["RT"]?.try(&.join(' ')),
          journal: location, year: year, pubmed: pubmed)
      end
    end

    # The entry as a `Bio::Sequence`: the `SQ` sequence (empty if none),
    # the accession, and the description.
    def to_biosequence : Bio::Sequence
      Bio::Sequence.new(sequence_text || "", entry_id: ac, definition: de)
    end

    # The `SQ` sequence without whitespace or the final `.`, or `nil`.
    protected def sequence_text : String?
      fetch("SQ").try(&.delete(&.ascii_whitespace?).chomp('.'))
    end

    # A position weight matrix.
    class MATRIX < TRANSFAC
      # `NA`: the name of the binding factor.
      def na : String?
        fetch("NA")
      end

      # `BF`: the linked factors, one per line.
      def bf : Array(String)
        lines("BF")
      end

      # `BA`: the statistical basis.
      def ba : String?
        fetch("BA")
      end

      # The base letters of the `P0` header, such as `["A", "C", "G", "T"]`.
      def matrix_header : Array(String)
        (fetch("P0") || fetch("PO")).try(&.split) || [] of String
      end

      # The matrix: one row per position, one value per `#matrix_header`
      # letter.
      def ma : Array(Array(Float64))
        matrix_rows.map(&.[0])
      end

      # The same as `#ma`.
      def matrix : Array(Array(Float64))
        ma
      end

      # The consensus letter of each position, joined (`N` where a row
      # gives none).
      def consensus : String
        matrix_rows.join { |(_, letter)| letter || 'N' }
      end

      private def matrix_rows : Array({Array(Float64), Char?})
        width = matrix_header.size
        rows = [] of {Array(Float64), Char?}
        @fields.each_with_index do |(tag, text), index|
          next unless tag.matches?(/\A\d+\z/)
          line_number, byte_offset, _ = @field_starts[index]
          columns = tag_cut(text.chomp).split
          values = columns[0, width].map_with_index do |column, offset|
            column.to_f? || raise ParseError.new("Matrix row #{tag}, column #{offset + 1} is not a number: #{column.inspect}",
              format: FORMAT_NAME, line_number: line_number, byte_offset: byte_offset, entry_id: ac)
          end
          unless values.size == width && columns.size <= width + 1
            raise ParseError.new("Matrix row #{tag} has #{columns.size} columns for #{width} letters",
              format: FORMAT_NAME, line_number: line_number, byte_offset: byte_offset, entry_id: ac)
          end
          rows << {values, columns[width]?.try(&.[0])}
        end
        rows
      end
    end

    # A binding site.
    class SITE < TRANSFAC
      # `TY`: the sequence type.
      def ty : String?
        fetch("TY")
      end

      # `RE`: the gene region.
      def re : String?
        fetch("RE")
      end

      # `SQ`: the site sequence, without whitespace or the final `.`.
      def sq : String?
        sequence_text
      end

      # `EL`: the element name.
      def el : String?
        fetch("EL")
      end

      # `SF`: the first position.
      def sf : String?
        fetch("SF")
      end

      # `ST`: the last position.
      def st : String?
        fetch("ST")
      end

      # `S1`: the definition of the first position.
      def s1 : String?
        fetch("S1")
      end

      # `BF`: the binding factors, one per line.
      def bf : Array(String)
        lines("BF")
      end

      # `SO`: the cells the factor came from, one per line.
      def so : Array(String)
        lines("SO")
      end

      # `MM`: the methods, one per line.
      def mm : Array(String)
        lines("MM")
      end

      # `DR`: cross-references, one per line.
      def dr : Array(String)
        lines("DR")
      end
    end

    # A transcription factor.
    class FACTOR < TRANSFAC
      # `FA`: the factor name.
      def fa : String?
        fetch("FA")
      end

      # `SY`: synonyms, split at `;`.
      def sy : Array(String)
        fetch("SY").try(&.chomp('.').split(';').map(&.strip).reject(&.empty?)) || [] of String
      end

      # `DR`: cross-references, one per line.
      def dr : Array(String)
        lines("DR")
      end

      # `HO`: homologs.
      def ho : String?
        fetch("HO")
      end

      # `CL`: the class (accession, name, and decimal classification).
      def cl : String?
        fetch("CL")
      end

      # `SZ`: the size.
      def sz : String?
        fetch("SZ")
      end

      # `SQ`: the protein sequence, without whitespace or the final `.`.
      def sq : String?
        sequence_text
      end

      # `SC`: the source of the sequence.
      def sc : String?
        fetch("SC")
      end

      # `FT`: the feature table, one line per feature.
      def ft : Array(String)
        lines("FT")
      end

      # `SF`: structural features.
      def sf : String?
        fetch("SF")
      end

      # `CP`: cells where the factor is active.
      def cp : String?
        fetch("CP")
      end

      # `CN`: cells where the factor is inactive.
      def cn : String?
        fetch("CN")
      end

      # `FF`: functional features.
      def ff : String?
        fetch("FF")
      end

      # `IN`: interacting factors, one per line. (BioRuby: `in`.)
      def interacting_factors : Array(String)
        lines("IN")
      end

      # `MX`: matrices, one per line.
      def mx : Array(String)
        lines("MX")
      end

      # `BS`: bound sites, one per line.
      def bs : Array(String)
        lines("BS")
      end
    end

    # A cell.
    class CELL < TRANSFAC
      # `CD`: the cell description.
      def cd : String?
        fetch("CD")
      end
    end

    # A factor class.
    class CLASS < TRANSFAC
      # `CL`: the class.
      def cl : String?
        fetch("CL")
      end

      # `SD`: the structure description.
      def sd : String?
        fetch("SD")
      end

      # `BF`: the factors in the class, one per line.
      def bf : Array(String)
        lines("BF")
      end

      # `DR`: PROSITE cross-references, one per line.
      def dr : Array(String)
        lines("DR")
      end
    end

    # A gene.
    class GENE < TRANSFAC
      # `SD`: the short description or name.
      def sd : String?
        fetch("SD")
      end

      # `BC`: the Bucher promoter.
      def bc : String?
        fetch("BC")
      end

      # `BS`: sites, one per line.
      def bs : Array(String)
        lines("BS")
      end

      # `CO`: COMPEL accessions, one per line.
      def co : Array(String)
        lines("CO")
      end

      # `TR`: TRRD accessions, one per line.
      def tr : Array(String)
        lines("TR")
      end
    end
  end
end

Bio::FormatDetector.register(Bio::TRANSFAC::FORMAT_NAME) { |head| Bio::TRANSFAC.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::TRANSFAC::FORMAT_NAME, Bio::TRANSFAC)
