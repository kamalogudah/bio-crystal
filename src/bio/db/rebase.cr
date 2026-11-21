require "../errors"
require "../reference"

module Bio
  # The restriction enzymes of REBASE, the Restriction Enzyme Database
  # (<http://rebase.neb.com>), read from its EMBOSS-format files.
  #
  # ```
  # rebase = Bio::REBASE.read("emboss_e.511", "emboss_r.511", "emboss_s.511")
  # rebase.enzymes[0, 3]        # => ["AarI", "AasI", "AatI"]
  # rebase.enzyme_name?("aasi") # => true
  # aari = rebase["AarI"]
  # aari.pattern                   # => "CACCTGC"
  # aari.blunt?                    # => false
  # aari.primary_strand_cut1       # => 11
  # aari.complementary_strand_cut1 # => 15
  # aari.organism                  # => "Arthrobacter aurescens SS2-322"
  # aari.suppliers                 # => ['F']
  # aari.supplier_names            # => ["Fermentas International Inc."]
  # aari.references.first.year     # => 2002
  # ```
  #
  # The three files are `emboss_e.NNN` (enzymes and cut sites, required),
  # `emboss_r.NNN` (organism, isoschizomers, methylation, source, suppliers,
  # and references), and `emboss_s.NNN` (supplier names). REBASE publishes
  # them for each release `NNN`; download them once and read them locally.
  # This class reads only the `String`s, `IO`s, or paths it is given and
  # never opens a network connection, so the enzyme data that
  # `Bio::RestrictionEnzyme` needs (each `Enzyme`'s pattern and cut
  # positions) is available offline.
  #
  # ## Files
  #
  # Lines starting with `#` outside an entry are comments, and blank lines
  # between entries are skipped.
  #
  # * `emboss_e`: one enzyme per line, nine whitespace-separated columns:
  #   name, recognition pattern, pattern length, number of cuts (0, 2, or 4),
  #   blunt (1) or sticky (0), then the first cut on the 5' (primary) strand,
  #   the first cut on the 3' (complementary) strand, and the second cut on
  #   each, as REBASE writes them. A cut at *n* is after the *n*th base of
  #   the pattern; values can be negative or beyond the pattern, and `0`
  #   means no cut.
  # * `emboss_r`: one block of lines per enzyme, ending at `//`: name,
  #   organism, isoschizomers (comma-separated), methylation, source,
  #   supplier codes (one letter each), the number of references, and that
  #   many reference lines. Empty lines are empty fields.
  # * `emboss_s`: one supplier per line, a one-letter code and the name.
  #
  # Malformed lines raise `Bio::ParseError` with the file (`"REBASE
  # emboss_e"`, `"REBASE emboss_r"`, or `"REBASE emboss_s"`), the line, and
  # the enzyme, as do references to an enzyme not in the enzyme file and
  # reference counts that do not match the lines before `//`.
  #
  # ## Differences from BioRuby
  #
  # `Bio::REBASE` is an immutable collection of `Enzyme` records rather than
  # a `Hash` with dynamic methods. `#each` yields name and enzyme, as
  # BioRuby's does. Without a references file the organism, methylation,
  # and source are `nil` (BioRuby: `""`) and `#isoschizomers` is an empty
  # array (BioRuby: the comma-separated `String`). Suppliers are `Char`s,
  # and `supplier_names` is `nil` for a code missing from the suppliers
  # file. An `emboss_r` entry with no references is read correctly (BioRuby
  # merges it into the next entry). The YAML cache (`save_yaml` and
  # `load_yaml`) is not ported: the EMBOSS files are the offline cache, and
  # the core shard has no YAML dependency.
  class REBASE
    # Name of the enzyme file format, for `Bio::ParseError#format`.
    ENZYME_FORMAT = "REBASE emboss_e"
    # Name of the reference file format, for `Bio::ParseError#format`.
    REFERENCE_FORMAT = "REBASE emboss_r"
    # Name of the supplier file format, for `Bio::ParseError#format`.
    SUPPLIER_FORMAT = "REBASE emboss_s"

    # The line that ends each `emboss_r` entry.
    TERMINATOR = "//"

    # One restriction enzyme.
    class Enzyme
      # The enzyme name, such as `"EcoRI"`.
      getter name : String
      # The recognition sequence, in IUPAC codes, such as `"GAATTC"`.
      getter pattern : String
      # The length of `#pattern`, as the file gives it.
      getter length : Int32
      # The number of cuts, as the file gives it: 0 (unknown), 2, or 4.
      getter ncuts : Int32
      # The first cut on the primary (5') strand; 0 if none.
      getter primary_strand_cut1 : Int32
      # The first cut on the complementary (3') strand; 0 if none.
      getter complementary_strand_cut1 : Int32
      # The second cut on the primary strand; 0 if none.
      getter primary_strand_cut2 : Int32
      # The second cut on the complementary strand; 0 if none.
      getter complementary_strand_cut2 : Int32
      # The source organism, or `nil` without a references file.
      getter organism : String?
      # Other enzymes recognising the same site.
      getter isoschizomers : Array(String)
      # Methylation sites as REBASE writes them (`"2(5)"`), or `nil`.
      getter methylation : String?
      # Who supplied the enzyme's source strain, or `nil`.
      getter source : String?
      # The one-letter codes of commercial suppliers.
      getter suppliers : Array(Char)
      # The literature references.
      getter references : Array(Reference)

      @supplier_data : Hash(Char, String)

      def initialize(@name : String, @pattern : String, @length : Int32, @ncuts : Int32, @blunt : Bool,
                     @primary_strand_cut1 : Int32, @complementary_strand_cut1 : Int32,
                     @primary_strand_cut2 : Int32, @complementary_strand_cut2 : Int32, *,
                     @organism : String? = nil, @isoschizomers : Array(String) = [] of String,
                     @methylation : String? = nil, @source : String? = nil,
                     @suppliers : Array(Char) = [] of Char, @references : Array(Reference) = [] of Reference,
                     supplier_data : Hash(Char, String) = {} of Char => String)
        @supplier_data = supplier_data
      end

      # Returns `true` if the enzyme leaves blunt ends.
      def blunt? : Bool
        @blunt
      end

      # The name of each supplier in `#suppliers`, or `nil` for a code
      # missing from the suppliers file.
      def supplier_names : Array(String?)
        @suppliers.map { |code| @supplier_data[code]? }
      end

      # The cuts on the primary strand, without the zeros that mean none.
      def primary_strand_cuts : Array(Int32)
        {@primary_strand_cut1, @primary_strand_cut2}.reject(0).to_a
      end

      # The cuts on the complementary strand, without the zeros that mean
      # none.
      def complementary_strand_cuts : Array(Int32)
        {@complementary_strand_cut1, @complementary_strand_cut2}.reject(0).to_a
      end

      # Returns a copy with the fields of an `emboss_r` entry.
      protected def with_references(organism : String, isoschizomers : Array(String), methylation : String,
                                    source : String, suppliers : Array(Char), references : Array(Reference),
                                    supplier_data : Hash(Char, String)) : Enzyme
        Enzyme.new(@name, @pattern, @length, @ncuts, @blunt, @primary_strand_cut1, @complementary_strand_cut1,
          @primary_strand_cut2, @complementary_strand_cut2, organism: organism, isoschizomers: isoschizomers,
          methylation: methylation, source: source, suppliers: suppliers, references: references,
          supplier_data: supplier_data)
      end
    end

    include Enumerable({String, Enzyme})

    # Supplier names by one-letter code, from the suppliers file.
    getter supplier_data : Hash(Char, String)

    @data : Hash(String, Enzyme)
    @names : Array(String)
    @downcased : Set(String)

    # Reads the contents of `emboss_e`, and optionally of `emboss_r` and
    # `emboss_s`.
    def initialize(enzymes : String | IO, references : String | IO? = nil, suppliers : String | IO? = nil)
      @supplier_data = suppliers ? REBASE.parse_suppliers(suppliers) : {} of Char => String
      @data = REBASE.parse_enzymes(enzymes)
      if references
        REBASE.each_reference_entry(references) do |name, line_number, fields|
          enzyme = @data[name]? || raise ParseError.new("Enzyme #{name.inspect} is not in the enzyme file",
            format: REFERENCE_FORMAT, line_number: line_number, entry_id: name)
          @data[name] = enzyme.with_references(fields[:organism], fields[:isoschizomers], fields[:methylation],
            fields[:source], fields[:suppliers], fields[:references], @supplier_data)
        end
      end
      @names = @data.keys.sort!
      @downcased = @names.to_set(&.downcase)
    end

    # Reads the files at *enzymes* (`emboss_e`), and optionally *references*
    # (`emboss_r`) and *suppliers* (`emboss_s`).
    def self.read(enzymes : Path | String, references : Path | String? = nil,
                  suppliers : Path | String? = nil) : REBASE
      File.open(enzymes) do |enzyme_file|
        open_optional(references) do |reference_file|
          open_optional(suppliers) do |supplier_file|
            new(enzyme_file, reference_file, supplier_file)
          end
        end
      end
    end

    private def self.open_optional(path : Path | String?, & : File? -> REBASE) : REBASE
      return yield nil unless path
      File.open(path) { |file| yield file }
    end

    # The enzyme names, sorted.
    def enzymes : Array(String)
      @names.dup
    end

    # Returns `true` if *name* is an enzyme, ignoring case.
    def enzyme_name?(name : String) : Bool
      @downcased.includes?(name.downcase)
    end

    # The enzyme named *name* (case-sensitive). Raises `KeyError` if there is
    # none.
    def [](name : String) : Enzyme
      @data[name]
    end

    # The enzyme named *name* (case-sensitive), or `nil`.
    def []?(name : String) : Enzyme?
      @data[name]?
    end

    # The number of enzymes.
    def size : Int32
      @data.size
    end

    # Yields each enzyme's name and record, in file order.
    def each(& : {String, Enzyme} ->) : Nil
      @data.each { |name, enzyme| yield({name, enzyme}) }
    end

    # :nodoc:
    def self.parse_enzymes(input : String | IO) : Hash(String, Enzyme)
      data = {} of String => Enzyme
      each_line(input) do |line, line_number|
        next if line.blank? || line.starts_with?('#')
        columns = line.split
        name = columns[0]
        unless columns.size == 9
          raise ParseError.new("Expected 9 columns, found #{columns.size}", format: ENZYME_FORMAT,
            line_number: line_number, entry_id: name)
        end
        numbers = columns[2..].map_with_index do |column, index|
          column.to_i? || raise ParseError.new("Column #{index + 3} is not an integer: #{column.inspect}",
            format: ENZYME_FORMAT, line_number: line_number, entry_id: name)
        end
        unless numbers[2].in?(0, 1)
          raise ParseError.new("The blunt column must be 0 or 1, not #{numbers[2]}", format: ENZYME_FORMAT,
            line_number: line_number, entry_id: name)
        end
        if data.has_key?(name)
          raise ParseError.new("Duplicate enzyme", format: ENZYME_FORMAT, line_number: line_number, entry_id: name)
        end
        data[name] = Enzyme.new(name, columns[1], numbers[0], numbers[1], numbers[2] == 1, numbers[3], numbers[4],
          numbers[5], numbers[6])
      end
      data
    end

    # :nodoc:
    def self.parse_suppliers(input : String | IO) : Hash(Char, String)
      data = {} of Char => String
      each_line(input) do |line, line_number|
        next if line.blank? || line.starts_with?('#')
        unless match = line.match(/\A(\S)\s+(\S.*?)\s*\z/)
          raise ParseError.new("Expected a one-letter code and a name", format: SUPPLIER_FORMAT,
            line_number: line_number)
        end
        data[match[1][0]] = match[2]
      end
      data
    end

    # :nodoc:
    #
    # Yields the name, first line number, and fields of each `emboss_r`
    # entry.
    def self.each_reference_entry(input : String | IO, &) : Nil
      lines = [] of String
      start = 0_i64
      each_line(input) do |line, line_number|
        if lines.empty?
          next if line.blank? || line.starts_with?('#')
          start = line_number
        end
        if line.rstrip == TERMINATOR
          yield *reference_entry(lines, start)
          lines.clear
        else
          lines << line
        end
      end
      unless lines.empty?
        raise ParseError.new("Entry does not end with #{TERMINATOR}", format: REFERENCE_FORMAT,
          line_number: start, entry_id: lines[0].strip)
      end
    end

    private def self.reference_entry(lines : Array(String), start : Int64)
      name = lines[0].strip
      if lines.size < 7
        raise ParseError.new("Expected at least 7 lines, found #{lines.size}", format: REFERENCE_FORMAT,
          line_number: start, entry_id: name)
      end
      count = lines[6].strip.to_i? || raise ParseError.new("Expected a number of references, found #{lines[6].inspect}",
        format: REFERENCE_FORMAT, line_number: start + 6, entry_id: name)
      unless lines.size - 7 == count
        raise ParseError.new("Expected #{count} references, found #{lines.size - 7}", format: REFERENCE_FORMAT,
          line_number: start + 7, entry_id: name)
      end
      references = lines[7..].map { |line| raw_to_reference(line.strip) }
      fields = {
        organism:      lines[1].strip,
        isoschizomers: lines[2].split(',').map(&.strip).reject(&.empty?),
        methylation:   lines[3].strip,
        source:        lines[4].strip,
        suppliers:     lines[5].strip.chars,
        references:    references,
      }
      {name, start, fields}
    end

    # Parses one REBASE reference line into a `Bio::Reference`. The forms
    # are:
    #
    # ```text
    # Sato, H., Yamada, Y., (1990) J. Gen. Appl. Microbiol., vol. 36, pp. 273-277.
    # Grigaite, R., Maneliene, Z., Janulaitis, A., (2002) Nucleic Acids Res., vol. 30.
    # Maneliene, Z., Zakareviciene, L., Unpublished observations.
    # ```
    #
    # Authors come in `Surname, Initials` pairs. A published reference has
    # `(year) Journal`, then `vol. N` and optionally `pp. N-M`; an
    # unpublished one has the title `"Unpublished observations"`. Text in
    # neither form is kept as the title.
    def self.raw_to_reference(line : String) : Reference
      parts = line.split(", ")
      last = parts[-1]?
      if last.nil? || last.empty?
        return Reference.new
      elsif last.matches?(/\AUnpublished observations\.?\z/)
        return Reference.new(authors: author_pairs(parts[0...-1]), title: last.chomp('.'))
      end
      start = parts.index(&.matches?(/\A\(\d+\) /)) || return Reference.new(title: line)
      citation = parts[start..]
      citation[-1] = citation[-1].chomp('.')
      pages = citation.pop.lchop("pp. ") if citation.size > 1 && citation[-1].starts_with?("pp. ")
      volume = citation.pop.lchop("vol. ") if citation.size > 1 && citation[-1].starts_with?("vol. ")
      year, journal = citation.join(", ").split(' ', 2)
      Reference.new(authors: author_pairs(parts[0, start]), journal: journal,
        volume: volume, pages: pages, year: year.strip("()").to_i)
    end

    private def self.author_pairs(parts : Array(String)) : Array(String)
      parts.each_slice(2).map(&.join(", ")).to_a
    end

    private def self.each_line(input : String | IO, & : String, Int64 ->) : Nil
      input.each_line.with_index(1) { |line, number| yield line.chomp, number.to_i64 }
    end
  end
end
