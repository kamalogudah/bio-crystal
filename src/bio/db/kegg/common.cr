require "log"
require "../../errors"
require "../../reference"
require "../../sequence"
require "../../format_detector"
require "../../io/flat_file"
require "../tagged"

module Bio
  # KEGG flat-file databases: one class per database, each an
  # `Bio::KEGG::Entry` that reads the NCBI-style fields of one entry.
  #
  # | Class | Database | `Bio::FormatDetector` name |
  # | --- | --- | --- |
  # | `GENES` | genes (`b0529`) | `"KEGG GENES"` |
  # | `GENOME` | genomes (`T00005`) | `"KEGG GENOME"` |
  # | `ENZYME` | enzymes (`EC 1.1.1.1`) | `"KEGG ENZYME"` |
  # | `COMPOUND` | compounds (`C00025`) | `"KEGG COMPOUND"` |
  # | `GLYCAN` | glycans (`G00024`) | `"KEGG GLYCAN"` |
  # | `REACTION` | reactions (`R00006`) | `"KEGG REACTION"` |
  # | `ORTHOLOGY` | KO groups (`K02338`) | `"KEGG ORTHOLOGY"` |
  # | `PATHWAY` | pathway maps (`map00030`) | `"KEGG PATHWAY"` |
  # | `MODULE` | modules (`M00118`) | `"KEGG MODULE"` |
  # | `DRUG` | drugs (`D00063`) | `"KEGG DRUG"` |
  # | `BRITE` | BRITE entries | `"KEGG BRITE"` |
  #
  # `EXPRESSION` reads KEGG's tab-separated expression tables and
  # `Bio::KEGG::KGML` (a separate require) reads KGML pathway XML.
  #
  # ```
  # require "bio-crystal/bio/db/kegg"
  #
  # entry = Bio::KEGG::COMPOUND.new(File.read("C00025.compound"))
  # entry.entry_id # => "C00025"
  # entry.dblinks  # => {"CAS" => ["56-86-0"], "PubChem" => ["3327"], ...}
  #
  # Bio::FlatFile.open(Bio::KEGG::GENES, "eco.genes") { |file| file.each { |gene| puts gene.entry_id } }
  # Bio::FlatFile.auto("unknown.kegg") { |file| file.each { |entry| puts entry.class } }
  # ```
  #
  # Entries are separated by `///` lines. The first line of each is its
  # `ENTRY` field, whose last word names the database, and requiring a class
  # registers it with `Bio::FormatDetector` and `Bio::FlatFile::AutoDetect`
  # under its name.
  #
  # ## Differences from BioRuby
  #
  # BioRuby's `Bio::KEGG` is a class with nested entry classes; here it is a
  # module, and every entry class inherits from `Bio::KEGG::Entry`. The
  # `*AsHash` mixins of `Bio::KEGG::Common` are Crystal modules that require
  # the matching `*_as_strings` method at compile time. A missing field is
  # `nil` for text and empty for lists and hashes (BioRuby gives `""`).
  # Accessors parse on each call instead of caching in a mutable hash.
  module KEGG
    # The line that ends each entry.
    TERMINATOR = "///"

    # Width of the tag column.
    TAG_SIZE = 12

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.kegg")

    # :nodoc:
    #
    # *entry* up to its `///` line. Raises `Bio::ParseError` if anything but
    # blank lines follows it.
    def self.before_terminator(entry : String, format : String, line_number : Int64) : String
      lines = entry.lines(chomp: false)
      index = lines.index { |line| line.rstrip == TERMINATOR } || return entry
      if extra = (index + 1...lines.size).find { |i| !lines[i].blank? }
        raise ParseError.new("Text after the /// line", format: format, line_number: line_number + extra)
      end
      lines[0, index].join
    end

    # The database named by the last word of an `ENTRY` line.
    private ENTRY_KINDS = {
      "Module" => "KEGG MODULE", "Pathway" => "KEGG PATHWAY", "KO" => "KEGG ORTHOLOGY",
      "Drug" => "KEGG DRUG", "Glycan" => "KEGG GLYCAN", "Enzyme" => "KEGG ENZYME",
      "Compound" => "KEGG COMPOUND", "Reaction" => "KEGG REACTION", "Genome" => "KEGG GENOME",
      "BRITE" => "KEGG BRITE",
    }

    # The database named by the `ENTRY` line at the start of *head*, as a
    # `Bio::FormatDetector` name (`"KEGG COMPOUND"`), or `nil` if *head* does
    # not start with one.
    #
    # The database is the line's last word (`Compound`, `Pathway`, `KO`, ...),
    # or `Module` after `Pathway` for modules. Gene entries have the gene type
    # (`CDS`, `tRNA`, `gene`, `Contig`, ...) as their second word instead.
    def self.entry_kind(head : Bytes) : String?
      size = head.index('\n'.ord.to_u8) || head.size
      line = String.new(head[0, size]).rchop('\r')
      return unless line.starts_with?("ENTRY") && line.size > TAG_SIZE
      return if !line[5...TAG_SIZE].blank? || line[TAG_SIZE].ascii_whitespace?
      words = line[TAG_SIZE..].split
      ENTRY_KINDS[words.last]? ||
        ("KEGG GENES" if words.size >= 3 && words[1].matches?(/\A(?:CDS|gene|\w*RNA|Contig)\z/))
    end

    # Base class of the KEGG flat-file entries.
    #
    # Each subclass defines `FORMAT_NAME`, the name it is detected and
    # reported under. The `ENTRY` line's first word is `#entry_id` unless a
    # subclass says otherwise.
    #
    # Errors name the subclass's format and the line: text after the `///`
    # line and text before the first field raise `Bio::ParseError`, as does
    # invalid UTF-8 unless the entry is read with *lenient*, which logs it and
    # replaces each invalid byte with U+FFFD.
    abstract class Entry < KEGGDB
      # Position of the entry in the input it was read from.
      getter line_number : Int64
      getter byte_offset : Int64

      # Parses *entry*, the text of one entry. The `///` line is optional.
      # *line_number* and *byte_offset* are the entry's position in a larger
      # input, for errors.
      macro inherited
        def initialize(entry : String, *, lenient : Bool = false, line_number : Int64 = 1_i64,
                       byte_offset : Int64 = 0_i64)
          super(entry, FORMAT_NAME, lenient, line_number, byte_offset)
        end
      end

      # :nodoc:
      def initialize(entry : String, format : String, lenient : Bool, @line_number : Int64, @byte_offset : Int64)
        entry = TaggedFields.checked_encoding(entry, format: format, line_number: line_number,
          byte_offset: byte_offset, lenient: lenient, log: Log)
        super(KEGG.before_terminator(entry, format, line_number), TAG_SIZE, format: format,
          line_number: line_number, byte_offset: byte_offset)
      end

      # A splitter that cuts input at `ENTRY` lines and `///` terminators.
      def self.flat_file_splitter : FlatFile::Splitter
        FlatFile::Delimited.new({{ @type.constant("FORMAT_NAME") }}, header: "ENTRY", terminator: TERMINATOR, log: Log)
      end

      # Parses one raw entry.
      def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : self
        new(entry.to_s, lenient: lenient, line_number: entry.line_number, byte_offset: entry.byte_offset)
      end

      # Returns `true` if *head* starts with an `ENTRY` line of this
      # database (see `Bio::KEGG.entry_kind`).
      def self.detect?(head : Bytes) : Bool
        KEGG.entry_kind(head) == {{ @type.constant("FORMAT_NAME") }}
      end

      def format_name : String
        {{ @type.constant("FORMAT_NAME") }}
      end

      # The `ENTRY` field: identifier, then the database or entry type.
      def entry : String?
        fetch("ENTRY")
      end

      # The first word of the `ENTRY` field.
      def entry_id : String?
        entry.try(&.split.first?)
      end

      # The entry as a `Bio::Sequence` with no residues.
      def to_biosequence : Sequence
        Sequence.new("", entry_id: entry_id, definition: definition)
      end

      # Items of a field separated by `;`, as KEGG writes names and compound
      # lists.
      protected def semicolon_list(tag : String) : Array(String)
        fetch(tag).try(&.split(/\s*;\s*/, remove_empty: true)) || [] of String
      end

      # Words of a field.
      protected def word_list(tag : String) : Array(String)
        fetch(tag).try(&.split) || [] of String
      end
    end

    # Field readers shared by several KEGG databases. Each `*AsHash` module
    # turns the lines that the including class's `*_as_strings` method
    # returns into a hash, and requires that method at compile time.
    module Common
      # `REFERENCE` fields as `Bio::Reference`s: the PubMed ID and any comment
      # from the `REFERENCE` line, and the `AUTHORS`, `TITLE`, and `JOURNAL`
      # subfields.
      #
      # `JOURNAL` is split into journal, volume, pages, and year when it is
      # written `Journal Volume:Pages (Year)` (with an optional
      # `[UI:<medline>]` after the year), or into journal and year when it is
      # `Journal (Year)`; otherwise it is all journal. Authors are separated by
      # `, ` and a final ` and `.
      module References
        def references : Array(Reference)
          fields("REFERENCE").map { |text| kegg_reference(subfields(text)) }
        end

        private def kegg_reference(parts : Array(String)) : Reference
          pubmed = medline = journal = volume = pages = title = nil
          year = nil
          authors = [] of String
          comments = [] of String
          parts.each do |part|
            text = part.lines.map { |line| tag_cut(line) }.join(' ').split.join(' ')
            case part.lstrip.split(2).first?
            when "REFERENCE"
              if match = text.match(/\APMID:(\d+)\s*/)
                pubmed = match[1]
                text = match.post_match
              end
              comments << text unless text.empty?
            when "AUTHORS"
              authors = kegg_authors(text)
            when "TITLE"
              title = text
            when "JOURNAL"
              journal, volume, pages, year, medline = kegg_journal(text)
            end
          end
          Reference.new(authors: authors, title: title, journal: journal, volume: volume.presence,
            pages: pages, year: year, pubmed: pubmed, medline: medline, comments: comments)
        end

        # Names separated by `, ` and a final ` and `, as `Surname, Initials`.
        private def kegg_authors(text : String) : Array(String)
          names = text.split(", ")
          names.concat(names.pop.split(/\s+and\s+/)) unless names.empty?
          names.map(&.sub(',', ", "))
        end

        # `JOURNAL` as journal, volume, pages, year, and MEDLINE UI.
        private def kegg_journal(text : String) : {String, String?, String?, Int32?, String?}
          if match = text.match(/\A(.*) (\d*(?:\([^)]+\))?):(\d+-\d+) \((\d+)\)\z/)
            {match[1], match[2], match[3], match[4].to_i?, nil}
          elsif match = text.match(/\A(.*) (\d+):(\d+-\d+) \((\d+)\) \[UI:(\d+)\]\z/)
            {match[1], match[2], match[3], match[4].to_i?, match[5]}
          elsif match = text.match(/\A(.*) \((\d+)\)\z/)
            {match[1], nil, nil, match[2].to_i?, nil}
          else
            {text, nil, nil, nil, nil}
          end
        end
      end

      # `DBLINKS` lines (`"CAS: 56-86-0"`) as a hash from database to IDs.
      # A database named on more than one line gets the IDs of all of them.
      module DblinksAsHash
        abstract def dblinks_as_strings : Array(String)

        def dblinks_as_hash : Hash(String, Array(String))
          hash = {} of String => Array(String)
          dblinks_as_strings.each do |line|
            db, _, ids = line.partition(/:\s*/)
            (hash[db] ||= [] of String).concat(ids.split)
          end
          hash
        end

        # The same as `#dblinks_as_hash`.
        def dblinks : Hash(String, Array(String))
          dblinks_as_hash
        end
      end

      # Pathway lines (`"map00010  Glycolysis"`, with or without a `PATH:`
      # prefix) as a hash from pathway ID to name.
      module PathwaysAsHash
        abstract def pathways_as_strings : Array(String)

        def pathways_as_hash : Hash(String, String?)
          KEGG::Common.id_hash(pathways_as_strings, /\APATH:\s+/)
        end

        # The same as `#pathways_as_hash`.
        def pathways : Hash(String, String?)
          pathways_as_hash
        end
      end

      # `ORTHOLOGY` lines (`"K00001  alcohol dehydrogenase"`, with or without a
      # `KO:` prefix) as a hash from KO ID to definition.
      module OrthologsAsHash
        abstract def orthologs_as_strings : Array(String)

        def orthologs_as_hash : Hash(String, String?)
          KEGG::Common.id_hash(orthologs_as_strings, /\AKO:\s+/)
        end

        # The same as `#orthologs_as_hash`.
        def orthologs : Hash(String, String?)
          orthologs_as_hash
        end
      end

      # `GENES` lines (`"HSA: 124(ADH1A) 125(ADH1B)"`) as a hash from the
      # lowercase organism code to gene IDs, without the names in brackets.
      module GenesAsHash
        abstract def genes_as_strings : Array(String)

        def genes_as_hash : Hash(String, Array(String))
          hash = {} of String => Array(String)
          genes_as_strings.each do |line|
            name, *list = line.split
            hash[name.downcase.sub(':', "")] = list.map(&.sub(/\(.*\)/, ""))
          end
          hash
        end

        # The same as `#genes_as_hash`.
        def genes : Hash(String, Array(String))
          genes_as_hash
        end
      end

      # `MODULE` lines (`"M00001  Glycolysis"`) as a hash from module ID to
      # name.
      module ModulesAsHash
        abstract def modules_as_strings : Array(String)

        def modules_as_hash : Hash(String, String?)
          KEGG::Common.id_hash(modules_as_strings)
        end

        # The same as `#modules_as_hash`.
        def modules : Hash(String, String?)
          modules_as_hash
        end
      end

      # `DISEASE` lines (`"H00001  Alzheimer disease"`) as a hash from disease
      # ID to name.
      module DiseasesAsHash
        abstract def diseases_as_strings : Array(String)

        def diseases_as_hash : Hash(String, String?)
          KEGG::Common.id_hash(diseases_as_strings)
        end

        # The same as `#diseases_as_hash`.
        def diseases : Hash(String, String?)
          diseases_as_hash
        end
      end

      # :nodoc:
      #
      # Lines `"ID  text"` as a hash from ID to text (`nil` if there is
      # none), after removing *prefix*.
      def self.id_hash(lines : Array(String), prefix : Regex? = nil) : Hash(String, String?)
        lines.each_with_object({} of String => String?) do |line, hash|
          line = line.sub(prefix, "") if prefix
          id, _, text = line.strip.partition(/\s+/)
          hash[id] = text.presence
        end
      end

      # :nodoc:
      #
      # EC numbers in an `ENZYME` field; old entries add a name in brackets
      # after each, which is kept (`"1.4.1.2 (D)"`).
      def self.enzymes(field : String?) : Array(String)
        field = field || return [] of String
        pattern = field.includes?('(') ? /\S+ \(\S+\)/ : /\S+/
        field.scan(pattern).map(&.[0])
      end
    end
  end
end
