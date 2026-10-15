require "log"
require "../db"
require "../errors"
require "../format_detector"
require "../io/flat_file"
require "../sequence"
require "./tagged"
require "./fasta"
require "./insdc/feature_table"
require "./insdc/feature_table_writer"
require "./embl/common"
require "./embl/id_line"

module Bio
  # One EMBL entry: the nucleotide flat-file format of ENA, the European
  # member of INSDC.
  #
  # ```
  # Bio::FlatFile.open(Bio::EMBL, "records.embl.gz") do |file|
  #   file.each do |entry|
  #     entry.entry_id                # => "AB090716"
  #     entry.molecule_type           # => "genomic DNA"
  #     entry.os.try(&.name)          # => "Haplochromis sp. 'muzu, rukwa'"
  #     entry.features.map(&.feature) # => ["source", "CDS", "exon"]
  #     entry.to_biosequence.output(:embl)
  #   end
  # end
  # ```
  #
  # Entries are read one at a time from any `IO` (`Bio::FlatFile.open`, or
  # `.auto` for detected input), so memory is bounded by the largest entry.
  # `Bio::UniProtKB` reads the protein entries that share this layout.
  #
  # ## Fields
  #
  # Every field is parsed when the entry is created, so malformed input
  # raises there. The method names are BioRuby's.
  #
  # | Line | Methods |
  # | --- | --- |
  # | `ID` | `#id_line` (`IdLine`), `#entry_id`, `#sequence_version`, `#topology`, `#molecule_type`, `#data_class`, `#division`, `#sequence_length` |
  # | `AC`, `SV` | `#accessions`, `#accession`, `#sv`, `#version` |
  # | `PR` | `#project` |
  # | `DT` | `#dt`, `#date_created`, `#date_modified`, `#release_created`, `#release_modified`, `#entry_version` |
  # | `DE` | `#definition`, whitespace collapsed |
  # | `KW` | `#keywords`, without the final `.` |
  # | `OS`, `OC`, `OG` | `#species`, `#os`, `#classification`, `#organelle` |
  # | `RN` ... `RL` | `#references` (`Bio::Reference`) |
  # | `DR` | `#dblinks`, `#dr` (grouped) |
  # | `CC` | `#comment`, line breaks kept |
  # | `FT` | `#features` (`Bio::Feature`), `#each_cds`, `#each_gene` |
  # | `SQ` | `#seq`, `#naseq`, `#sq` (the counts on the `SQ` line) |
  # | `CO` | `#contig` |
  #
  # Other lines (`AH`, `AS`, `FH`, ...) are kept as text: use `get`,
  # `fetch`, and the other tag accessors of `Bio::EMBLDB`.
  #
  # ### Dates
  #
  # `DT   25-OCT-2002 (Rel. 73, Created)` gives `date_created`
  # `"25-OCT-2002"` and `release_created` `"73"`;
  # `DT   14-NOV-2006 (Rel. 89, Last updated, Version 3)` gives
  # `date_modified`, `release_modified` `"89"`, and `entry_version` 3. A
  # line is the creation date if it says `Created`, otherwise the update.
  # Dates stay text.
  #
  # ### References
  #
  # `RN   [1]` gives `embl_gb_record_number`; `RP` the `sequence_position`
  # (`"1-166"`); `RC` one entry of `comments`; `RX   DOI; ...` and
  # `RX   PUBMED; ...` (and `MEDLINE`) the `doi`, `pubmed`, and `medline`.
  # `RA   Terai Y., Mayer W.E.;` gives the authors `"Terai, Y."` and
  # `"Mayer, W.E."` (a comma before the last word), and each `RG` line
  # adds a consortium after them, as BioRuby does. `RT` is the `title`
  # without its quotes and `;` (`RT   ;` gives none). An `RL` of the form
  # `Proc. Natl. Acad. Sci. U.S.A. 99(24):15501-15506(2002).` is split into
  # `journal`, `volume`, `issue`, `pages`, and `year`; any other text is the
  # `journal`.
  #
  # ### Feature table
  #
  # `FT` lines are an INSDC feature table with the same columns as GenBank's
  # (key at column 6, location and qualifiers at column 22), read by the
  # same rules: see "Feature table" in `Bio::GenBank`.
  #
  # ### Sequence
  #
  # Each line after `SQ` is residues in groups of ten, then the number of
  # residues up to the end of that line. The residues are kept in the case
  # written. When there is an `SQ` line, the residue count must equal the
  # length on the `ID` line and on the `SQ` line. Assembly records have a
  # `CO` line instead and an empty `#seq`.
  #
  # ## Errors
  #
  # Malformed input raises `Bio::ParseError` with the format (`"EMBL"`), the
  # line number and byte offset of the offending line or byte in the whole
  # input, and the entry ID once the `ID` line is read. With `lenient: true`
  # each is logged to `Log` (source `bio.embl`) and recovered from:
  #
  # | Malformed input | Strict | Lenient |
  # | --- | --- | --- |
  # | Bytes that are not valid UTF-8 | raises | replaces each with U+FFFD |
  # | An `ID` field that does not fit `IdLine` | raises | keeps the fields it could read |
  # | No `ID` line, or lines before it | raises | reads the entry anyway |
  # | Two `ID` lines in one entry | raises | raises |
  # | A `DT` line without a `dd-MMM-yyyy` date | raises | ignores the line |
  # | A reference not starting with `RN`, or an `RN` without `[n]` | raises | reads it without a number |
  # | An unknown reference line code (`RZ`) | raises | ignores the line |
  # | A `DR` line that is not `database; identifier` | raises | skips it |
  # | The feature-table cases of `Bio::GenBank` | raises | as in `Bio::GenBank` |
  # | An `SQ` line that is not `Sequence n BP; ...`, or a count past `Int64::MAX` | raises | ignores the counts |
  # | A second `SQ` line | raises | raises |
  # | A sequence line without the residue count at its end | raises | reads the line without it |
  # | A residue count that does not match the residues so far | raises | ignores the count |
  # | A sequence byte that is not a letter, `*`, `-`, or `.` | raises | drops the byte |
  # | `ID` or `SQ` length differs from the residues | raises | keeps the residues |
  #
  # The splitter (a `Bio::FlatFile::Delimited` with header `ID` and
  # terminator `//`) handles entry boundaries; see its table.
  #
  # ## Conversion
  #
  # `#to_biosequence` gives a `Bio::Sequence` with `seq`, `entry_id`,
  # `definition`, `topology`, `molecule_type`, `data_class`, `division`,
  # `date_created`, `date_modified`, `release_created`, `release_modified`,
  # `entry_version`, `sequence_version`, `primary_accession`,
  # `secondary_accessions`, `id_namespace` (`"EMBL"`), `keywords`, `species`
  # (the `OS` text), `classification`, `organelle`, `comments`,
  # `references`, `dblinks`, and `features`. `PR`, `CO`, and the `SQ` counts
  # have no `Bio::Sequence` field and are not converted.
  # `Bio::EMBL::Writer` writes the record back; see it for what a round trip
  # keeps.
  #
  # ## Detection
  #
  # Requiring this file registers `"EMBL"` (an `ID` line whose length is in
  # `BP`) with `Bio::FormatDetector`, this class with
  # `Bio::FlatFile::AutoDetect`, and the `"embl"` output format.
  #
  # ## Differences from BioRuby
  #
  # Fields are parsed eagerly and errors raise instead of giving empty
  # values. Missing fields are `nil` rather than `""`. `#seq` is a `String`;
  # `#naseq` gives a `Bio::Sequence::NA`. Dates are kept as text. `#os` is
  # one `Organism` rather than a list of hashes, and `#organelle` replaces
  # `og`. `#id_line` and `#dt` return structs and hashes without a key
  # argument. Qualifier values are always `String`s.
  class EMBL < EMBLDB
    include EMBLDB::Common

    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "EMBL"

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.embl")

    # :nodoc:
    DATE = /\A(\d{1,2}-[A-Z]{3}-\d{4})\s*(?:\((.*)\))?\.?\z/

    # Position of the entry in the input it was read from.
    getter line_number : Int64
    getter byte_offset : Int64

    # The parsed `ID` line.
    getter id_line : IdLine = IdLine.new

    # The `DT` lines without their line code: `"created"` and `"updated"`.
    getter dt = {} of String => String

    getter date_created : String?
    getter date_modified : String?
    getter release_created : String?
    getter release_modified : String?

    # The `Version` on the last-updated `DT` line.
    getter entry_version : Int32?

    # The counts on the `SQ` line: `"ntlen"`, `"a"`, `"c"`, `"g"`, `"t"`,
    # and `"other"`. Empty without one.
    getter sq = {} of String => Int64

    # Parses *entry*, the text of one EMBL entry. *line_number* and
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
      parse_sequence.try { |(text, at_line, at_offset)| parse_sq_header(text, at_line, at_offset) }
      check_length(@id_line.length, "ID", @id_line_number, @id_offset)
    end

    # A splitter that cuts input at `ID` lines and `//` terminators.
    def self.flat_file_splitter : FlatFile::Splitter
      FlatFile::Delimited.new(FORMAT_NAME, header: "ID ", terminator: "//", log: Log)
    end

    # Parses one raw entry.
    def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : EMBL
      new(entry.to_s, lenient: lenient, line_number: entry.line_number, byte_offset: entry.byte_offset)
    end

    def format_name : String
      FORMAT_NAME
    end

    private def log : ::Log
      Log
    end

    private def dr_link(text : String) : Sequence::DBLink
      Sequence::DBLink.parse_embl_dr_line(text)
    end

    private def numbered_sequence? : Bool
      true
    end

    private def uniprot? : Bool
      false
    end

    # The entry name on the `ID` line: the primary accession since EMBL
    # release 87.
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

    # The molecule type, for example `"genomic DNA"`.
    def molecule_type : String?
      @id_line.molecule_type
    end

    # :ditto:
    def molecule : String?
      molecule_type
    end

    def data_class : String?
      @id_line.data_class
    end

    def division : String?
      @id_line.division
    end

    def topology : Topology
      @id_line.topology
    end

    # The sequence length on the `ID` line.
    def sequence_length : Int64?
      @id_line.length
    end

    # :ditto:
    def seqlen : Int64?
      sequence_length
    end

    # The versioned accession: the `SV` line of the earlier layout, or the
    # entry name and `ID` version (`"AB090716.1"`).
    def sv : String?
      fetch("SV").try(&.chomp(';').presence) ||
        entry_id.try { |name| @id_line.sequence_version.try { |number| "#{name}.#{number}" } }
    end

    # The sequence version: the number after the `.` of `#sv`.
    def version : Int32?
      @id_line.sequence_version || sv.try(&.partition('.')[2].to_i32?)
    end

    # The same as `#version`.
    def sequence_version : Int32?
      version
    end

    # The project identifiers on the `PR` line, without `Project:`.
    def project : Array(String)
      fetch("PR").try { |text| split_list(text).map(&.lchop("Project:").strip).reject(&.empty?) } || [] of String
    end

    # :ditto:
    def pr : Array(String)
      project
    end

    # The `CO` instructions with whitespace removed, or `nil`.
    def contig : String?
      text = get("CO") || return
      String.build do |io|
        text.each_line { |line| tag_cut(line).each_char { |char| io << char unless char.ascii_whitespace? } }
      end.presence
    end

    # :ditto:
    def co : String?
      contig
    end

    # The same as `#definition`.
    def de : String?
      @definition
    end

    # The same as `#comment`.
    def cc : String?
      @comment
    end

    # The `FH` header text, whitespace collapsed.
    def fh : String?
      fetch("FH")
    end

    # The residues as a `Bio::Sequence::NA`.
    def naseq : Sequence::NA
      Sequence::NA.new(@seq)
    end

    # :ditto:
    def ntseq : Sequence::NA
      naseq
    end

    # `"EMBL"`, the namespace of the accession.
    def id_namespace : String
      "EMBL"
    end

    def_to_biosequence :entry_id, :definition, :topology, :molecule_type, :data_class, :division,
      :date_created, :date_modified, :release_created, :release_modified, :entry_version,
      :sequence_version, :primary_accession, :secondary_accessions, :id_namespace, :keywords,
      :species, :classification, :organelle, :references, :dblinks, :features,
      seq: @seq, comments: @comment

    private def parse_id_line(line : String, line_number : Int64, byte_offset : Int64) : Nil
      name = line[2..].split(/[\s;]+/, remove_empty: true).first?
      @id_line = IdLine.parse(line) do |message|
        recover parse_error(message, line_number, byte_offset, name), "kept the fields that could be read"
      end
    end

    private def parse_dates : Nil
      each_field_at("DT") do |text, line_number, byte_offset, crlf|
        each_line_at(text, line_number, byte_offset, crlf) do |line, at_line, at_offset|
          data = tag_cut(line).strip
          match = DATE.match(data)
          unless match
            recover parse_error("Expected 'DT   dd-MMM-yyyy (...)', found #{data.inspect}", at_line, at_offset),
              "ignored the line"
            next
          end
          release = version = nil
          created = false
          (match[2]? || "").split(',').each do |part|
            part = part.strip
            if found = /\ARel\.\s*(\S+)\z/.match(part)
              release = found[1]
            elsif found = /\AVersion\s*(\d+)\z/.match(part)
              version = found[1].to_i32?
            elsif part == "Created"
              created = true
            end
          end
          if created
            @dt["created"] = data
            @date_created = match[1]
            @release_created = release
          else
            @dt["updated"] = data
            @date_modified = match[1]
            @release_modified = release
            @entry_version = version
          end
        end
      end
    end

    # `Sequence 166 BP; 29 A; 42 C; 41 G; 54 T; 0 other;`
    private def parse_sq_header(text : String, line_number : Int64, byte_offset : Int64) : Nil
      match = /\ASequence\s+(\d+)\s+BP;\s*(\d+)\s+A;\s*(\d+)\s+C;\s*(\d+)\s+G;\s*(\d+)\s+T;\s*(\d+)\s+other;?\z/.match(text)
      unless match
        recover parse_error("Expected 'SQ   Sequence n BP; n A; n C; n G; n T; n other;', found #{text.inspect}",
          line_number, byte_offset), "ignored the counts"
        return
      end
      counts = (1..6).map { |index| match[index].to_i64? }
      unless counts.all?
        recover parse_error("SQ count too large in #{text.inspect}", line_number, byte_offset), "ignored the counts"
        return
      end
      {"ntlen", "a", "c", "g", "t", "other"}.zip(counts) { |key, count| @sq[key] = count.not_nil! }
      check_length(@sq["ntlen"], "SQ", line_number, byte_offset)
    end

    # Returns `true` if *head* starts with an `ID` line whose length is in
    # `BP`.
    def self.detect?(head : Bytes) : Bool
      EMBLDB.id_unit(head) == "BP"
    end
  end
end

require "./embl/writer"

Bio::FormatDetector.register(Bio::EMBL::FORMAT_NAME) { |head| Bio::EMBL.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::EMBL::FORMAT_NAME, Bio::EMBL)
Bio::Sequence::Format.register("embl", Bio::EMBL::Formatter.new)
