require "log"
require "../db"
require "../errors"
require "../format_detector"
require "../io/flat_file"
require "../sequence"
require "./tagged"
require "./fasta"
require "./genbank/locus"
require "./insdc/feature_table"
require "./insdc/feature_table_writer"
require "./genbank/common"

module Bio
  # One GenBank entry: the nucleotide flat-file format of NCBI, which DDBJ
  # and RefSeq share.
  #
  # ```
  # Bio::FlatFile.open(Bio::GenBank, "records.gb.gz") do |file|
  #   file.each do |entry|
  #     entry.entry_id                      # => "SCU49845"
  #     entry.accession                     # => "U49845"
  #     entry.organism                      # => "Saccharomyces cerevisiae"
  #     entry.features.map(&.feature).uniq! # => ["source", "mRNA", "CDS", "gene"]
  #     entry.to_biosequence.output(:genbank)
  #   end
  # end
  # ```
  #
  # Entries are read one at a time from any `IO` (`Bio::FlatFile.open`, or
  # `.auto` for detected input), so memory is bounded by the largest entry.
  # `Bio::GenPept` reads the protein form of the format. `Bio::RefSeq` and
  # `Bio::DDBJ` are aliases of this class: their records have the same
  # layout, and `#to_biosequence` names the RefSeq namespace from the
  # accession.
  #
  # ## Fields
  #
  # Every field is parsed when the entry is created, so malformed input
  # raises there. The method names are BioRuby's.
  #
  # | Field | Methods |
  # | --- | --- |
  # | `LOCUS` | `#locus` (`Locus`), `#entry_id`, `#length`, `#strand`, `#natype`, `#circular`, `#division`, `#date` |
  # | `DEFINITION` | `#definition`, whitespace collapsed |
  # | `ACCESSION`, `VERSION` | `#accessions`, `#versions`, `#acc_version`, `#accession`, `#version`, `#gi` |
  # | `DBLINK` | `#dblinks` (one `DBLink` per identifier), `#dblink` (grouped) |
  # | `KEYWORDS` | `#keywords`, without the final `.` |
  # | `SOURCE`, `ORGANISM` | `#source`, `#common_name`, `#organism`, `#taxonomy`, `#classification` |
  # | `REFERENCE` | `#references` (`Bio::Reference`) |
  # | `COMMENT` | `#comment`, line breaks kept |
  # | `FEATURES` | `#features` (`Bio::Feature`), `#each_cds`, `#each_gene` |
  # | `ORIGIN` | `#seq`, `#naseq`, `#seq_len`, `#origin` |
  # | `CONTIG`, `NID`, `SEGMENT`, `BASE COUNT` | `#contig`, `#nid`, `#segment`, `#basecount` |
  #
  # Other fields (`PROJECT`, `PRIMARY`, `WGS`, ...) are kept as text: use
  # `get`, `fetch`, and the other tag accessors of `Bio::NCBIDB`.
  #
  # ### References
  #
  # `AUTHORS` `Roemer,T., Madden,K. and Snyder,M.` gives the authors
  # `"Roemer, T."`, `"Madden, K."`, and `"Snyder, M."`. A `JOURNAL` of the
  # form `Genes Dev. 10 (7), 777-793 (1996)` is split into `journal`,
  # `volume`, `issue`, `pages`, and `year`; any other text is the `journal`.
  # The `REFERENCE` line gives `embl_gb_record_number` and a
  # `sequence_position` of `"1-5028"` for `(bases 1 to 5028)` (ranges joined
  # with `", "`); `(sites)` gives none. `MEDLINE`, `PUBMED`, and each
  # `REMARK` (in `comments`) are kept. `CONSRTM` has no `Bio::Reference`
  # field and is dropped.
  #
  # ### Feature table
  #
  # A feature key starts at column 6 and its location at column 22; lines
  # starting at column 22 continue the location or hold qualifiers.
  #
  # * A location may continue over several lines; they are joined without
  #   whitespace, and `Bio::Feature#position` keeps the text unparsed (see
  #   `Bio::Feature`).
  # * A qualifier is `/name`, `/name=value`, or `/name="value"`. A quoted
  #   value runs to its closing quote over any number of lines, which are
  #   joined with one space, except `/translation`, which is joined without
  #   one; `""` inside it is one `"`, and a line inside it may begin with
  #   `/`. An unquoted value continues on lines that do not begin with `/`,
  #   joined without whitespace. `Bio::Feature::Qualifier#quoted?` records
  #   which form was read.
  #
  # ### Sequence
  #
  # Each line after `ORIGIN` is the one-based position of its first residue,
  # then the residues in groups. The residues are kept in the case written.
  # When there is an `ORIGIN`, its residue count must equal the `LOCUS`
  # length. Assembly records have a `CONTIG` instead and an empty `#seq`.
  #
  # ## Errors
  #
  # Malformed input raises `Bio::ParseError` with the format (`"GenBank"`),
  # the line number and byte offset of the offending line or byte in the
  # whole input, and the entry ID once the `LOCUS` line is read. With
  # `lenient: true` each is logged to `Log` (source `bio.genbank`) and
  # recovered from:
  #
  # | Malformed input | Strict | Lenient |
  # | --- | --- | --- |
  # | Bytes that are not valid UTF-8 | raises | replaces each with U+FFFD |
  # | A `LOCUS` field that does not fit `Locus` | raises | keeps the fields it could read |
  # | No `LOCUS` line, or fields before it | raises | reads the entry anyway |
  # | Two `LOCUS` lines in one entry | raises | raises |
  # | A feature line indented other than 5 or 21+ columns | raises | reads it as a continuation |
  # | A location or qualifier before the first feature key | raises | skips the line |
  # | A feature key without a location | raises | skips the feature |
  # | A qualifier name that is empty or has whitespace | raises | skips the qualifier |
  # | A quoted value without its closing quote | raises | ends it with its feature |
  # | Text after a closing quote, or a line that is not a qualifier after one | raises | ignores the text |
  # | A `REFERENCE` line without a number, or an unknown position | raises | ignores the part it cannot read |
  # | A `DBLINK` item that is not `database: id, ...` | raises | skips it |
  # | A sequence line not starting with the position of its first residue | raises | ignores the position |
  # | A sequence byte that is not a letter, `*`, `-`, or `.` | raises | drops the byte |
  # | `LOCUS` length differs from the residues after `ORIGIN` | raises | keeps the residues |
  #
  # The splitter (a `Bio::FlatFile::Delimited` with header `LOCUS` and
  # terminator `//`) handles entry boundaries; see its table.
  #
  # ## Conversion
  #
  # `#to_biosequence` gives a `Bio::Sequence` with `seq`, `entry_id`,
  # `definition`, `topology`, `molecule_type` (`"protein"` for a length in
  # `aa`), `strandedness`, `division`, `date_modified` (the `LOCUS` date as
  # written), `primary_accession` (`#accession`), `secondary_accessions`,
  # `sequence_version`, `other_seqids` (the GI number as
  # `DBLink("GI", number)`), `id_namespace` (`"RefSeq"` for an accession with
  # `_`, `"GenBank"` for any other, `nil` without one), `keywords`, `species` (`ORGANISM`),
  # `classification`, `comments`, `references`, `dblinks`, and `features`.
  # The `SOURCE` common name, `CONTIG`, and the other fields have no
  # `Bio::Sequence` field and are not converted. `Bio::GenBank::Writer`
  # writes the record back; see it for what a round trip keeps.
  #
  # ## Detection
  #
  # Requiring this file registers `"GenBank"` (a `LOCUS` line with a length
  # in `bp` or `rc`) and `"GenPept"` (in `aa`) with `Bio::FormatDetector`,
  # this class and `Bio::GenPept` with `Bio::FlatFile::AutoDetect`, and the
  # `"genbank"` output format.
  #
  # ## Differences from BioRuby
  #
  # Fields are parsed eagerly and errors raise instead of giving empty
  # values. Missing fields are `nil` rather than `""`. `#seq` is a `String`;
  # `#naseq` gives a `Bio::Sequence::NA`. Dates are kept as text.
  # `LOCUS` is read word by word instead of by column. Qualifier values are
  # always `String`s (BioRuby converts `/codon_start` to an integer and
  # `/translation` to a sequence, and gives `true` for `/pseudo`, which is a
  # `nil` value here). `Bio::RefSeq` and `Bio::DDBJ` are aliases rather than
  # deprecated subclasses.
  class GenBank < NCBIDB
    include NCBIDB::Common

    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "GenBank"

    # Destination of lenient-mode warnings, for `Bio::GenPept` too.
    Log = ::Log.for("bio.genbank")

    # Position of the entry in the input it was read from.
    getter line_number : Int64
    getter byte_offset : Int64

    # Parses *entry*, the text of one GenBank entry. *line_number* and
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
    end

    # A splitter that cuts input at `LOCUS` lines and `//` terminators.
    def self.flat_file_splitter : FlatFile::Splitter
      FlatFile::Delimited.new(FORMAT_NAME, header: "LOCUS", terminator: "//", log: Log)
    end

    # Parses one raw entry.
    def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : GenBank
      new(entry.to_s, lenient: lenient, line_number: entry.line_number, byte_offset: entry.byte_offset)
    end

    def format_name : String
      FORMAT_NAME
    end

    # The strandedness prefix of the `LOCUS` molecule type: `"ss-"`,
    # `"ds-"`, `"ms-"`, or `nil`.
    def strand : String?
      @locus.strand
    end

    # The `LOCUS` molecule type, for example `"DNA"` or `"mRNA"`.
    def natype : String?
      @locus.natype
    end

    # The residues as a `Bio::Sequence::NA`.
    def naseq : Sequence::NA
      Sequence::NA.new(@seq)
    end

    # The same as `#length`.
    def nalen : Int64?
      length
    end

    def_to_biosequence :entry_id, :definition, :topology, :molecule_type, :strandedness, :division,
      :date_modified, :primary_accession, :secondary_accessions, :other_seqids, :id_namespace,
      :keywords, :classification, :references, :dblinks, :features,
      seq: @seq, sequence_version: version, species: organism, comments: @comment

    # The unit word of the `LOCUS` line in *head*, the first bytes of an
    # input, or `nil` if the first non-blank line is not a `LOCUS` line.
    def self.locus_unit(head : Bytes) : String?
      start = head.index { |byte| !byte.unsafe_chr.ascii_whitespace? } || return
      stop = head.index('\n'.ord.to_u8, start) || head.size
      words = String.new(head[start, stop - start]).split
      words[3]? if words.first? == "LOCUS"
    end

    # Returns `true` if *head* starts with a `LOCUS` line whose length is in
    # `bp` or `rc`.
    def self.detect?(head : Bytes) : Bool
      unit = locus_unit(head)
      unit == "bp" || unit == "rc"
    end
  end

  # One GenPept entry: the protein form of the GenBank format, with a length
  # in `aa`.
  #
  # Everything `Bio::GenBank` documents applies: the fields, errors, the
  # `bio.genbank` log, and conversion, which gives `molecule_type`
  # `"protein"`. `#dbsource` reads the `DBSOURCE` field. The reference
  # position is written `(residues 1 to 100)`.
  #
  # ```
  # entry = Bio::GenPept.new(File.read("CAA35997.gp"))
  # entry.entry_id # => "CAA35997"
  # entry.length   # => 100
  # entry.dbsource # => "embl accession X51700.1"
  # ```
  class GenPept < NCBIDB
    include NCBIDB::Common

    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "GenPept"

    # Position of the entry in the input it was read from.
    getter line_number : Int64
    getter byte_offset : Int64

    # Parses *entry*, the text of one GenPept entry. See `Bio::GenBank.new`.
    def initialize(entry : String, *, lenient : Bool = false, line_number : Int64 = 1_i64,
                   byte_offset : Int64 = 0_i64)
      @line_number = line_number
      @byte_offset = byte_offset
      entry = TaggedFields.checked_encoding(entry, format: FORMAT_NAME, line_number: line_number,
        byte_offset: byte_offset, lenient: lenient, log: GenBank::Log)
      super(entry, TAG_SIZE, format: FORMAT_NAME, line_number: line_number, byte_offset: byte_offset)
      parse_common(lenient)
    end

    # A splitter that cuts input at `LOCUS` lines and `//` terminators.
    def self.flat_file_splitter : FlatFile::Splitter
      FlatFile::Delimited.new(FORMAT_NAME, header: "LOCUS", terminator: "//", log: GenBank::Log)
    end

    # Parses one raw entry.
    def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : GenPept
      new(entry.to_s, lenient: lenient, line_number: entry.line_number, byte_offset: entry.byte_offset)
    end

    def format_name : String
      FORMAT_NAME
    end

    # The `DBSOURCE` field, whitespace collapsed, or `nil`.
    def dbsource : String?
      fetch("DBSOURCE")
    end

    # The residues as a `Bio::Sequence::AA`.
    def aaseq : Sequence::AA
      Sequence::AA.new(@seq)
    end

    # The same as `#length`.
    def aalen : Int64?
      length
    end

    def_to_biosequence :entry_id, :definition, :topology, :molecule_type, :strandedness, :division,
      :date_modified, :primary_accession, :secondary_accessions, :other_seqids, :id_namespace,
      :keywords, :classification, :references, :dblinks, :features,
      seq: @seq, sequence_version: version, species: organism, comments: @comment

    # Returns `true` if *head* starts with a `LOCUS` line whose length is in
    # `aa`.
    def self.detect?(head : Bytes) : Bool
      GenBank.locus_unit(head) == "aa"
    end
  end

  # RefSeq nucleotide records are GenBank records; BioRuby deprecates its
  # `Bio::RefSeq` class in favour of `Bio::GenBank`.
  alias RefSeq = GenBank

  # DDBJ records are GenBank records; BioRuby deprecates its `Bio::DDBJ`
  # class in favour of `Bio::GenBank`.
  alias DDBJ = GenBank
end

require "./genbank/writer"

Bio::FormatDetector.register(Bio::GenBank::FORMAT_NAME) { |head| Bio::GenBank.detect?(head) }
Bio::FormatDetector.register(Bio::GenPept::FORMAT_NAME) { |head| Bio::GenPept.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::GenBank::FORMAT_NAME, Bio::GenBank)
Bio::FlatFile::AutoDetect.register(Bio::GenPept::FORMAT_NAME, Bio::GenPept)
Bio::Sequence::Format.register("genbank", Bio::GenBank::Formatter.new)
