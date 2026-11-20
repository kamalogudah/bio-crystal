require "log"
require "../errors"
require "../reference"
require "../sequence"
require "../format_detector"
require "../io/flat_file"
require "./tagged"

module Bio
  # One entry of LITDB, the literature database once served by GenomeNet:
  # NCBI-style fields with a 12-column tag, ending with an `END` line.
  #
  # ```
  # entry = Bio::LITDB.new(File.read("1717226.litdb"))
  # entry.entry_id        # => "1717226"
  # entry.journal         # => "Gene"
  # entry.volume          # => "Vol.103, No.1, 45-52 (1991)"
  # entry.keyword         # => ["*Betaine Aldehyde Dehydrogenase", "*betB Gene;E.coli", ...]
  # entry.reference.pages # => "45-52"
  #
  # Bio::FlatFile.open(Bio::LITDB, "entries.litdb") { |file| file.each { |e| puts e.title } }
  # ```
  #
  # The fields are `CODE` (`#entry_id`), `TITLE`, `FIELD`, `JOURNAL`,
  # `VOLUME`, `KEYWORD` (items separated by `;;`), and `AUTHOR` (names
  # separated by `;`, each `Surname,Initials`). Continuation lines are joined
  # with one space and each run of whitespace becomes one space. A missing
  # field is `nil`, or an empty array for `#keyword`.
  #
  # `#reference` gives the citation as a `Bio::Reference`: the authors as
  # `Surname, Initials`, the journal with a space after each period, and the
  # volume, issue, pages, and year taken from a `VOLUME` written
  # `Vol.<volume>, No.<issue>, <pages> (<year>)` (the issue may be left out).
  # A `VOLUME` without a comma gives none of them.
  #
  # Requiring this file registers `"LITDB"` (a first line starting with the
  # tag `CODE`) with `Bio::FormatDetector` and this class with
  # `Bio::FlatFile::AutoDetect`.
  #
  # ## Differences from BioRuby
  #
  # A missing field is `nil` instead of `""`. In `#reference`, `year` is an
  # `Int32` (`1991`, where BioRuby gives `"(1991)"`), author names are
  # stripped (BioRuby keeps the space after a line break, `" Selvaraj, G."`),
  # and the issue drops the `No.` prefix without the surrounding text.
  class LITDB < NCBIDB
    # Name used for `Bio::ParseError#format` and `Bio::FormatDetector`.
    FORMAT_NAME = "LITDB"

    # Width of the tag column.
    TAG_SIZE = 12

    # The line that ends each entry.
    TERMINATOR = "END"

    # Destination of lenient-mode warnings.
    Log = ::Log.for("bio.litdb")

    # Position of the entry in the input it was read from.
    getter line_number : Int64
    getter byte_offset : Int64

    # Parses *entry*, the text of one LITDB entry. The `END` line is optional;
    # text after it raises `Bio::ParseError`. *line_number* and *byte_offset*
    # are the entry's position in a larger input, for errors. With *lenient*,
    # invalid UTF-8 is logged and replaced instead of raising.
    def initialize(entry : String, *, lenient : Bool = false, line_number : Int64 = 1_i64,
                   byte_offset : Int64 = 0_i64)
      @line_number = line_number
      @byte_offset = byte_offset
      entry = TaggedFields.checked_encoding(entry, format: FORMAT_NAME, line_number: line_number,
        byte_offset: byte_offset, lenient: lenient, log: Log)
      super(LITDB.before_terminator(entry, line_number), TAG_SIZE, format: FORMAT_NAME,
        line_number: line_number, byte_offset: byte_offset)
    end

    # A splitter that cuts input at `CODE` lines and `END` terminators.
    def self.flat_file_splitter : FlatFile::Splitter
      FlatFile::Delimited.new(FORMAT_NAME, header: "CODE", terminator: TERMINATOR, log: Log)
    end

    # Parses one raw entry.
    def self.from_flat_file(entry : FlatFile::RawEntry, *, lenient : Bool = false) : LITDB
      new(entry.to_s, lenient: lenient, line_number: entry.line_number, byte_offset: entry.byte_offset)
    end

    # :nodoc:
    #
    # *entry* up to its `END` line. Raises `Bio::ParseError` if anything
    # but blank lines follows it.
    def self.before_terminator(entry : String, line_number : Int64) : String
      lines = entry.lines(chomp: false)
      index = lines.index { |line| line.rstrip == TERMINATOR } || return entry
      if extra = (index + 1...lines.size).find { |i| !lines[i].blank? }
        raise ParseError.new("Text after the END line", format: FORMAT_NAME,
          line_number: line_number + extra)
      end
      lines[0, index].join
    end

    def format_name : String
      FORMAT_NAME
    end

    # Returns `true` if *head*, the first bytes of an input, starts with a
    # `CODE` field.
    def self.detect?(head : Bytes) : Bool
      start = head.index { |byte| !byte.unsafe_chr.ascii_whitespace? } || return false
      return false unless start == 0 || head[start - 1] == '\n'.ord.to_u8
      line = String.new(head[start, Math.min(head.size - start, TAG_SIZE + 1)])
      line.starts_with?("CODE ") && line.size > TAG_SIZE && !line[TAG_SIZE].ascii_whitespace?
    end

    # `CODE`: the entry's identifier.
    def entry_id : String?
      fetch("CODE")
    end

    def title : String?
      fetch("TITLE")
    end

    # The same as `#title`.
    def definition : String?
      title
    end

    # `FIELD`: the subject area, for example `"q (sequence analysis)"`.
    def field : String?
      fetch("FIELD")
    end

    def journal : String?
      fetch("JOURNAL")
    end

    # `VOLUME` as written, for example `"Vol.103, No.1, 45-52 (1991)"`.
    def volume : String?
      fetch("VOLUME")
    end

    # `KEYWORD` split at `;;`.
    def keyword : Array(String)
      text = fetch("KEYWORD") || return [] of String
      text.split(/;;\s*/, remove_empty: true)
    end

    # `AUTHOR` as written: names separated by `;`.
    def author : String?
      fetch("AUTHOR")
    end

    # The citation as a `Bio::Reference`.
    def reference : Reference
      authors = author.try(&.split(';').map(&.strip).reject(&.empty?).map(&.sub(',', ", "))) || [] of String
      volume = issue = pages = year = nil
      parts = self.volume.try(&.split(/,\s+/)) || [] of String
      if parts.size > 1
        volume = parts.shift.sub("Vol.", "").strip.presence
        pages_year = parts.pop.split(' ')
        pages = pages_year[0]?.presence
        year = pages_year[1]?.try(&.delete("()").to_i?)
        issue = parts.shift.sub("No.", "").strip.presence unless parts.empty?
      end
      Reference.new(authors: authors, title: title, journal: journal.try(&.gsub('.', ". ").squeeze(' ').strip),
        volume: volume, issue: issue, pages: pages, year: year)
    end

    # The entry as a `Bio::Sequence` with no residues: its `entry_id`,
    # `definition` (the title), `keywords`, and `#reference`.
    def to_biosequence : Sequence
      Sequence.new("", entry_id: entry_id, definition: definition, keywords: keyword,
        references: [reference])
    end
  end
end

Bio::FormatDetector.register(Bio::LITDB::FORMAT_NAME) { |head| Bio::LITDB.detect?(head) }
Bio::FlatFile::AutoDetect.register(Bio::LITDB::FORMAT_NAME, Bio::LITDB)
