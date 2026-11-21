require "../errors"
require "../reference"

module Bio
  # A PubMed record in MEDLINE display format, as EFetch returns it for
  # `db=pubmed&rettype=medline&retmode=text` (see `Bio::PubMed`).
  #
  # ```
  # medline = Bio::MEDLINE.new(text)
  # medline.pmid          # => "20739307"
  # medline.title         # => "BioRuby: bioinformatics software for the Ruby programming language."
  # medline.authors.first # => "Goto, N."
  # medline.pages         # => "2617-2619" (PG is "2617-9")
  # medline.reference     # => a Bio::Reference
  #
  # Bio::MEDLINE::Reader.open("pubmed.txt") { |reader| reader.each { |record| puts record.pmid } }
  # ```
  #
  # A record is a list of fields, each a tag of up to four characters, padded
  # to four and followed by `- ` (`PMID- `, `TI  - `), then the value.
  # Continuation lines are indented; they are joined to the value with one
  # space. A tag can repeat (`AU`, `MH`, `AID`, ...); `#values` gives every
  # value in order and `#[]?` the first. Records in a file are separated by
  # blank lines. Any other line raises `Bio::ParseError` with format
  # `MEDLINE`, its line number, and the PMID once read.
  #
  # Accessors are named after the tags, with BioRuby's descriptive aliases
  # (`ti`/`title`, `mh`/`mesh`, ...). A missing field gives `nil`, or an empty
  # array for repeating ones.
  #
  # ## Differences from BioRuby
  #
  # A missing field is `nil` instead of `""`; `au` is an array instead of
  # one string with a line per author; `year` is an `Int32`. Continuation
  # lines are joined with a single space for every field (BioRuby collapses
  # whitespace only in `TI`, `AB`, and `TA`). `doi` falls back to `LID` when
  # no `AID` names one. `pages` expands only a single range. Malformed lines
  # raise instead of being folded into the previous field.
  class MEDLINE
    FORMAT = "MEDLINE"

    # Every field as `{tag, value}`, in record order.
    getter fields : Array({String, String})

    # Parses one record. Leading and trailing blank lines are ignored; a
    # blank line between fields means more than one record and raises.
    def initialize(text : String)
      lines = text.each_line(chomp: true).map(&.rchop('\r')).to_a
      first = lines.index { |line| !line.blank? } || 0
      last = lines.rindex { |line| !line.blank? } || -1
      @fields = MEDLINE.parse_fields(lines[first..last], first + 1)
    end

    # :nodoc:
    def initialize(@fields : Array({String, String}))
    end

    # Every record in *text*.
    def self.parse_all(text : String) : Array(MEDLINE)
      Reader.new(text).to_a
    end

    # :nodoc:
    #
    # Parses the lines of one record, the first being line *line_number*.
    def self.parse_fields(lines : Array(String), line_number : Int32) : Array({String, String})
      fields = [] of {String, Array(String)}
      pmid = nil
      lines.each_with_index(line_number) do |line, number|
        if tag = tag_of(line)
          value = line.size > 6 ? line[6..].strip : ""
          pmid ||= value if tag == "PMID"
          fields << {tag, [value]}
        elsif line.starts_with?(' ') && !line.blank? && !fields.empty?
          fields[-1][1] << line.strip
        else
          what = line.blank? ? "Blank line inside a record (records are separated by blank lines; use Bio::MEDLINE::Reader)" : "Expected a field (\"TAG - value\") or an indented continuation line"
          raise ParseError.new(what, format: FORMAT, line_number: number.to_i64, entry_id: pmid)
        end
      end
      fields.map { |(tag, parts)| {tag, parts.reject(&.empty?).join(' ')} }
    end

    # The tag of a field line, `nil` for any other line.
    private def self.tag_of(line : String) : String?
      return unless line.size >= 5 && line[4] == '-' && (line.size == 5 || line[5] == ' ')
      tag = line[0, 4].rstrip
      tag if tag.matches?(/\A[A-Z][A-Z0-9]*\z/)
    end

    # Every tag in the record, once each, in order of first appearance.
    def tags : Array(String)
      @fields.map(&.[0]).uniq!
    end

    # The first value of *tag*, or `nil`.
    def []?(tag : String) : String?
      @fields.find(&.[0].==(tag)).try(&.[1])
    end

    # Every value of *tag*, in record order.
    def values(tag : String) : Array(String)
      @fields.compact_map { |(name, value)| value if name == tag }
    end

    # PubMed ID.
    def pmid : String?
      self["PMID"]?
    end

    def entry_id : String?
      pmid
    end

    # MEDLINE unique identifier (retired in 2005, absent from current records).
    def ui : String?
      self["UI"]?
    end

    # Journal title abbreviation.
    def ta : String?
      self["TA"]?
    end

    def journal : String?
      ta
    end

    def vi : String?
      self["VI"]?
    end

    def volume : String?
      vi
    end

    def ip : String?
      self["IP"]?
    end

    def issue : String?
      ip
    end

    # Pagination as written, for example `"2617-9"`.
    def pg : String?
      self["PG"]?
    end

    # Pagination with the last page written in full: `"2617-9"` is
    # `"2617-2619"`. Anything but a single range is returned as written.
    def pages : String?
      pages = pg || return
      parts = pages.split('-')
      return pages if parts.size != 2 || parts.any?(&.empty?) || pages.includes?(',')
      from, to = parts
      to = from[0, from.size - to.size] + to if from.size > to.size
      "#{from}-#{to}"
    end

    # Date of publication as written, for example `"2010 Oct 15"`.
    def dp : String?
      self["DP"]?
    end

    def date : String?
      dp
    end

    # The year of `dp`.
    def year : Int32?
      dp.try(&.[0, 4].to_i?)
    end

    def ti : String?
      self["TI"]?
    end

    def title : String?
      ti
    end

    def ab : String?
      self["AB"]?
    end

    def abstract : String?
      ab
    end

    # Authors as written (`"Goto N"`).
    def au : Array(String)
      values("AU")
    end

    # Authors' full names (`"Goto, Naohisa"`).
    def fau : Array(String)
      values("FAU")
    end

    # Authors as a citation writes them: `"Goto N"` is `"Goto, N."`,
    # `"Jenkins FA Jr"` is `"Jenkins, F. A. Jr"`.
    def authors : Array(String)
      au.map do |author|
        next author unless author.includes?(' ')
        name = author.split
        suffix = name.pop if name.size > 2 && name[-2].matches?(/\A[A-Z]+\z/)
        initials = name.pop.chars.join(". ")
        formatted = "#{name.join(' ')}, #{initials}."
        suffix ? "#{formatted} #{suffix}" : formatted
      end
    end

    # Source: the citation as one line.
    def so : String?
      self["SO"]?
    end

    def source : String?
      so
    end

    # MeSH headings, with qualifiers (`"Computational Biology/*methods"`).
    def mh : Array(String)
      values("MH")
    end

    def mesh : Array(String)
      mh
    end

    def ad : Array(String)
      values("AD")
    end

    def affiliations : Array(String)
      ad
    end

    # The DOI from `AID` (`"... [doi]"`), else from `LID`.
    def doi : String?
      article_id("AID", "doi") || article_id("LID", "doi")
    end

    # The publisher item identifier from `AID` (`"... [pii]"`).
    def pii : String?
      article_id("AID", "pii")
    end

    def pt : Array(String)
      values("PT")
    end

    def publication_type : Array(String)
      pt
    end

    # The bibliographic fields as a `Bio::Reference`.
    def reference : Reference
      Reference.new(authors: authors, title: title, journal: journal, volume: volume, issue: issue,
        pages: pages, year: year, pubmed: pmid, medline: ui, doi: doi, abstract: ab, mesh: mesh,
        affiliations: affiliations)
    end

    def_equals_and_hash @fields

    private def article_id(tag : String, kind : String) : String?
      suffix = " [#{kind}]"
      values(tag).each do |value|
        next unless value.ends_with?(suffix)
        id = value.rchop(suffix)
        return id unless id.empty? || id.includes?(' ')
      end
      nil
    end

    # Reads the blank-line separated records of a MEDLINE file in turn,
    # without holding more than one in memory.
    class Reader
      include Iterator(MEDLINE)

      @line_number = 0
      @io : IO

      def initialize(input : String | IO)
        @io = input.is_a?(String) ? IO::Memory.new(input) : input
      end

      # Opens *path*, yields a reader, and closes the file afterwards.
      def self.open(path : Path | String, & : self -> T) : T forall T
        File.open(path, "rb") { |file| yield new(file) }
      end

      def next : MEDLINE | Iterator::Stop
        lines = [] of String
        start = 0
        while line = @io.gets(chomp: true)
          @line_number += 1
          line = line.rchop('\r')
          if line.blank?
            break unless lines.empty?
          else
            start = @line_number if lines.empty?
            lines << line
          end
        end
        return stop if lines.empty?
        MEDLINE.new(MEDLINE.parse_fields(lines, start))
      end
    end
  end
end
