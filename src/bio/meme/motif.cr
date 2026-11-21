require "../errors"
require "../coordinates"
require "../io/report_text"

module Bio::Meme
  # A site MEME used to build a motif, from a report's "sites sorted by
  # position p-value" table.
  #
  # `start` is MEME's: one-based, the leftmost position of the site on the
  # sequence as given, whatever the strand. `site` and the flanks are
  # printed in the motif's orientation, so on the `-` strand they are the
  # reverse complement of the sequence at `span`.
  record Site, sequence_name : String, strand : Bio::Strand, start : Int32, pvalue : Float64,
    left_flank : String, site : String, right_flank : String do
    # The one-based position of the site's last residue.
    def stop : Int32
      start + site.size - 1
    end

    # The site as a zero-based `Bio::Span` on the sequence, with its strand.
    def span : Bio::Span
      Bio::Span.from_one_based(start, stop, strand: strand)
    end
  end

  # A motif in a MEME report or a MEME motif file: its identifiers,
  # statistics, letter-probability matrix, and (from reports) the sites it
  # was built from.
  class Motif
    # The motif's name: its consensus in MEME 5 (`TGACGTCATCGA`), or its
    # number in MEME 4 reports (`1`).
    getter id : String

    # The alternative name, as `MEME-1`, or `nil`.
    getter alt_id : String?

    # Number of positions (columns of `probabilities`).
    getter width : Int32

    # Number of sites the motif was built from (`nsites=`), if given.
    getter nsites : Float64?

    # The motif's E-value, if given.
    getter evalue : Float64?

    # The log likelihood ratio (`llr =`), given only in MEME reports.
    getter llr : Float64?

    # The letter-probability matrix: one row per position, one column per
    # letter of the file's alphabet.
    getter probabilities : Array(Array(Float64))

    # The sites of a MEME report's site table, empty for motif files.
    getter sites : Array(Site)

    # The regular expression MEME prints for the motif, if any.
    getter regular_expression : String?

    # The `URL` line of a motif file, if any.
    getter url : String?

    # :nodoc:
    def initialize(@id, @alt_id, @width, @nsites, @evalue, @llr, @probabilities, @sites, @regular_expression, @url)
    end

    # The most probable letter at each position, from *alphabet*.
    def consensus(alphabet : String) : String
      String.build do |io|
        @probabilities.each do |row|
          index = row.index(row.max) || 0
          io << (alphabet[index]? || 'X')
        end
      end
    end
  end

  # The motifs of a MEME text report (`meme.txt`) or a MEME motif file in
  # MEME's minimal motif format (as `meme2meme` writes, and MAST, FIMO, and
  # Tomtom read).
  #
  # ```
  # file = Bio::Meme::MotifFile.new(File.read("meme.txt"))
  # file.version  # => "5.5.9"
  # file.alphabet # => "ACGT"
  # motif = file.motifs.first
  # {motif.id, motif.alt_id, motif.width, motif.evalue} # => {"TGACGTCATCGA", "MEME-1", 12, 4.0e-32}
  # motif.probabilities[0]                              # => [0.083333, 0.0, 0.0, 0.916667]
  # motif.sites.first.span                              # => Bio::Span(72...84, Forward)
  # ```
  #
  # Each motif starts at a `MOTIF` line and must have a
  # `letter-probability matrix:` with `w=` rows of `alength=` numbers.
  # From reports it also takes `width`, `sites`, `llr`, and `E-value` of the
  # `MOTIF` line, the site table, and the regular expression. Other sections
  # (block diagrams, BLOCKS format, log-odds matrices, the summary) are
  # skipped. `alphabet` is read from `ALPHABET= ACGT` lines only; a custom
  # alphabet (`ALPHABET "name" ... END ALPHABET`) leaves it `nil`, and the
  # matrices are still read by their `alength=`.
  #
  # Raises `Bio::ParseError` (format `MEME`) for a motif without a
  # probability matrix, a matrix row of the wrong length, too few rows, or
  # a malformed number or site row.
  class MotifFile
    # The MEME version that wrote the file, as `"5.5.9"`.
    getter version : String?

    # The alphabet's letters in matrix column order, as `"ACGT"`.
    getter alphabet : String?

    # The strands searched (`["+", "-"]`), or `nil` if the file does not say.
    getter strands : Array(String)?

    # The background letter frequencies.
    getter background : Hash(Char, Float64) = {} of Char => Float64

    getter motifs = [] of Motif

    # Parses *input*, the text of the file or an `IO` holding it.
    def initialize(input : String | IO)
      report = ReportText.read(input, "MEME")
      draft = nil
      while line = report.gets
        case line
        when /\AMEME version (\S+)/            then @version ||= $1
        when /\AALPHABET=\s*(\S+)/             then @alphabet = $1
        when /\Astrands:\s*(.*)\z/             then @strands = $1.split
        when /\ABackground letter frequencies/ then read_background(report)
        else                                        draft = read_motif_line(report, line, draft)
        end
      end
      draft.try { |last| @motifs << last.build(report) }
    end

    # Reads a line that belongs to a motif; returns the motif being read.
    private def read_motif_line(report : ReportText, line : String, draft : Draft?) : Draft?
      case line
      when /\AMOTIF\s+(\S+)(?:\s+(?!(?:width|sites|llr|E-value)\b)(\S+))?(.*)\z/
        draft.try { |previous| @motifs << previous.build(report) }
        statistics = $3
        draft = Draft.new($1, $2?, report.index - 1)
        read_statistics(report, draft, statistics)
      when /\Aletter-probability matrix:(.*)\z/
        read_matrix(report, draft || raise(report.error("Probability matrix outside a motif")), $1)
      when /\A\s*Motif \S+ (?:\S+ )?sites sorted by position p-value/
        read_sites(report, draft || raise(report.error("Site table outside a motif")))
      when /\A\s*Motif \S+ (?:\S+ )?regular expression/
        report.gets
        expression = report.gets.try(&.strip)
        draft.try(&.regular_expression = expression)
      when /\AURL\s+(\S+)/
        draft.try(&.url = $1)
      end
      draft
    end

    # Reads the file at *path*.
    def self.open(path : Path | String) : self
      File.open(path, "rb") { |file| new(file) }
    end

    # A motif being read.
    private class Draft
      property alt_id : String?
      property width : Int32? = nil
      property nsites : Float64? = nil
      property evalue : Float64? = nil
      property llr : Float64? = nil
      property probabilities : Array(Array(Float64))? = nil
      property sites = [] of Site
      property regular_expression : String? = nil
      property url : String? = nil

      def initialize(@id : String, @alt_id : String?, @index : Int32)
      end

      def build(report : ReportText) : Motif
        matrix = @probabilities || raise report.error("Motif #{@id} has no letter-probability matrix", @index, @id)
        Motif.new(@id, @alt_id, matrix.size, @nsites, @evalue, @llr, matrix, @sites, @regular_expression, @url)
      end
    end

    private def read_statistics(report : ReportText, draft : Draft, text : String) : Nil
      text.scan(/(width|sites|llr|E-value)\s*=\s*(\S+)/) do |match|
        value = report.float(match[2], match[1])
        case match[1]
        when "width"   then draft.width = value.to_i
        when "sites"   then draft.nsites = value
        when "llr"     then draft.llr = value
        when "E-value" then draft.evalue = value
        end
      end
    end

    private def read_matrix(report : ReportText, draft : Draft, text : String) : Nil
      fields = text.scan(/(\w+)=\s*(\S+)/).to_h { |match| {match[1], match[2]} }
      length = fields["alength"]?.try { |value| report.int(value, "alength") } || @alphabet.try(&.size) ||
               raise report.error("Matrix without alength")
      width = fields["w"]?.try { |value| report.int(value, "w") } || draft.width ||
              raise report.error("Matrix without w")
      fields["nsites"]?.try { |value| draft.nsites ||= report.float(value, "nsites") }
      fields["E"]?.try { |value| draft.evalue ||= report.float(value, "E") }
      rows = Array.new(width) do
        report.skip_blank
        line = report.gets || raise report.error("Motif matrix has fewer than #{width} rows", entry_id: draft.@id)
        row = line.split.map { |word| report.float(word, "probability") }
        raise report.error("Matrix row has #{row.size} values, expected #{length}", entry_id: draft.@id) if row.size != length
        row
      end
      draft.probabilities = rows
    end

    # The columns of a site table, from its row of dashes: the start and
    # end of the strand (if any), start, and p-value columns.
    private record SiteColumns, strand : {Int32, Int32}?, start : {Int32, Int32}, pvalue : {Int32, Int32}

    # A site row before its flanks are told apart: the name, strand, start,
    # p-value, the words after the p-value with their columns, and the row's
    # line index.
    private alias SiteRow = {String, Bio::Strand, Int32, Float64, Array({String, Int32}), Int32}

    # Reads a site table: a heading row, a row of dashes marking the
    # columns, the rows, and a closing row of dashes. The dashes place the
    # name, strand, start, and p-value columns; after the p-value come the
    # left flank, the site, and the right flank, separated by spaces, either
    # flank empty at a sequence end. MEME's dashes for the site column are
    # one place off, so a row missing a flank is resolved by the column
    # where full rows put the site, or else by the motif's width.
    private def read_sites(report : ReportText, draft : Draft) : Nil
      report.gets
      header = report.gets || return
      dashes = report.gets || return
      columns = site_columns(report, header, dashes)
      rows = [] of SiteRow
      while (line = report.gets) && !line.starts_with?("---")
        rows << site_row(report, line, columns) unless line.blank?
      end
      site_column = rows.find { |row| row[4].size == 3 }.try(&.[4][1][1])
      rows.each do |(name, strand, start, pvalue, words, index)|
        left, site, right = flanks(words, site_column, draft.width)
        if (width = draft.width) && site.size != width
          raise report.error("Site #{site} is not #{width} wide", index, name)
        end
        draft.sites << Site.new(name, strand, start, pvalue, left, site, right)
      end
    end

    private def site_columns(report : ReportText, header : String, dashes : String) : SiteColumns
      columns = [] of {Int32, Int32}
      dashes.scan(/-+/) { |match| columns << {match.begin, match.end} }
      labels = columns.map { |(start, stop)| cut(header, start, stop).strip }
      start = labels.index("Start")
      pvalue = labels.index("P-value")
      raise report.error("Site table without Start and P-value columns") unless start && pvalue
      SiteColumns.new(labels.index("Strand").try { |index| columns[index] }, columns[start], columns[pvalue])
    end

    private def site_row(report : ReportText, line : String, columns : SiteColumns) : SiteRow
      name = cut(line, 0, columns.start[0]).split.first? || raise report.error("Site row without a name")
      strand = case columns.strand.try { |(start, stop)| cut(line, start, stop).strip }
               when "+" then Bio::Strand::Forward
               when "-" then Bio::Strand::Reverse
               when nil then Bio::Strand::Unstranded
               else          raise report.error("Invalid strand", entry_id: name)
               end
      start = report.int(cut(line, columns.start[0], columns.pvalue[0]).strip, "start")
      pvalue = report.float(cut(line, *columns.pvalue).strip, "p-value")
      words = [] of {String, Int32}
      cut(line, columns.pvalue[1], line.size).scan(/\S+/) { |match| words << {match[0], columns.pvalue[1] + match.begin} }
      raise report.error("Site row needs 1 to 3 sequence fields", entry_id: name) unless 1 <= words.size <= 3
      {name, strand, start, pvalue, words, report.index - 1}
    end

    # The left flank, site, and right flank among *words*.
    private def flanks(words : Array({String, Int32}), site_column : Int32?, width : Int32?) : {String, String, String}
      case words.size
      when 3 then {words[0][0], words[1][0], words[2][0]}
      when 1 then {"", words[0][0], ""}
      else
        first_is_site = site_column ? words[0][1] >= site_column : words[0][0].size == width && words[1][0].size != width
        first_is_site ? {"", words[0][0], words[1][0]} : {words[0][0], words[1][0], ""}
      end
    end

    private def cut(line : String, start : Int32, stop : Int32) : String
      line[start...stop]? || ""
    end

    private def read_background(report : ReportText) : Nil
      while (line = report.peek) && !line.blank?
        words = line.split
        break unless words.size.even?
        pairs = words.each_slice(2).compact_map { |(letter, value)| ReportText.float?(value).try { |number| {letter, number} } }.to_a
        break unless pairs.size * 2 == words.size && pairs.all? { |(letter, _)| letter.size == 1 }
        report.gets
        pairs.each { |(letter, number)| @background[letter[0]] = number }
      end
    end
  end
end
