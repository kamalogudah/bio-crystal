require "../errors"
require "../io/report_text"
require "./report"

module Bio::PAML
  # The `rates` file codeml and baseml write with `RateAncestor = 1`: the
  # estimated rate of each site pattern under a gamma model.
  #
  # ```
  # rates = Bio::PAML::Rates.new(File.read("rates"))
  # rates.size            # => 130 (sites)
  # rates[0].data         # => "AAAAAA"
  # rates[0].rate         # => 0.088
  # rates.max_by(&.rate)  # the fastest site
  # rates.categories.size # => 4
  # ```
  #
  # Sites are in alignment order; `Site#position` is the one-based column
  # number the file prints (`Site#span` the zero-based column), and
  # `Site#data` the column's residues, one per sequence. Programs leave out
  # columns they removed (`cleandata = 1` drops columns with gaps), so
  # positions can skip.
  #
  # Raises `Bio::ParseError` (format `PAML rates`) if the file has no site
  # table or a site row does not have five fields.
  class Rates
    # One row of the site table.
    record Site, position : Int32, frequency : Int32, data : String, rate : Float64, category : Int32 do
      # Alias of `frequency` (BioRuby's `:freq`).
      def freq : Int32
        frequency
      end

      # The site as a zero-based `Bio::Span` of one column.
      def span : Bio::Span
        Bio::Span.from_one_based(position, position)
      end
    end

    include Indexable(Site)

    # The program named in the first line, as `"AAML"` or `"BASEML"`.
    getter program : String?

    # The tree the rates were estimated on, as written in the file.
    getter tree_newick : String?

    # The gamma categories (`rate:` and `freq:`).
    getter categories : Array(RateClass)

    getter sites : Array(Site)

    # The log likelihood (`lnL =`) after the table, if given.
    getter lnl : Float64?

    def initialize(input : String | IO)
      report = ReportText.read(input, "PAML rates")
      @categories = [] of RateClass
      @sites = [] of Site
      while line = report.gets
        case line
        when /\AEstimated rates for sites from (\w+)/ then @program = $1
        when /\A\s*\(.*;\s*\z/                        then @tree_newick ||= line.strip
        when /\Arate:/                                then read_categories(report, line)
        when /\A\s*Site\s+Freq\s+Data\s+Rate/         then read_sites(report)
        when /\AlnL\s*=\s*(\S+)/                      then @lnl = report.float($1, "log likelihood")
        end
      end
      raise report.error("No site table", -1) if @sites.empty?
    end

    # Reads the `rate:` row *line* and the `freq:` row after it.
    private def read_categories(report : ReportText, line : String) : Nil
      rates = values(report, line)
      frequencies = (next_line = report.gets) && next_line.starts_with?("freq:") ? values(report, next_line) : nil
      if frequencies.nil? || frequencies.size != rates.size
        raise report.error("Expected a freq: row as long as the rate: row")
      end
      @categories = frequencies.zip(rates).map { |frequency, rate| RateClass.new(frequency, rate) }
    end

    # Reads the site rows after the table's heading, up to a blank line.
    private def read_sites(report : ReportText) : Nil
      report.skip_blank
      while (row = report.peek) && !row.blank?
        report.gets
        fields = row.split
        raise report.error("Expected 5 fields in a site row, not #{fields.size}") unless fields.size == 5
        @sites << Site.new(report.int(fields[0], "site"), report.int(fields[1], "frequency"), fields[2],
          report.float(fields[3], "rate"), report.int(fields[4], "category"))
      end
    end

    # Reads the rates file at *path*.
    def self.open(path : Path | String) : self
      File.open(path, "rb") { |file| new(file) }
    end

    def size : Int32
      @sites.size
    end

    def unsafe_fetch(index : Int) : Site
      @sites.unsafe_fetch(index)
    end

    private def values(report : ReportText, line : String) : Array(Float64)
      line.split[1..].map { |word| report.float(word, "category value") }
    end
  end
end
