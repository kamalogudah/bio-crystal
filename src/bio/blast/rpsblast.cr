require "./text"

module Bio::Blast
  # RPS-BLAST (reverse position-specific BLAST) text reports.
  #
  # RPS-BLAST searches a query against a database of profiles, such as CDD
  # or Pfam, and writes the same pairwise text as BLASTP. `TextReader`
  # reads it into the usual model, one `Report` per query; this module
  # names that use and checks the program. BLAST+ `rpsblast` and
  # `rpstblastn` XML and tabular reports need nothing special, and
  # `Bio::Blast::Runner` runs both programs.
  #
  # ```
  # reports = Bio::Blast::RPSBlast.reports(File.read("misc.rpsblast"))
  # reports.map(&.query_len)            # => [495, 1087, 3223]
  # reports.first.hits.first.target_def # => "gnl|CDD|84466 pfam00042, Globin, Globin.."
  # reports.first.version_date          # => "Mar-02-2008"
  # ```
  #
  # Legacy RPS-BLAST (2.2.x) prints the program line, references, and
  # database once, before the first query, and the matrix, gap costs, and
  # E-value threshold once, after the last; as for BLAST+, every report
  # carries the header and only the last carries those parameters. A query
  # without hits (`***** No hits found *****`) is a report with no hits and
  # that message.
  #
  # ## Differences from BioRuby
  #
  # BioRuby's `Bio::Blast::RPSBlast::Report` and its splitter, which
  # re-attach the shared header to each query's text, are not needed: the
  # streaming text reader keeps the header for every report.
  module RPSBlast
    # Parses every query of an RPS-BLAST text report. Raises
    # `Bio::ParseError` if the program line does not name RPS-BLAST.
    def self.reports(input : String | IO) : Array(Report)
      io = input.is_a?(String) ? IO::Memory.new(input) : input
      reader(io).to_a
    end

    # A `TextReader` for *io* that raises `Bio::ParseError` for a report
    # of another program.
    def self.reader(io : IO, *, gzip : Bool? = nil, sync_close : Bool = false, max_line_size : Int? = nil) : Iterator(Report)
      TextReader.new(io, gzip: gzip, sync_close: sync_close, max_line_size: max_line_size).map do |report|
        unless report.program.try(&.upcase.delete('-').starts_with?("RPSBLAST")) || report.program.try(&.upcase) == "RPSTBLASTN"
          raise ParseError.new("Not an RPS-BLAST report: #{report.version.inspect}", format: Format::Text.error_name,
            entry_id: report.query_def)
        end
        report
      end
    end

    # Opens the file at *path* and returns its reports.
    def self.open(path : Path | String) : Array(Report)
      File.open(path, "rb") { |file| reports(file) }
    end
  end
end
