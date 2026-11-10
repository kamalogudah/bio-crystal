require "./text"

module Bio::Blast
  # Legacy NCBI `bl2seq` reports (BLAST 2.2.x, pairwise text).
  #
  # `bl2seq` compares two sequences and writes a text report that starts at
  # `Query=` with no program line, references, database, or hit summary:
  # the second sequence is the only possible hit, shown with its
  # alignments. BLAST+ replaced it with `-subject` (see
  # `Bio::Blast::Runner`), whose reports `TextReader` reads directly.
  #
  # ```
  # report = Bio::Blast::Bl2seq.reports(File.read("cd8a_cd8b_blastp.bl2seq")).first
  # report.hits.first.hit_id       # => "CD8B_HUMAN"
  # {report.db_num, report.db_len} # => {0, 210}
  # report.program                 # => nil
  # ```
  #
  # `program`, `version`, `reference`, and `db` are `nil` unless *program*
  # names the program (it also decides how a `Frame` line is read: the
  # subject's for TBLASTN). The database statistics are the footer's
  # `Number of Sequences:` (always `0`) and `length of database:` (the
  # subject's length). A comparison without hits has no hits and no
  # message. Several reports concatenated read as several reports.
  #
  # ## Differences from BioRuby
  #
  # BioRuby's `Bio::Blast::Bl2seq::Report` undefines the header methods;
  # here they return `nil`. Iterations keep `message` and `converged?`
  # (`nil` and `false`).
  module Bl2seq
    # Parses every report in *input*.
    def self.reports(input : String | IO, *, program : String? = nil) : Array(Report)
      io = input.is_a?(String) ? IO::Memory.new(input) : input
      reader(io, program: program).to_a
    end

    # A `TextReader` for *io* that needs no program line.
    def self.reader(io : IO, *, program : String? = nil, gzip : Bool? = nil, sync_close : Bool = false,
                    max_line_size : Int? = nil) : TextReader
      TextReader.headerless(io, program: program, gzip: gzip, sync_close: sync_close, max_line_size: max_line_size)
    end

    # Opens the file at *path* and returns its reports.
    def self.open(path : Path | String, *, program : String? = nil) : Array(Report)
      File.open(path, "rb") { |file| reports(file, program: program) }
    end
  end
end
