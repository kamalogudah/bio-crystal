require "./command"
require "./hmmer/report"

module Bio
  # HMMER 2 reports (`hmmpfam`, `hmmsearch`) and a runner for them.
  #
  # ```
  # Bio::HMMER.reports(File.read("hmmpfam.out")).each do |report|
  #   report.hits.each do |hit|
  #     hit.hsps.each { |hsp| puts "#{report.query_name}\t#{hit.name}\t#{hsp.seq_span.to_range}\t#{hsp.evalue}" }
  #   end
  # end
  #
  # Bio::HMMER::Runner.new("hmmpfam", "Pfam_ls", "query.fa", options: ["-E", "0.1"]).run
  # ```
  #
  # The parser reads saved text and needs no HMMER install. See `Report` for
  # what it reads and `Hsp` for coordinates. Malformed reports raise
  # `Bio::ParseError` (format `HMMER`) with the line, byte, and query.
  #
  # ## Differences from BioRuby
  #
  # * `program`, `parameter`, and `query_info` hashes become typed fields
  #   (`program_name`, `version`, ..., `parameters`, `query_name`,
  #   `accession`, `description`); HMMER's `[none]` is `nil`.
  # * Hits keep their own domain count (`domain_count`, BioRuby's `num`);
  #   BioRuby's `target_def`, which prefixes it to the description
  #   (`"<4> ..."`), is not kept. `append_hsp` and the other mutators have no
  #   equivalent: reports are immutable.
  # * `query_frame`/`target_frame` (always `1` in BioRuby) are not kept;
  #   HMMER 2 does not search translated sequences.
  # * `statistical_detail` values are `Float64` and the top-hit summaries
  #   are `TopHits` records.
  # * `Bio::HMMER.new(...).query` becomes `Runner#run`, which runs an
  #   argument array through `Bio::Command` and raises on failure.
  module HMMER
    # Parses every query of a HMMER 2 report (`hmmpfam` writes one block,
    # ending with `//`, per query sequence). BioRuby's `Bio::HMMER.reports`.
    def self.reports(input : String | IO) : Array(Report)
      Parser.new(input).reports
    end

    # Reads the report at *path*.
    def self.open(path : Path | String) : Array(Report)
      File.open(path, "rb") { |file| reports(file) }
    end

    # Runs HMMER 2 `hmmpfam` or `hmmsearch` and parses its report.
    #
    # The command is the program, the caller's *options*, the HMM file, and
    # the sequence file, as an argument array (never a shell string):
    #
    # ```
    # Bio::HMMER::Runner.new("hmmsearch", "7tm_1.hmm", "swissprot.fa", options: ["-E", "1e-5"]).command
    # # => ["hmmsearch", "-E", "1e-5", "7tm_1.hmm", "swissprot.fa"]
    # ```
    #
    # A program that cannot start, exits nonzero, or runs past *timeout*
    # raises `Bio::CommandError`; output that does not parse raises
    # `Bio::ParseError`.
    class Runner
      PROGRAMS = %w[hmmpfam hmmsearch]

      # Options that would change the report layout this parser reads.
      RESERVED_OPTIONS = %w[-o --domtblout --tblout --compat]

      getter program : String
      getter hmm_file : String
      getter sequence_file : String
      getter options : Array(String)
      getter executable : String
      getter env : Process::Env
      getter timeout : Time::Span?

      # Raises `ArgumentError` for a program other than `PROGRAMS`, file
      # names that are empty or start with `-`, or a `RESERVED_OPTIONS` entry.
      def initialize(@program : String, @hmm_file : String, @sequence_file : String, *,
                     options : Enumerable(String) = [] of String, executable : String? = nil,
                     @env : Process::Env = nil, @timeout : Time::Span? = nil)
        unless PROGRAMS.includes?(@program)
          raise ArgumentError.new("Unknown HMMER 2 program #{@program.inspect} (known: #{PROGRAMS.join(", ")})")
        end
        {@hmm_file, @sequence_file}.each do |path|
          raise ArgumentError.new("Invalid file name #{path.inspect}") if path.empty? || path.starts_with?('-')
        end
        @options = options.to_a
        if reserved = @options.find(&.in?(RESERVED_OPTIONS))
          raise ArgumentError.new("Option #{reserved} is not supported by Bio::HMMER::Runner")
        end
        @executable = executable || @program
      end

      def command : Array(String)
        [@executable] + @options + [@hmm_file, @sequence_file]
      end

      # Runs the program and returns its reports.
      def run : Array(Report)
        HMMER.reports(Command.run(command, env: @env, timeout: @timeout).stdout)
      end
    end
  end
end
