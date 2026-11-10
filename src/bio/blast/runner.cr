require "../command"
require "../sequence"
require "../db/fasta"
require "./reader"

module Bio::Blast
  # Runs a local BLAST+ program and parses its report.
  #
  # ```
  # blast = Bio::Blast::Runner.new("blastp", db: "swissprot", options: ["-evalue", "1e-5"])
  # blast.query(">q1\nMKVLAAGIVALLLAAGCSS\n").each do |report|
  #   report.hits.each { |hit| puts "#{hit.hit_id}\t#{hit.evalue}" }
  # end
  # ```
  #
  # The runner builds the command as an argument array and runs it with
  # `Bio::Command`, never through a shell (see "External programs" in
  # `CONTRACTS.md`): the program, `-db` or `-subject`, the caller's
  # *options*, `-outfmt`, and `-query -`, with the query on standard input.
  # Standard output is parsed while BLAST writes it, so a long report is
  # never held whole.
  #
  # *format* picks the report layout. `Format::Tabular` (the default) asks
  # for `-outfmt 7` with *fields*, which keep the scores, coordinates,
  # frames, lengths, titles, and aligned sequences; `Format::Text` asks for
  # `-outfmt 0`; `Format::XML` for `-outfmt 5`, which needs
  # `require "bio-crystal/bio/blast/xml"`.
  #
  # Failures surface as exceptions: a program that cannot start, exits
  # nonzero (a missing database, a bad option), is killed, or runs past
  # *timeout* raises `Bio::CommandError` with its standard error; output that
  # does not parse raises `Bio::ParseError` once the program has exited
  # successfully. A failed exit wins over a parse error of the output it
  # left.
  #
  # ## Differences from BioRuby
  #
  # BioRuby's `Bio::Blast.local` runs legacy `blastall -p program`; this runs
  # the BLAST+ program itself. Options are an array, never a string to split,
  # and the options the runner sets itself are rejected. Remote searches are
  # BLAST+'s own `-remote` option. `Bio::Blast::NCBIOptions` (legacy option
  # parsing) has no equivalent.
  class Runner
    # The BLAST+ search programs a runner accepts.
    PROGRAMS = %w[blastn blastp blastx tblastn tblastx psiblast rpsblast rpstblastn deltablast]

    # Options the runner sets itself, which *options* may not contain.
    RESERVED_OPTIONS = %w[-query -db -subject -out -outfmt -html]

    # The `-outfmt 7` columns of `Format::Tabular` runs.
    DEFAULT_FIELDS = %w[qseqid sseqid saccver pident length mismatch gapopen qstart qend sstart send
      evalue bitscore score nident positive gaps qframe sframe qlen slen stitle qseq sseq]

    getter program : String
    # The database (`-db`), or `nil` when searching *subject*.
    getter db : String?
    # The FASTA file to search instead of a database (`-subject`).
    getter subject : String?
    getter options : Array(String)
    getter format : Format
    # The `-outfmt 7` columns of tabular runs.
    getter fields : Array(String)
    # The program to run: *executable* if given, or *program* found on `PATH`.
    getter executable : String
    getter env : Process::Env
    getter timeout : Time::Span?

    # Raises `ArgumentError` if *program* is not one of `PROGRAMS`, unless
    # exactly one of *db* and *subject* is given, if either starts with `-`,
    # if *options* contains a `RESERVED_OPTIONS` entry, or if *fields* is
    # empty or names a column with a space.
    def initialize(@program : String, *, @db : String? = nil, @subject : String? = nil,
                   options : Enumerable(String) = [] of String, @format : Format = Format::Tabular,
                   fields : Enumerable(String) = DEFAULT_FIELDS, executable : String? = nil,
                   @env : Process::Env = nil, @timeout : Time::Span? = nil)
      unless PROGRAMS.includes?(@program)
        raise ArgumentError.new("Unknown BLAST+ program #{@program.inspect} (known: #{PROGRAMS.join(", ")})")
      end
      if @db.nil? == @subject.nil?
        raise ArgumentError.new("Give exactly one of db: and subject:")
      end
      {@db, @subject}.each do |target|
        if target && (target.empty? || target.starts_with?('-'))
          raise ArgumentError.new("Invalid database or subject #{target.inspect}")
        end
      end
      @options = options.to_a
      if reserved = @options.find(&.in?(RESERVED_OPTIONS))
        raise ArgumentError.new("Option #{reserved} is set by the runner")
      end
      @fields = fields.to_a
      if @fields.empty? || @fields.any? { |field| field.empty? || field.each_char.any?(&.whitespace?) }
        raise ArgumentError.new("Invalid tabular fields: #{@fields.inspect}")
      end
      @executable = executable || @program
      if @format.wu_blast?
        raise ArgumentError.new("WU-BLAST is discontinued; Bio::Blast::Runner runs BLAST+ only (WU-BLAST reports are parse-only)")
      end
    end

    # The `-outfmt` value for *format*.
    def outfmt : String
      case @format
      in Format::Text    then "0"
      in Format::XML     then "5"
      in Format::Tabular then "7 #{@fields.join(' ')}"
      in Format::WUBlast then raise ArgumentError.new("WU-BLAST is discontinued; Bio::Blast::Runner runs BLAST+ only")
      end
    end

    # The command the runner runs: the executable and each argument.
    #
    # ```
    # Bio::Blast::Runner.new("blastn", db: "nt", options: ["-evalue", "1e-5"], format: :text).command
    # # => ["blastn", "-db", "nt", "-evalue", "1e-5", "-outfmt", "0", "-query", "-"]
    # ```
    def command : Array(String)
      args = [@executable]
      if db = @db
        args << "-db" << db
      elsif subject = @subject
        args << "-subject" << subject
      end
      args.concat(@options)
      args << "-outfmt" << outfmt << "-query" << "-"
    end

    # Searches *input* and returns one report per query.
    #
    # *input* is FASTA text (or a bare sequence, which BLAST+ accepts), an
    # `IO` of either, a `Bio::Sequence`, or several, written as FASTA.
    # Raises as described for `Runner`.
    def query(input : String | IO | Bio::Sequence | Enumerable(Bio::Sequence)) : Array(Report)
      reports = [] of Report
      each_report(input) { |report| reports << report }
      reports
    end

    # Searches *input* (see `#query`) and yields each report as BLAST writes
    # it. If the block raises, the program is killed and the exception
    # propagates.
    def each_report(input : String | IO | Bio::Sequence | Enumerable(Bio::Sequence), & : Report ->) : Nil
      parse_error = nil
      Command.run(command, input: Runner.fasta(input), env: @env, timeout: @timeout) do |stdout|
        reader = Bio::Blast.reader(stdout, format: @format, gzip: false)
        begin
          reader.each { |report| yield report }
        rescue ex : ParseError
          parse_error = ex
        end
      end
      parse_error.try { |error| raise error }
    end

    # :nodoc:
    def self.fasta(input : String | IO | Bio::Sequence | Enumerable(Bio::Sequence)) : String | IO
      case input
      when String, IO    then input
      when Bio::Sequence then input.output(:fasta)
      else                    input.join(&.output(:fasta))
      end
    end
  end
end
