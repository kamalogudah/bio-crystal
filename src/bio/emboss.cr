require "./command"
require "./sequence"
require "./db/fasta"
require "./emboss/pairwise"

module Bio
  # Runs EMBOSS programs and parses their pairwise alignment reports.
  #
  # ```
  # Bio::EMBOSS.seqret("embl:X65923") # => the entry as FASTA text
  # Bio::EMBOSS.run("needle", ["-asequence", "a.fa", "-bsequence", "b.fa", "-gapopen", "10", "-gapextend", "0.5"])
  #
  # dna = Bio::Sequence.new("ATGGCCAAGTAA", entry_id: "orf1")
  # Bio::EMBOSS.revseq(dna).first.seq              # => "TTACTTGGCCAT"
  # Bio::EMBOSS.transeq(dna, frame: "1").first.seq # => "MAK*"
  #
  # report = Bio::EMBOSS.needle("a.fa", "b.fa") # a PairwiseReport
  # report.alignments.first.identity
  # ```
  #
  # Every program runs through `Bio::Command` (see "External programs" in
  # `CONTRACTS.md`): the program, the caller's options, then `-auto` (no
  # prompts) and `-stdout` (output on standard output), as an argument
  # array, never through a shell. Sequences given as `Bio::Sequence`s are
  # written as FASTA to the program's standard input (`stdin` as the input
  # sequence). A program that cannot start, exits nonzero, is killed, or
  # runs past *timeout* raises `Bio::CommandError` with EMBOSS's error
  # message; output that does not parse raises `Bio::ParseError`.
  #
  # Every helper takes *executable*, the path of the EMBOSS program to run
  # instead of the one on `PATH`, and *env* and *timeout* as `Bio::Command`
  # does.
  #
  # ## Coordinates
  #
  # EMBOSS positions are one-based and inclusive; `PairwiseAlignment#span1`
  # and `#span2` give zero-based `Bio::Span`s. See `PairwiseAlignment`.
  #
  # ## Differences from BioRuby
  #
  # `Bio::EMBOSS.new(command_line)` and `#exec`, which ran a shell string,
  # have no equivalent; use `run` with an argument array. `run` and the
  # helpers raise `Bio::CommandError` when EMBOSS fails, where BioRuby
  # returned whatever it printed. The pairwise report parser and the
  # sequence helpers are new.
  module EMBOSS
    # Options `run` adds itself, which callers may not pass.
    RESERVED_OPTIONS = %w[-auto -stdout -outfile -filter]

    # What a program name looks like.
    PROGRAM_NAME = /\A[a-z][a-z0-9_]*\z/

    # Runs *program* with *options* and returns its standard output. *input*
    # is the program's standard input. Raises `ArgumentError` for a program
    # name that is not a lower-case word or for a `RESERVED_OPTIONS` entry.
    def self.run(program : String, options : Enumerable(String) = [] of String, *, input : Command::Input = nil,
                 executable : String? = nil, env : Process::Env = nil, timeout : Time::Span? = nil) : String
      Command.run(command(program, options, executable), input: input, env: env, timeout: timeout).stdout
    end

    # The command `run` runs.
    def self.command(program : String, options : Enumerable(String) = [] of String,
                     executable : String? = nil) : Array(String)
      raise ArgumentError.new("Invalid EMBOSS program name #{program.inspect}") unless PROGRAM_NAME.matches?(program)
      args = options.to_a
      if reserved = args.find(&.in?(RESERVED_OPTIONS))
        raise ArgumentError.new("Option #{reserved} is set by Bio::EMBOSS.run")
      end
      [executable || program] + args + ["-auto", "-stdout"]
    end

    # Retrieves the sequence at *usa* (a Uniform Sequence Address, such as
    # `embl:X65923` or `file.fa:seq1`) as FASTA text, or in *format*.
    # BioRuby's `seqret`.
    def self.seqret(usa : String, *, format : String? = nil, executable : String? = nil, env : Process::Env = nil,
                    timeout : Time::Span? = nil) : String
      check_usa(usa)
      options = ["-sequence", usa]
      options.concat(["-osformat", format]) if format
      run("seqret", options, executable: executable, env: env, timeout: timeout)
    end

    # Converts *sequences* to *format* (an EMBOSS output format, such as
    # `embl` or `genbank`) with seqret.
    def self.seqret(sequences : Bio::Sequence | Enumerable(Bio::Sequence), *, format : String,
                    executable : String? = nil, env : Process::Env = nil, timeout : Time::Span? = nil) : String
      run("seqret", ["-sequence", "stdin", "-osformat", format], input: fasta(sequences),
        executable: executable, env: env, timeout: timeout)
    end

    # Retrieves the database entry at *usa* in its original format.
    # BioRuby's `entret`.
    def self.entret(usa : String, *, executable : String? = nil, env : Process::Env = nil,
                    timeout : Time::Span? = nil) : String
      check_usa(usa)
      run("entret", ["-sequence", usa], executable: executable, env: env, timeout: timeout)
    end

    # The reverse complements of *sequences*, from revseq. EMBOSS names
    # each as its input and adds `Reversed:` to its definition.
    def self.revseq(sequences : Bio::Sequence | Enumerable(Bio::Sequence), *, executable : String? = nil,
                    env : Process::Env = nil, timeout : Time::Span? = nil) : Array(Bio::Sequence)
      parse_fasta(run("revseq", ["-sequence", "stdin", "-osformat", "fasta"], input: fasta(sequences),
        executable: executable, env: env, timeout: timeout))
    end

    # The translations of *sequences* in *frame* (`1`, `2`, `3`, `F`, `-1`,
    # `-2`, `-3`, `R`, or `6`) with genetic *table* (NCBI number), from
    # transeq. EMBOSS names each translation as its input with `_` and the
    # frame number.
    def self.transeq(sequences : Bio::Sequence | Enumerable(Bio::Sequence), *, frame : String = "1",
                     table : Int32 = 1, executable : String? = nil, env : Process::Env = nil,
                     timeout : Time::Span? = nil) : Array(Bio::Sequence)
      unless frame.in?(%w[1 2 3 F -1 -2 -3 R 6])
        raise ArgumentError.new("Invalid frame #{frame.inspect}")
      end
      parse_fasta(run("transeq", ["-sequence", "stdin", "-frame", frame, "-table", table.to_s, "-osformat", "fasta"],
        input: fasta(sequences), executable: executable, env: env, timeout: timeout))
    end

    # Aligns each sequence of *bsequence* with *asequence* globally (needle)
    # and parses the report. The sequences are USAs or file names;
    # *options* are passed after them, such as `["-gapopen", "10"]`.
    def self.needle(asequence : String, bsequence : String, options : Enumerable(String) = [] of String, *,
                    executable : String? = nil, env : Process::Env = nil, timeout : Time::Span? = nil) : PairwiseReport
      pairwise("needle", asequence, bsequence, options, executable, env, timeout)
    end

    # As `needle`, with a local alignment (water).
    def self.water(asequence : String, bsequence : String, options : Enumerable(String) = [] of String, *,
                   executable : String? = nil, env : Process::Env = nil, timeout : Time::Span? = nil) : PairwiseReport
      pairwise("water", asequence, bsequence, options, executable, env, timeout)
    end

    private def self.pairwise(program : String, asequence : String, bsequence : String, options : Enumerable(String),
                              executable : String?, env : Process::Env, timeout : Time::Span?) : PairwiseReport
      check_usa(asequence)
      check_usa(bsequence)
      defaults = options.to_a
      %w[-gapopen 10 -gapextend 0.5].each_slice(2) do |(option, value)|
        defaults.concat([option, value]) unless defaults.includes?(option)
      end
      PairwiseReport.new(run(program, ["-asequence", asequence, "-bsequence", bsequence] + defaults,
        executable: executable, env: env, timeout: timeout))
    end

    private def self.check_usa(usa : String) : Nil
      raise ArgumentError.new("Invalid sequence address #{usa.inspect}") if usa.empty? || usa.starts_with?('-')
    end

    private def self.fasta(sequences : Bio::Sequence | Enumerable(Bio::Sequence)) : String
      sequences.is_a?(Bio::Sequence) ? sequences.output(:fasta) : sequences.join(&.output(:fasta))
    end

    private def self.parse_fasta(text : String) : Array(Bio::Sequence)
      Bio::Fasta::Reader.new(IO::Memory.new(text)).map(&.to_biosequence).to_a
    end
  end
end
