require "file_utils"
require "../command"
require "../sequence"
require "../alignment"

module Bio
  class Alignment
    # Base class of the runners of multiple alignment programs:
    # `Bio::ClustalW`, `Bio::MAFFT`, `Bio::Muscle`, `Bio::Probcons`, and
    # `Bio::Tcoffee`. BioRuby's `Bio::Alignment::FactoryTemplate`.
    #
    # ```
    # seqs = [Bio::Sequence.new("MKVLAAGIV", entry_id: "a"), Bio::Sequence.new("MKVAAGIV", entry_id: "b")]
    # result = Bio::MAFFT.new(["--auto"]).query(seqs)
    # result.alignment.names # => ["a", "b"]
    # result.output          # => the program's alignment, as written
    # result.log             # => what it wrote to standard error
    # ```
    #
    # A factory writes its input as FASTA to a file in a new temporary
    # directory, runs the program there through `Bio::Command` (an argument
    # array, never a shell), reads the alignment from standard output or from
    # the file the program wrote, and removes the directory. Sequences are
    # named by their `entry_id` (or `definition`) as `Bio::Sequence#output`
    # writes them; programs shorten names at the first space, and some
    # reorder rows, so the alignment's names and order are the program's.
    #
    # Each subclass rejects the options that would change where or in what
    # format the program writes (`reserved?`). A program that cannot start,
    # exits nonzero, or runs past *timeout* raises `Bio::CommandError`;
    # output that does not parse raises `Bio::ParseError`.
    abstract class Factory
      # What a program's alignment is written as.
      enum Output
        # Aligned multi-FASTA, read by `MultiFastaFormat`.
        Fasta
        # ClustalW `.aln`, read by `Bio::ClustalW::Report`.
        Clustal
      end

      # The alignment, the program's raw output, and its standard error.
      record Result, alignment : Alignment, output : String, log : String

      getter options : Array(String)
      # The program run: *executable*, or the subclass's `default_program`
      # found on `PATH`.
      getter executable : String
      getter env : Process::Env
      getter timeout : Time::Span?
      # The alphabet of the alignment, or `nil` to guess it.
      getter alphabet : Alphabet?

      # Raises `ArgumentError` if an option is reserved by the subclass.
      def initialize(options : Enumerable(String) = [] of String, *, executable : String? = nil,
                     @env : Process::Env = nil, @timeout : Time::Span? = nil, @alphabet : Alphabet? = nil)
        @options = options.to_a
        if reserved = @options.find { |option| reserved?(option) }
          raise ArgumentError.new("Option #{reserved} is set by #{self.class}")
        end
        @executable = executable || default_program
      end

      # The program name looked up on `PATH` when no *executable* is given.
      abstract def default_program : String

      # How the program writes its alignment.
      abstract def output_format : Output

      # The arguments after the executable for aligning the FASTA file at
      # *input*. *output* is a path in the same temporary directory where
      # the program may write its alignment; return `true` from
      # `writes_output_file?` if it does.
      abstract def arguments(input : String, output : String) : Array(String)

      # Returns `true` if the program writes its alignment to the *output*
      # path, `false` if to standard output.
      abstract def writes_output_file? : Bool

      # Returns `true` if *option* may not be passed by the caller.
      abstract def reserved?(option : String) : Bool

      # The command run for *input* and *output* paths.
      def command(input : String, output : String) : Array(String)
        [@executable] + arguments(input, output)
      end

      # Aligns *sequences*, given as `Bio::Sequence`s or as FASTA text.
      def query(sequences : Enumerable(Bio::Sequence) | String) : Result
        with_workdir do |dir|
          input = File.join(dir, "input.fa")
          File.write(input, sequences.is_a?(String) ? sequences : sequences.join(&.output(:fasta)))
          run(input, dir)
        end
      end

      # Aligns the sequences in the FASTA file at *path*.
      def query_by_filename(path : Path | String) : Result
        path = path.to_s
        raise ArgumentError.new("Invalid file name #{path.inspect}") if path.empty? || path.starts_with?('-')
        with_workdir { |dir| run(File.expand_path(path), dir) }
      end

      # Same as `query(sequences).alignment`. BioRuby's `query_align`.
      def align(sequences : Enumerable(Bio::Sequence) | String) : Alignment
        query(sequences).alignment
      end

      # Parses *text* as this program's output.
      def parse(text : String) : Alignment
        case output_format
        in Output::Fasta   then MultiFastaFormat.new(text, alphabet: @alphabet).alignment
        in Output::Clustal then ClustalW::Report.new(text, alphabet: @alphabet).alignment
        end
      end

      private def run(input : String, dir : String) : Result
        output = File.join(dir, "output.aln")
        result = Command.run(command(input, output), env: @env, timeout: @timeout, chdir: dir)
        text = if writes_output_file?
                 File.exists?(output) ? File.read(output) : raise ParseError.new("#{@executable} wrote no alignment file", format: output_format.to_s)
               else
                 result.stdout
               end
        Result.new(parse(text), text, result.stderr)
      end

      private def with_workdir(& : String -> T) : T forall T
        dir = File.tempname("bio-alignment")
        Dir.mkdir(dir, 0o700)
        begin
          yield dir
        ensure
          FileUtils.rm_rf(dir)
        end
      end

      # Returns `true` if *option* is one of *names*, or one of them followed
      # by `=` and a value.
      protected def self.named?(option : String, names : Enumerable(String)) : Bool
        name = option.partition('=')[0]
        names.includes?(name)
      end
    end
  end
end

require "./multi_fasta"
require "../clustalw"
