require "file_utils"
require "../command"
require "../alignment"
require "../tree"
require "../db/newick"
require "./control"

module Bio::PAML
  # Base class of the PAML program runners: `Codeml`, `Baseml`, and `Yn00`.
  #
  # A runner holds a `Control` file, starting from the program's `defaults`.
  # `#query` writes the alignment, the tree, and the control file into a new
  # temporary directory, runs the program there with the control file as its
  # only argument (through `Bio::Command`, never a shell), and parses the
  # `outfile` it writes. The directory is removed afterwards; the other files
  # the program wrote (such as `rst`, `rates`, or `2NG.dN`) are kept in
  # `Result#files`.
  #
  # Failures surface as exceptions: a program that cannot start, exits
  # nonzero, is killed, or runs past *timeout* raises `Bio::CommandError`
  # with its standard error; a program that exits without writing `outfile`
  # raises `Bio::CommandError` too, and a report that does not parse raises
  # `Bio::ParseError`.
  #
  # PAML programs read every option from the control file, so no option is
  # ever passed on the command line, and `Control` rejects values that could
  # be read as a second option or a comment.
  abstract class Runner
    # The result of a run: the `outfile` text, the program's standard output,
    # and the other files it wrote, by name.
    record Result, output : String, stdout : String, files : Hash(String, String)

    # The control file the runner writes, starting from `defaults`.
    getter parameters : Control

    # The program to run: *executable* if given, or `program` found on
    # `PATH`.
    getter executable : String

    getter env : Process::Env
    getter timeout : Time::Span?

    # The result of the last `#query`, or `nil`.
    getter result : Result?

    # The program name, as `"codeml"`.
    abstract def program : String

    # The control-file defaults of this program.
    abstract def defaults : Control

    # *parameters* are set over `defaults`, in order.
    def initialize(parameters : Control | Hash = Control.new, *, executable : String? = nil,
                   @env : Process::Env = nil, @timeout : Time::Span? = nil)
      @parameters = defaults.dup.merge!(parameters.is_a?(Control) ? parameters : Control.new(parameters))
      @executable = executable || program
    end

    # The command run for *control_file*: the executable and the file.
    def command(control_file : String = "control.ctl") : Array(String)
      [@executable, control_file]
    end

    # Runs the program on the control file at *path* as it is, in the
    # current directory, and returns its standard output. Raises
    # `Bio::CommandError` as `Runner` describes.
    def run(path : Path | String) : String
      Command.run(command(path.to_s), env: @env, timeout: @timeout).stdout
    end

    # Runs the program on alignment and tree text in a temporary directory
    # and returns the `Result`. *alignment* is written as `seqfile` and
    # *tree* as `treefile`, replacing those parameters; when *alignment* is
    # `nil`, the `seqfile` parameter must name an existing file. Relative
    # `seqfile`, `treefile`, and `aaRatefile` paths that exist are made
    # absolute first, since the program runs in another directory.
    #
    # Raises `ArgumentError` if there is no sequence file.
    def query_by_string(alignment : String? = nil, tree : String? = nil, *,
                        extra : Hash(String, String) = {} of String => String) : Result
      control = @parameters.dup
      %w[seqfile treefile aaRatefile].each do |key|
        if (value = control[key]?) && !Path.new(value).absolute? && File.exists?(value)
          control[key] = File.expand_path(value)
        end
      end
      unless alignment || control["seqfile"]?
        raise ArgumentError.new("No sequence file: give an alignment or the seqfile parameter")
      end
      directory = File.tempname("bio-paml")
      Dir.mkdir(directory)
      begin
        written = {"control.ctl", "outfile.txt"}.to_a
        control["outfile"] = "outfile.txt"
        if alignment
          File.write(File.join(directory, "seqfile.txt"), alignment)
          control["seqfile"] = "seqfile.txt"
          written << "seqfile.txt"
        end
        if tree
          File.write(File.join(directory, "treefile.txt"), tree)
          control["treefile"] = "treefile.txt"
          written << "treefile.txt"
        end
        extra.each do |key, text|
          name = "#{key}.txt"
          File.write(File.join(directory, name), text)
          control[key] = name
          written << name
        end
        control.write(File.join(directory, "control.ctl"))
        stdout = Command.run(command, env: @env, timeout: @timeout, chdir: directory).stdout
        outfile = File.join(directory, "outfile.txt")
        unless File.file?(outfile)
          raise CommandError.new("#{program} wrote no outfile", command: command, stderr: stdout)
        end
        files = {} of String => String
        Dir.each_child(directory) do |name|
          path = File.join(directory, name)
          files[name] = File.read(path) if !written.includes?(name) && name.matches?(/\A\w/) && File.file?(path)
        end
        @result = Result.new(File.read(outfile), stdout, files)
      ensure
        FileUtils.rm_rf(directory)
      end
    end

    # The PAML sequential format of *alignment*: a header with the number
    # of rows and columns, then each name, two spaces, and its residues on
    # one line. PAML ends a name at two spaces, so a name may hold single
    # spaces. Raises `ArgumentError` if the rows differ in length or a name
    # is empty, starts with a space, holds two spaces in a row or a control
    # character.
    def self.sequential(alignment : Alignment) : String
      raise ArgumentError.new("Alignment has no rows") if alignment.size == 0
      raise ArgumentError.new("Alignment rows differ in length") unless alignment.aligned?
      String.build do |io|
        io << "  " << alignment.size << "  " << alignment.length << "\n\n"
        alignment.each do |row|
          name = row.name
          if name.empty? || name.starts_with?(' ') || name.includes?("  ") || name.each_char.any?(&.control?)
            raise ArgumentError.new("Name #{name.inspect} cannot be written for PAML")
          end
          io << name << "  " << row.seq << '\n'
        end
      end
    end

    # :nodoc:
    def self.sequential_text(alignment : Alignment | String) : String
      alignment.is_a?(String) ? alignment : sequential(alignment)
    end

    # :nodoc:
    def self.tree_text(tree : Bio::Tree | String?) : String?
      tree.is_a?(Bio::Tree) ? tree_file(tree) : tree
    end

    # The PAML tree file of *tree*: a header with the number of leaves and
    # one tree, then the tree in Newick without branch lengths or support,
    # keeping internal labels such as codeml's `#1` branch marks.
    def self.tree_file(tree : Bio::Tree) : String
      "  #{tree.leaves.size}  1\n\n#{tree.to_newick(branch_lengths: false, support: :none, nhx: false, comments: false)}"
    end
  end
end
