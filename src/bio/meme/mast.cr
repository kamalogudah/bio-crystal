require "../errors"
require "../coordinates"
require "../command"
require "../io/report_text"

module Bio::Meme
  # Runs MAST (motif alignment and search) on a motif file and a sequence
  # file, and parses its hit list.
  #
  # ```
  # mast = Bio::Meme::Mast.new("meme.txt", "sequences.fa", options: ["-ev", "10"])
  # mast.command # => ["mast", "-hit_list", "-nostatus", "-ev", "10", "meme.txt", "sequences.fa"]
  # mast.run.hits.each { |hit| puts "#{hit.sequence_name}\t#{hit.motif}\t#{hit.span}" }
  # ```
  #
  # The runner always asks for the hit list on standard output
  # (`-hit_list -nostatus`) and builds the command as an argument array run
  # through `Bio::Command`, never a shell (see "External programs" in
  # `CONTRACTS.md`). A program that cannot start, exits nonzero, is killed,
  # or runs past *timeout* raises `Bio::CommandError`; output that does not
  # parse raises `Bio::ParseError`.
  #
  # ## Differences from BioRuby
  #
  # Options are an array of arguments instead of a hash turned into a shell
  # string, and the files are positional arguments. The options the runner
  # sets itself, and those that write files instead of the hit list
  # (`-o`, `-oc`, `-text`), are rejected.
  class Mast
    # Options the runner sets itself or that stop the hit list reaching
    # standard output.
    RESERVED_OPTIONS = %w[-hit_list -nostatus -o -oc -text -h -version]

    getter motif_file : String
    getter sequence_file : String
    getter options : Array(String)

    # The program to run: *executable* if given, or `mast` found on `PATH`.
    getter executable : String

    getter env : Process::Env
    getter timeout : Time::Span?

    # Raises `ArgumentError` if a file name is empty or starts with `-`, or
    # if *options* contains a `RESERVED_OPTIONS` entry.
    def initialize(@motif_file : String, @sequence_file : String, *, options : Enumerable(String) = [] of String,
                   executable : String? = nil, @env : Process::Env = nil, @timeout : Time::Span? = nil)
      {@motif_file, @sequence_file}.each do |file|
        raise ArgumentError.new("Invalid file name #{file.inspect}") if file.empty? || file.starts_with?('-')
      end
      @options = options.to_a
      if reserved = @options.find(&.in?(RESERVED_OPTIONS))
        raise ArgumentError.new("Option #{reserved} is set by the runner")
      end
      @executable = executable || "mast"
    end

    # The command the runner runs.
    def command : Array(String)
      [@executable, "-hit_list", "-nostatus"] + @options + [@motif_file, @sequence_file]
    end

    # Runs MAST and parses its hit list. Raises as `Mast` describes.
    def run : Report
      Report.new(Command.run(command, env: @env, timeout: @timeout).stdout)
    end

    # A hit of a motif in a sequence, from a MAST hit list.
    #
    # `start_pos` and `end_pos` are MAST's: one-based and inclusive, on the
    # sequence as given, with `start_pos <= end_pos` on either strand.
    # `strand` is `Forward` or `Reverse` for a hit list that gives strands
    # (`+1`, `-1`), and `Unstranded` otherwise (proteins, `-norc` without a
    # sign, or legacy lists without strands).
    record Hit, sequence_name : String, strand : Bio::Strand, motif : Int32, start_pos : Int32, end_pos : Int32,
      pvalue : Float64, motif_id : String? = nil, alt_id : String? = nil, score : Float64? = nil do
      # The number of residues the hit covers. BioRuby's `length` returns
      # one less.
      def length : Int32
        end_pos - start_pos + 1
      end

      # The hit as a zero-based `Bio::Span` with its strand.
      def span : Bio::Span
        Bio::Span.from_one_based(start_pos, end_pos, strand: strand)
      end
    end

    # A MAST hit list (`mast -hit_list`): one `Hit` per line.
    #
    # ```
    # report = Bio::Meme::Mast::Report.new(File.read("hits.txt"))
    # hit = report.hits.first
    # {hit.sequence_name, hit.strand, hit.motif, hit.start_pos, hit.end_pos, hit.pvalue}
    # # => {"seq01", Bio::Strand::Forward, 1, 17, 28, 5.55e-08}
    # ```
    #
    # MAST 5 lists `sequence_name (strand+/-)motif id alt_id hit_start
    # hit_end score hit_p-value`; MAST 4 lists `sequence_name motif
    # hit_start hit_end hit_p-value`, with the strand as the motif's sign
    # when it searched both. The `#` line naming the columns picks the
    # layout; without one, the number of fields does (BioRuby's six-field
    # `sequence_name strand motif start end p-value` included). Other `#`
    # lines are skipped.
    #
    # Raises `Bio::ParseError` (format `MAST`) for a line with the wrong
    # number of fields or a malformed number.
    class Report
      include Enumerable(Hit)

      getter hits = [] of Hit

      # The command line MAST prints at the end, if any.
      getter command_line : String?

      def initialize(input : String | IO)
        report = ReportText.read(input, "MAST")
        columns = nil
        while line = report.gets
          next if line.blank?
          if line.starts_with?('#')
            text = line.lchop('#').strip
            if text.starts_with?("sequence_name")
              columns = text.split.size
            elsif text.starts_with?("mast ")
              @command_line = text
            end
            next
          end
          fields = line.split
          layout = columns || fields.size
          raise report.error("Expected #{layout} fields, found #{fields.size}") unless fields.size == layout
          @hits << case layout
          when 8 then hit(report, fields[0], fields[1], fields[4], fields[5], fields[7], fields[2], fields[3], fields[6])
          when 5 then hit(report, fields[0], fields[1], fields[2], fields[3], fields[4])
          when 6 then hit(report, fields[0], "#{fields[1]}#{fields[2]}", fields[3], fields[4], fields[5])
          else        raise report.error("Expected 5, 6, or 8 fields, found #{fields.size}")
          end
        end
      end

      # Reads the hit list at *path*.
      def self.open(path : Path | String) : self
        File.open(path, "rb") { |file| new(file) }
      end

      def each(& : Hit ->) : Nil
        @hits.each { |hit| yield hit }
      end

      # Alias of `#each` (BioRuby's `each_motif`).
      def each_motif(& : Hit ->) : Nil
        each { |hit| yield hit }
      end

      # Alias of `hits` (BioRuby's `motifs`).
      def motifs : Array(Hit)
        @hits
      end

      private def hit(report : ReportText, name : String, motif : String, start : String, stop : String,
                      pvalue : String, id : String? = nil, alt : String? = nil, score : String? = nil) : Hit
        strand = case motif[0]?
                 when '+' then Bio::Strand::Forward
                 when '-' then Bio::Strand::Reverse
                 else          Bio::Strand::Unstranded
                 end
        number = report.int(motif.lchop('+').lchop('-'), "motif number")
        first, last = report.int(start, "hit start"), report.int(stop, "hit end")
        raise report.error("Hit ends before it starts", entry_id: name) if last < first
        Hit.new(name, strand, number, first, last, report.float(pvalue, "p-value"), id, alt,
          score.try { |value| report.float(value, "score") })
      end
    end
  end
end
