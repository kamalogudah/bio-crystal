require "./command"

module Bio::BlastDB
  # Thin, shell-free wrapper for NCBI BLAST+'s `blastdbcmd` utility.
  class Cmd
    getter executable : String

    def initialize(@executable : String = "blastdbcmd")
      raise ArgumentError.new("executable must not be empty") if @executable.empty?
    end

    # Runs blastdbcmd with the supplied literal arguments. A missing executable
    # is reported by `Bio::CommandError` with its command available.
    def run(arguments : Enumerable(String), *, timeout : Time::Span? = nil) : Bio::Command::Result
      Bio::Command.run([@executable] + arguments.to_a, timeout: timeout)
    end

    def query(database : String, entry : String, *, timeout : Time::Span? = nil) : String
      run(["-db", database, "-entry", entry], timeout: timeout).stdout
    end
  end
end
