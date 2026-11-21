require "./errors"

module Bio
  # Runs external programs without a shell.
  #
  # A command is an array: the program, then each argument. Every element
  # reaches the program as one literal argument, so spaces, quotes, `*`, `;`,
  # `$(...)`, and newlines are never interpreted. The program is a path, or a
  # name looked up in `PATH` (the parent's, not *env*'s). There is no way to
  # pass a shell string; run `["/bin/sh", "-c", script]` explicitly if a
  # script is really wanted.
  #
  # ```
  # result = Bio::Command.run(["blastn", "-query", "my reads.fa", "-outfmt", "6"])
  # result.stdout # => tabular hits
  #
  # # Stream a large output instead of holding it in memory:
  # Bio::Command.run(["blastn", "-query", "-", "-outfmt", "6"], input: File.open("q.fa")) do |stdout|
  #   stdout.each_line { |line| puts line }
  # end
  # ```
  #
  # Standard error is always captured, so a failure can report it. Standard
  # input is the null device unless *input* is given; a `String` or `Bytes` is
  # written as is, and an `IO` is copied to the program until its end. The
  # three streams are serviced at the same time, so a program that writes a lot
  # to both outputs, or that writes before it has read all its input, never
  # blocks the runner. If the program exits without reading all of *input*,
  # the rest is discarded; once it has exited the runner stops waiting for
  # *input*, so an `IO` that never ends cannot hang it. A read of *input*
  # already in progress then finishes in the background and its data is
  # dropped. The caller's `IO` is never closed.
  #
  # With *timeout*, a program still running after that long is sent
  # `SIGTERM`, then `SIGKILL` if it is still running *kill_after* later, and
  # `Bio::CommandError#timed_out?` is raised (even with `check: false`). If
  # programs it started keep its output open after that, the runner stops
  # reading after another *kill_after* and returns; those programs are not
  # killed. On Windows both signals are a forced termination.
  #
  # A program that cannot be started (missing, not executable, or a missing
  # *chdir*), exits with a nonzero status, or is killed by a signal raises
  # `Bio::CommandError`, which carries the command, exit status or signal, and
  # captured standard error. `run(check: false)` returns the `Result` instead
  # of raising for a status.
  #
  # ```
  # Bio::Command.run(["blastn", "-query", "q.fa"], timeout: 30.minutes)
  # ```
  #
  # ## Differences from BioRuby
  #
  # `call_command`/`call_command_popen` become the block form of `run`, which
  # yields standard output instead of a two-way `IO`; pass standard input as
  # *input*. `query_command` is `query`, and `call_command_open3`/
  # `query_command_open3` are `run`, whose `Result` holds both outputs.
  # BioRuby ignores the exit status; here a failure raises. The shell-string
  # helpers (`escape_shell`, `make_command_line`, `safe_command_line_array`)
  # have no equivalent, since no command is ever passed through a shell; use
  # `Process.quote` to display one. The temporary-directory and HTTP helpers
  # are not part of this module.
  module Command
    # How long a timed-out program has between `SIGTERM` and `SIGKILL`.
    DEFAULT_KILL_AFTER = 5.seconds

    # What a program may read on standard input.
    alias Input = String | Bytes | IO?

    # A finished program: its command, status, and both outputs.
    struct Result
      # The command as run: the program, then its arguments.
      getter command : Array(String)

      # The process status.
      getter status : Process::Status

      # Everything the program wrote to standard output. Bytes that are not
      # valid UTF-8 are kept; `stdout.to_slice` gives them back exactly.
      getter stdout : String

      # Everything the program wrote to standard error.
      getter stderr : String

      def initialize(@command : Array(String), @status : Process::Status, @stdout : String, @stderr : String)
      end

      # Returns `true` if the program exited with status 0.
      def success? : Bool
        @status.success?
      end

      # The exit status, or `nil` if the program was killed by a signal.
      def exit_code : Int32?
        @status.exit_code?
      end

      # The signal that killed the program, or `nil` if it exited.
      def signal : Signal?
        @status.exit_signal?
      end

      # Raises `Bio::CommandError` unless `success?`; returns `self` otherwise.
      def check! : self
        Command.check(@command, @status, @stderr)
        self
      end
    end

    # Runs *command* to completion and returns its `Result`.
    #
    # Raises `Bio::CommandError` if the program cannot be started, or, when
    # *check* is `true`, if it does not exit with status 0. Raises
    # `ArgumentError` if *command* is empty. *env* is merged into the inherited
    # environment, or replaces it when *clear_env* is `true`; *chdir* sets the
    # program's working directory. *timeout* and *kill_after* limit how long
    # it may run (see `Bio::Command`); `ArgumentError` is raised unless both
    # are positive.
    #
    # ```
    # Bio::Command.run(["sort"], input: "b\na\n").stdout  # => "a\nb\n"
    # Bio::Command.run(["false"], check: false).exit_code # => 1
    # ```
    def self.run(command : Enumerable(String), *, input : Input = nil, env : Process::Env = nil,
                 clear_env : Bool = false, chdir : Path | String? = nil, check : Bool = true,
                 timeout : Time::Span? = nil, kill_after : Time::Span = DEFAULT_KILL_AFTER) : Result
      stdout = IO::Memory.new
      _, args, status, stderr = execute(command, input, env, clear_env, chdir, timeout, kill_after) do |output|
        IO.copy(output, stdout)
      end
      result = Result.new(args, status, String.new(stdout.to_slice), stderr)
      check ? result.check! : result
    end

    # Runs *command*, yields its standard output as it is written, and returns
    # the block's value once the program has finished.
    #
    # Output the block leaves unread is read and discarded, so the program can
    # finish and its status still counts; a block that closes the `IO` early
    # may make the program fail on a broken pipe. If the block raises, the
    # program is killed and the exception propagates. On a *timeout* the
    # program is killed and the `IO` reaches its end (or is closed, if other
    # programs hold it open), so a block reading it returns or raises and
    # `Bio::CommandError` is raised; a block waiting on anything else is not
    # interrupted. Otherwise raises
    # `Bio::CommandError` if the program cannot be started or does not exit
    # with status 0. The other arguments are as for the capturing `run`.
    #
    # ```
    # count = Bio::Command.run(["cat", "reads.fa"]) do |stdout|
    #   stdout.each_line.count(&.starts_with?('>'))
    # end
    # ```
    def self.run(command : Enumerable(String), *, input : Input = nil, env : Process::Env = nil,
                 clear_env : Bool = false, chdir : Path | String? = nil,
                 timeout : Time::Span? = nil, kill_after : Time::Span = DEFAULT_KILL_AFTER, & : IO -> T) : T forall T
      value, args, status, stderr = execute(command, input, env, clear_env, chdir, timeout, kill_after) do |output|
        result = yield output
        drain(output) unless output.closed?
        result
      end
      check(args, status, stderr)
      value
    end

    # Runs *command* with *input* on standard input and returns its standard
    # output (BioRuby's `query_command`). Raises like `run`.
    #
    # ```
    # Bio::Command.query(["sort"], "b\na\n") # => "a\nb\n"
    # ```
    def self.query(command : Enumerable(String), input : Input = nil, *, env : Process::Env = nil,
                   clear_env : Bool = false, chdir : Path | String? = nil,
                   timeout : Time::Span? = nil, kill_after : Time::Span = DEFAULT_KILL_AFTER) : String
      run(command, input: input, env: env, clear_env: clear_env, chdir: chdir,
        timeout: timeout, kill_after: kill_after).stdout
    end

    # :nodoc:
    def self.check(command : Array(String), status : Process::Status, stderr : String) : Nil
      return if status.success?
      if signal = status.exit_signal?
        raise CommandError.new("Program was killed by a signal", command: command, signal: signal, stderr: stderr)
      end
      raise CommandError.new("Program failed", command: command, exit_status: status.exit_code?, stderr: stderr)
    end

    # Starts the program, yields its standard output, and returns the block's
    # value, the command, status, and standard error once it has exited.
    # Standard input and error are serviced by fibers while the block runs.
    private def self.execute(command, input, env, clear_env, chdir, timeout, kill_after,
                             & : IO -> T) : {T, Array(String), Process::Status, String} forall T
      args = command.to_a
      raise ArgumentError.new("Empty command") if args.empty?
      validate_limits(timeout, kill_after)
      source = input_io(input)
      process = start(args, source, env, clear_env, chdir)
      watchdog = timeout.try { |span| Watchdog.new(process, span, kill_after) }

      # Buffered so a fiber left behind never blocks on send.
      stderr_done = Channel(Exception?).new(1)
      input_done = Channel(Exception?).new(1)
      stderr = IO::Memory.new
      spawn { collect(process.error, stderr, stderr_done) }
      spawn { feed(source, process.input, input_done) } if source

      begin
        value = yield process.output
      rescue ex
        process.terminate(graceful: false) rescue nil
        killed_status = process.wait rescue nil
        if watchdog.try(&.stop)
          raise timeout_error(args, process_status: killed_status, stderr: stderr, timeout: timeout, cause: ex)
        end
        raise ex
      end

      stderr_error = stderr_done.receive
      status = process.wait
      if watchdog.try(&.stop)
        raise timeout_error(args, process_status: status, stderr: stderr, timeout: timeout)
      end
      raise stderr_error if stderr_error
      raise_input_error(input_done)
      {value, args, status, String.new(stderr.to_slice)}
    end

    private def self.validate_limits(timeout : Time::Span?, kill_after : Time::Span) : Nil
      if timeout && timeout <= Time::Span.zero
        raise ArgumentError.new("Timeout must be positive: #{timeout}")
      end
      raise ArgumentError.new("kill_after must be positive: #{kill_after}") if kill_after <= Time::Span.zero
    end

    # Raises the input fiber's read error, if it has sent one. Called once the
    # program has exited: a fiber still reading the caller's `IO` is left to
    # finish on its own, and a read error comes before end of input (see
    # `feed`), so one that mattered is already here.
    private def self.raise_input_error(input_done : Channel(Exception?)) : Nil
      select
      when input_error = input_done.receive
        raise input_error if input_error
      else
      end
    end

    private def self.timeout_error(args, *, process_status, stderr, timeout, cause = nil) : CommandError
      CommandError.new("Program timed out", command: args, timeout: timeout,
        exit_status: process_status.try(&.exit_code?), signal: process_status.try(&.exit_signal?),
        stderr: String.new(stderr.to_slice), cause: cause)
    end

    # Stops a program that runs past its timeout: `SIGTERM`, then `SIGKILL`
    # after *kill_after*, then, after another *kill_after*, closes the pipes in
    # case programs it started still hold them open.
    private class Watchdog
      @fired = Atomic(Bool).new(false)
      @finished = Channel(Nil).new(1)

      def initialize(@process : Process, timeout : Time::Span, @kill_after : Time::Span)
        spawn { watch(timeout) }
      end

      # Tells the watchdog the program has finished; returns `true` if the
      # timeout had already fired.
      def stop : Bool
        select
        when @finished.send(nil)
        else
        end
        @fired.get
      end

      private def watch(timeout : Time::Span) : Nil
        return if finished_within?(timeout)
        @fired.set(true)
        @process.terminate(graceful: true) rescue nil
        return if finished_within?(@kill_after)
        @process.terminate(graceful: false) rescue nil
        return if finished_within?(@kill_after)
        @process.close rescue nil
      end

      private def finished_within?(span : Time::Span) : Bool
        select
        when @finished.receive
          true
        when timeout(span)
          false
        end
      end
    end

    private def self.input_io(input : Input) : IO?
      case input
      in String then IO::Memory.new(input)
      in Bytes  then IO::Memory.new(input, writable: false)
      in IO     then input
      in Nil    then nil
      end
    end

    private def self.start(args : Array(String), source : IO?, env, clear_env, chdir) : Process
      # A missing directory would otherwise be reported as a missing program.
      if chdir && !Dir.exists?(chdir)
        raise CommandError.new("Working directory does not exist: #{chdir}", command: args)
      end
      Process.new(args[0], args[1..], env: env, clear_env: clear_env, shell: false,
        input: source ? Process::Redirect::Pipe : Process::Redirect::Close,
        output: Process::Redirect::Pipe, error: Process::Redirect::Pipe, chdir: chdir)
    rescue ex : File::Error
      raise CommandError.new("Could not start program: #{ex.os_error.try(&.message) || ex.message}",
        command: args, cause: ex)
    end

    # Copies *source* to the program's standard input, then closes it. Stops
    # quietly if the program closes its end. The result (`nil` or the error
    # reading *source*) is sent before stdin is closed, so it is queued before
    # the program can see the end of its input.
    private def self.feed(source : IO, stdin : IO, done : Channel(Exception?)) : Nil
      error = nil
      buffer = Bytes.new(IO::DEFAULT_BUFFER_SIZE)
      begin
        while (count = source.read(buffer)) > 0
          begin
            stdin.write(buffer[0, count])
          rescue IO::Error
            break
          end
        end
      rescue ex
        error = ex
      end
      done.send(error)
      stdin.close rescue nil
    end

    private def self.collect(output : IO, sink : IO, done : Channel(Exception?)) : Nil
      IO.copy(output, sink)
      done.send(nil)
    rescue ex
      done.send(ex)
    end

    private def self.drain(output : IO) : Nil
      buffer = Bytes.new(IO::DEFAULT_BUFFER_SIZE)
      while output.read(buffer) > 0
      end
    end
  end
end
