require "../spec_helper"

# Every program here is a shell script in spec/support/command; no external
# bioinformatics binary is needed.

private def argv(*args : String) : Array(String)
  [command_script("argv.sh"), *args]
end

private def split_nul(output : String) : Array(String)
  output.split('\0').tap(&.pop)
end

private def run_args(args : Array(String)) : Array(String)
  split_nul(Bio::Command.run([command_script("argv.sh")] + args).stdout)
end

describe Bio::Command do
  describe "literal arguments" do
    it "passes plain arguments in order" do
      run_args(["first", "second", "third"]).should eq(["first", "second", "third"])
    end

    it "keeps arguments with spaces whole" do
      run_args(["this is", "a test for", "escape of space"]).should eq(["this is", "a test for", "escape of space"])
    end

    it "never interprets shell metacharacters" do
      args = [
        %(test (a) *.* 'argument 1'), %('test' (b) *.* argument 2), "arg3",
        "a;b", "a|b", "a&&b", "a > out.txt", "< in", "$HOME", "${PATH}", "`id`", "$(id)",
        %("double"), %(back\\slash), "tab\there", "line\nbreak", "#comment", "~", "*", "?",
        "-n", "--", "", " ", "naïve δ 🧬",
      ]
      run_args(args).should eq(args)
    end

    it "does not run command substitutions or redirections" do
      with_tempdir do |dir|
        marker = File.join(dir, "pwned")
        Bio::Command.run(argv("$(touch #{marker})", "`touch #{marker}`", "; touch #{marker}", "> #{marker}"))
        File.exists?(marker).should be_false
      end
    end

    it "runs a program whose path has spaces and metacharacters" do
      with_tempdir do |dir|
        subdir = File.join(dir, "dir with space; $(x)")
        Dir.mkdir(subdir)
        program = File.join(subdir, "argv 'tool'.sh")
        File.copy(command_script("argv.sh"), program)
        File.chmod(program, 0o755)

        split_nul(Bio::Command.run([program, "a b"]).stdout).should eq(["a b"])
      end
    end

    it "accepts any enumerable of strings" do
      split_nul(Bio::Command.run({command_script("argv.sh"), "x y"}).stdout).should eq(["x y"])
    end

    it "rejects an empty command" do
      expect_raises(ArgumentError, "Empty command") { Bio::Command.run([] of String) }
    end
  end

  describe ".run" do
    it "returns stdout, stderr, and the status of a successful program" do
      result = Bio::Command.run([command_script("fail.sh"), "0", "out", "warning"])

      result.success?.should be_true
      result.exit_code.should eq(0)
      result.signal.should be_nil
      result.stdout.should eq("out")
      result.stderr.should eq("warning")
      result.command.should eq([command_script("fail.sh"), "0", "out", "warning"])
    end

    it "raises CommandError with the exit status and stderr on a nonzero exit" do
      command = [command_script("fail.sh"), "3", "partial", "bad query"]
      error = expect_raises(Bio::CommandError, "exit status 3") { Bio::Command.run(command) }

      error.command.should eq(command)
      error.exit_status.should eq(3)
      error.signal.should be_nil
      error.stderr.should eq("bad query")
      error.message.to_s.should contain("stderr: bad query")
    end

    it "returns the failed result when check is false" do
      result = Bio::Command.run([command_script("fail.sh"), "7", "partial", "oops"], check: false)

      result.success?.should be_false
      result.exit_code.should eq(7)
      result.stdout.should eq("partial")
      result.stderr.should eq("oops")
      expect_raises(Bio::CommandError, "exit status 7") { result.check! }
    end

    it "reports a program killed by a signal" do
      error = expect_raises(Bio::CommandError, "signal") { Bio::Command.run([command_script("signal.sh")]) }

      error.exit_status.should be_nil
      error.signal.should eq(Signal::TERM)
      error.stderr.should eq("terminating")

      result = Bio::Command.run([command_script("signal.sh")], check: false)
      result.exit_code.should be_nil
      result.signal.should eq(Signal::TERM)
    end

    it "shell-quotes the command in error messages" do
      error = expect_raises(Bio::CommandError) do
        Bio::Command.run([command_script("fail.sh"), "1", "my file.fa", ""])
      end
      error.message.to_s.should contain(Process.quote([command_script("fail.sh"), "1", "my file.fa", ""]))
    end

    it "raises CommandError for a program that does not exist" do
      with_tempdir do |dir|
        missing = File.join(dir, "no-such-program")
        error = expect_raises(Bio::CommandError, "Could not start program") { Bio::Command.run([missing, "x"]) }

        error.command.should eq([missing, "x"])
        error.exit_status.should be_nil
        error.cause.should be_a(File::NotFoundError)
      end
    end

    it "raises CommandError for a program name not on PATH" do
      expect_raises(Bio::CommandError, "Could not start program") do
        Bio::Command.run(["bio-crystal-no-such-program-#{Random.new.hex(4)}"])
      end
    end

    it "raises CommandError for a file that is not executable" do
      with_tempdir do |dir|
        program = File.join(dir, "plain.sh")
        File.copy(command_script("argv.sh"), program)
        File.chmod(program, 0o644)

        error = expect_raises(Bio::CommandError, "Could not start program") { Bio::Command.run([program]) }
        error.cause.should be_a(File::Error)
      end
    end

    it "does not treat a whole command line as a program name" do
      expect_raises(Bio::CommandError, "Could not start program") do
        Bio::Command.run(["#{command_script("argv.sh")} a b"])
      end
    end

    it "gives the program an empty standard input by default" do
      Bio::Command.run([command_script("echo_stdin.sh")]).stdout.should eq("")
    end

    it "writes String, Bytes, and IO input to standard input" do
      script = command_script("echo_stdin.sh")
      Bio::Command.run([script], input: "a\nb\n").stdout.should eq("a\nb\n")
      Bio::Command.run([script], input: Bytes[0, 255, 10]).stdout.to_slice.should eq(Bytes[0, 255, 10])
      Bio::Command.run([script], input: IO::Memory.new("from io")).stdout.should eq("from io")
    end

    it "does not deadlock when a program fills both output pipes and reads a large input" do
      input = "ACGT" * 262_144 # 1 MiB
      result = Bio::Command.run([command_script("flood.sh"), "1024"], input: input)

      result.stderr.bytesize.should eq(1024 * 1024)
      result.stdout.bytesize.should eq(1024 * 1024 + input.bytesize)
      result.stdout.ends_with?(input).should be_true
    end

    it "succeeds when a program exits without reading its input" do
      result = Bio::Command.run([command_script("fail.sh"), "0", "done", ""], input: "N" * (4 * 1024 * 1024))
      result.stdout.should eq("done")
    end

    it "propagates an error reading the input IO" do
      reader, writer = IO.pipe
      reader.close
      expect_raises(IO::Error) { Bio::Command.run([command_script("echo_stdin.sh")], input: reader) }
      writer.close
    end

    it "runs in the given working directory" do
      with_tempdir do |dir|
        result = Bio::Command.run([command_script("env.sh")], chdir: dir)
        result.stdout.lines.first.should eq(File.realpath(dir))

        Bio::Command.run([command_script("env.sh")], chdir: Path[dir]).stdout.lines.first.should eq(File.realpath(dir))
      end
    end

    it "raises CommandError for a working directory that does not exist" do
      with_tempdir do |dir|
        missing = File.join(dir, "missing")
        expect_raises(Bio::CommandError, "Working directory does not exist") do
          Bio::Command.run([command_script("env.sh")], chdir: missing)
        end
      end
    end

    it "merges or replaces the environment" do
      script = command_script("env.sh")
      Bio::Command.run([script], env: {"BIO_COMMAND_TEST" => "a b; $c"}).stdout.lines.last.should eq("a b; $c")
      Bio::Command.run([script]).stdout.lines.last.should eq("unset")
      Bio::Command.run([script], env: {"PATH" => ENV["PATH"], "BIO_COMMAND_TEST" => "only"}, clear_env: true)
        .stdout.lines.last.should eq("only")
    end
  end

  describe ".run with a block" do
    it "streams standard output while the program is still running" do
      reader, writer = IO.pipe
      lines = Bio::Command.run([command_script("stream.sh")], input: reader) do |stdout|
        first = stdout.gets
        # The program is now blocked reading its input, so the first line
        # arrived before it finished.
        writer.puts "go"
        writer.close
        [first, stdout.gets, stdout.gets]
      end

      lines.should eq(["first", "second go", nil])
    end

    it "reads a large output incrementally" do
      total = Bio::Command.run([command_script("flood.sh"), "2048"]) do |stdout|
        buffer = Bytes.new(4096)
        sum = 0
        while (count = stdout.read(buffer)) > 0
          sum += count
        end
        sum
      end
      total.should eq(2048 * 1024)
    end

    it "discards unread output and still checks the status" do
      Bio::Command.run([command_script("flood.sh"), "1024"]) { |_| :ignored }.should eq(:ignored)

      error = expect_raises(Bio::CommandError, "exit status 4") do
        Bio::Command.run([command_script("fail.sh"), "4", "unread", "stream broke"]) { |_| nil }
      end
      error.stderr.should eq("stream broke")
    end

    it "kills the program and re-raises when the block raises" do
      reader, writer = IO.pipe
      expect_raises(Exception, "stop reading") do
        Bio::Command.run([command_script("stream.sh")], input: reader) do |stdout|
          stdout.gets
          raise "stop reading"
        end
      end
      writer.close
    end

    it "raises CommandError when the program cannot be started" do
      expect_raises(Bio::CommandError, "Could not start program") do
        Bio::Command.run(["bio-crystal-no-such-program-#{Random.new.hex(4)}"]) { |stdout| stdout.gets_to_end }
      end
    end
  end

  describe "input that never ends" do
    it "returns once the program exits without reading it" do
      reader, writer = IO.pipe
      result = Bio::Command.run([command_script("fail.sh"), "0", "done", ""], input: reader)

      result.stdout.should eq("done")
      reader.closed?.should be_false
      writer.close
      reader.close
    end

    it "returns once a program that read part of it exits" do
      reader, writer = IO.pipe
      writer.puts "go"
      writer.flush
      lines = Bio::Command.run([command_script("stream.sh")], input: reader, &.gets_to_end.lines)

      lines.should eq(["first", "second go"])
      writer.close
      reader.close
    end

    it "still reports a nonzero exit" do
      reader, writer = IO.pipe
      expect_raises(Bio::CommandError, "exit status 5") do
        Bio::Command.run([command_script("fail.sh"), "5", "", "no input needed"], input: reader)
      end
      writer.close
      reader.close
    end
  end

  describe "timeout" do
    it "terminates a program that runs too long" do
      started = Time.instant
      error = expect_raises(Bio::CommandError, "timed out after 0.2 s") do
        Bio::Command.run([command_script("sleep.sh"), "30", "working"], timeout: 200.milliseconds)
      end

      (Time.instant - started).should be < 5.seconds
      error.timed_out?.should be_true
      error.timeout.should eq(200.milliseconds)
      error.signal.should eq(Signal::TERM)
      error.exit_status.should be_nil
      error.stderr.should eq("working")
    end

    it "raises even with check: false" do
      expect_raises(Bio::CommandError, "timed out") do
        Bio::Command.run([command_script("sleep.sh"), "30", ""], timeout: 100.milliseconds, check: false)
      end
    end

    it "kills a program that ignores SIGTERM after kill_after" do
      error = expect_raises(Bio::CommandError, "timed out") do
        Bio::Command.run([command_script("sleep.sh"), "30", "", "ignore-term"],
          timeout: 100.milliseconds, kill_after: 200.milliseconds)
      end
      error.signal.should eq(Signal::KILL)
    end

    it "returns when a child process keeps the output pipes open" do
      started = Time.instant
      error = expect_raises(Bio::CommandError, "timed out") do
        Bio::Command.run([command_script("sleep.sh"), "5", "", "background"],
          timeout: 100.milliseconds, kill_after: 100.milliseconds)
      end

      (Time.instant - started).should be < 3.seconds
      error.timed_out?.should be_true
    end

    it "stops a streaming block reading the output" do
      first = nil
      error = expect_raises(Bio::CommandError, "timed out") do
        Bio::Command.run([command_script("sleep.sh"), "30", ""], timeout: 200.milliseconds) do |stdout|
          first = stdout.gets
          stdout.gets_to_end
        end
      end

      first.should eq("started")
      error.signal.should eq(Signal::TERM)
    end

    it "stops a streaming block when a child holds the output open" do
      error = expect_raises(Bio::CommandError, "timed out") do
        Bio::Command.run([command_script("sleep.sh"), "5", "", "background"],
          timeout: 100.milliseconds, kill_after: 100.milliseconds, &.gets_to_end)
      end
      error.cause.should be_a(IO::Error)
    end

    it "does not affect a program that finishes in time" do
      result = Bio::Command.run([command_script("fail.sh"), "0", "quick", ""], timeout: 10.seconds)
      result.stdout.should eq("quick")
      Bio::Command.query([command_script("echo_stdin.sh")], "x", timeout: 10.seconds).should eq("x")
    end

    it "rejects a timeout or kill_after that is not positive" do
      script = command_script("argv.sh")
      expect_raises(ArgumentError, "Timeout must be positive") { Bio::Command.run([script], timeout: Time::Span.zero) }
      expect_raises(ArgumentError, "kill_after must be positive") do
        Bio::Command.run([script], timeout: 1.second, kill_after: -1.seconds)
      end
    end
  end

  describe ".query" do
    it "returns standard output for the given input" do
      script = command_script("echo_stdin.sh")
      Bio::Command.query([script]).should eq("")
      Bio::Command.query([script], "987\n123\n").should eq("987\n123\n")
    end

    it "runs in the given working directory" do
      with_tempdir do |dir|
        Bio::Command.query([command_script("env.sh")], chdir: dir).lines.first.should eq(File.realpath(dir))
      end
    end

    it "raises CommandError on failure" do
      expect_raises(Bio::CommandError, "exit status 2") { Bio::Command.query([command_script("fail.sh"), "2"]) }
    end
  end
end
