module Bio
  # Base class for errors raised by bio-crystal.
  class Error < Exception
  end

  # Invalid or unsupported content in a known input format.
  #
  # Parsers fill in every context field they know: `format` always, the
  # 1-based `line_number` and 0-based `byte_offset` of the offending byte for
  # line-oriented text, and the `entry_id` of the record being parsed once its
  # header has been read. Fields that do not apply or are not yet known are
  # `nil`. `message` repeats the known fields.
  #
  # Parsers are strict by default and raise this error at the first malformed
  # field. A parser that offers `lenient: true` instead logs the same error as
  # a warning (with the error attached to the `Log` entry) and recovers in the
  # way its documentation lists.
  class ParseError < Error
    getter format : String?
    getter line_number : Int64?
    getter byte_offset : Int64?
    getter entry_id : String?

    def initialize(message : String, *, @format : String? = nil, @line_number : Int64? = nil,
                   @byte_offset : Int64? = nil, @entry_id : String? = nil)
      details = [] of String
      details << "format #{@format}" if @format
      details << "line #{@line_number}" if @line_number
      details << "byte #{@byte_offset}" if @byte_offset
      details << "entry #{@entry_id}" if @entry_id
      super(details.empty? ? message : "#{message} (#{details.join(", ")})")
    end
  end

  # Input could not be assigned to exactly one registered format.
  # See `Bio::FormatDetector`.
  class FormatDetectionError < Error
    # The formats that matched: empty when the format is unknown, two or more
    # when it is ambiguous.
    getter candidates : Array(String)

    def initialize(message : String, *, candidates : Enumerable(String) = [] of String)
      @candidates = candidates.to_a
      super(@candidates.empty? ? message : "#{message} (candidates: #{@candidates.join(", ")})")
    end

    # Returns `true` if more than one format matched.
    def ambiguous? : Bool
      @candidates.size > 1
    end
  end

  # No output format is registered under the requested name.
  # See `Bio::Sequence::Format`.
  class UnknownFormatError < Error
    # The requested format name.
    getter name : String

    # The names that were registered when the lookup failed.
    getter known : Array(String)

    def initialize(@name : String, known : Enumerable(String) = [] of String)
      @known = known.to_a
      registered = @known.empty? ? "none registered" : "known: #{@known.join(", ")}"
      super("Unknown output format #{@name.inspect} (#{registered})")
    end
  end

  # A remote request failed.
  #
  # `url` is the request as a URL, with secrets such as API keys redacted;
  # `status_code` is the last HTTP status, `nil` if no response arrived (the
  # connection failure is the `cause`). `server_message` is the service's own
  # explanation, taken from the response body, and `attempts` counts the
  # requests made, retries included. `message` repeats the known fields.
  class NetworkError < Error
    getter url : String?
    getter status_code : Int32?
    getter server_message : String?
    getter attempts : Int32?

    def initialize(message : String, *, @url : String? = nil, @status_code : Int32? = nil,
                   @server_message : String? = nil, @attempts : Int32? = nil, cause : Exception? = nil)
      details = [] of String
      details << "URL #{@url}" if @url
      details << "HTTP #{@status_code}" if @status_code
      details << "#{@attempts} attempts" if (attempts = @attempts) && attempts > 1
      details << "server: #{@server_message}" if @server_message
      super(details.empty? ? message : "#{message} (#{details.join(", ")})", cause)
    end
  end

  # An external program could not be started, exited with a nonzero status,
  # was killed by a signal, or ran past its timeout. See `Bio::Command`.
  #
  # `message` shows the command shell-quoted (see `Process.quote`), so
  # arguments with spaces stay visible as one argument; it was never run
  # through a shell.
  class CommandError < Error
    getter command : Array(String)
    getter exit_status : Int32?

    # The signal that killed the program, if it did not exit.
    getter signal : Signal?
    getter stderr : String?

    # The time limit the program ran past, if it timed out.
    getter timeout : Time::Span?

    def initialize(message : String, *, command : Enumerable(String) = [] of String,
                   @exit_status : Int32? = nil, @signal : Signal? = nil, @stderr : String? = nil,
                   @timeout : Time::Span? = nil, cause : Exception? = nil)
      @command = command.to_a
      details = [] of String
      details << "command #{Process.quote(@command)}" unless @command.empty?
      details << "exit status #{@exit_status}" if @exit_status
      details << "signal #{@signal}" if @signal
      if timeout = @timeout
        details << "timed out after #{timeout.total_seconds} s"
      end
      if (stderr = @stderr) && !(stripped = stderr.strip).empty?
        details << "stderr: #{stripped}"
      end
      super(details.empty? ? message : "#{message} (#{details.join(", ")})", cause)
    end

    # Returns `true` if the program was stopped for running past its timeout.
    def timed_out? : Bool
      !@timeout.nil?
    end
  end
end
