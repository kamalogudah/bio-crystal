module Bio
  # Base class for errors raised by bio-crystal.
  class Error < Exception
  end

  # Invalid or unsupported content in a known input format.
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
  class FormatDetectionError < Error
    getter candidates : Array(String)

    def initialize(message : String, *, candidates : Enumerable(String) = [] of String)
      @candidates = candidates.to_a
      super(@candidates.empty? ? message : "#{message} (candidates: #{@candidates.join(", ")})")
    end
  end

  # A remote request failed.
  class NetworkError < Error
    getter url : String?
    getter status_code : Int32?

    def initialize(message : String, *, @url : String? = nil, @status_code : Int32? = nil)
      details = [] of String
      details << "URL #{@url}" if @url
      details << "HTTP #{@status_code}" if @status_code
      super(details.empty? ? message : "#{message} (#{details.join(", ")})")
    end
  end

  # An external program failed to run or returned a nonzero status.
  class CommandError < Error
    getter command : Array(String)
    getter exit_status : Int32?
    getter stderr : String?

    def initialize(message : String, *, command : Enumerable(String) = [] of String,
                   @exit_status : Int32? = nil, @stderr : String? = nil)
      @command = command.to_a
      details = [] of String
      details << "command #{@command.join(" ")}" unless @command.empty?
      details << "exit status #{@exit_status}" if @exit_status
      if (stderr = @stderr) && !stderr.empty?
        details << "stderr: #{stderr}"
      end
      super(details.empty? ? message : "#{message} (#{details.join(", ")})")
    end
  end
end
