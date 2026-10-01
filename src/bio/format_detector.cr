require "./errors"

module Bio
  # Identifies the format of an input by inspecting its first bytes.
  #
  # Each format that can be detected registers a matcher when its file is
  # required, so `.default` knows every format loaded into the program. A
  # detector reports exactly one format, or raises `Bio::FormatDetectionError`:
  # with no `candidates` when nothing matches, and with every matching format
  # when the input is ambiguous. It never picks one of several matches.
  #
  # ```
  # detector = Bio::FormatDetector.default
  # detector.detect(">seq1\nACGT\n") # => "FASTA"
  # detector.detect("ID   X\n")      # raises Bio::FormatDetectionError
  # ```
  #
  # Detection is only a convenience. When the format is known, use its reader
  # directly (for example `Bio::Fasta::Reader`), which never runs detection.
  # Detection also never chooses a variant that the first bytes cannot settle,
  # such as a FASTQ quality encoding; those stay an explicit reader option.
  class FormatDetector
    # Maximum number of bytes passed to matchers.
    HEAD_SIZE = 4096

    # A named matcher. It receives up to `HEAD_SIZE` bytes from the start of
    # the input, which may end mid-line, and returns whether the input could be
    # in this format.
    record Format, name : String, matcher : Proc(Bytes, Bool)

    @@registered = [] of Format

    # Adds a format to every detector later returned by `.default`, replacing
    # one with the same name. Format files call this when required.
    def self.register(name : String, &matcher : Bytes -> Bool) : Nil
      @@registered.reject! { |format| format.name == name }
      @@registered << Format.new(name, matcher)
    end

    # A new detector for every registered format. Registering formats on it
    # does not affect other detectors.
    def self.default : FormatDetector
      new(@@registered)
    end

    # The formats this detector checks, in registration order.
    getter formats : Array(Format)

    # Creates a detector for a copy of *formats*.
    def initialize(formats : Enumerable(Format) = [] of Format)
      @formats = formats.to_a.dup
    end

    # Adds a format to this detector only, replacing one with the same name.
    def register(name : String, &matcher : Bytes -> Bool) : self
      @formats.reject! { |format| format.name == name }
      @formats << Format.new(name, matcher)
      self
    end

    # Names of the formats this detector checks.
    def names : Array(String)
      @formats.map(&.name)
    end

    # Names of every format whose matcher accepts *head*.
    def candidates(head : Bytes) : Array(String)
      head = head[0, Math.min(head.size, HEAD_SIZE)]
      @formats.select(&.matcher.call(head)).map(&.name)
    end

    # Returns the name of the only format that matches *head*.
    #
    # Raises `Bio::FormatDetectionError` if no format or more than one matches.
    def detect(head : Bytes) : String
      head = head[0, Math.min(head.size, HEAD_SIZE)]
      found = candidates(head)
      return found.first if found.size == 1

      if found.size > 1
        raise FormatDetectionError.new("Ambiguous input format", candidates: found)
      elsif head.all?(&.unsafe_chr.ascii_whitespace?)
        raise FormatDetectionError.new("Cannot detect the format of empty input")
      else
        checked = @formats.empty? ? "no formats registered" : "checked #{names.join(", ")}"
        raise FormatDetectionError.new("Unknown input format (#{checked})")
      end
    end

    # :ditto:
    def detect(head : String) : String
      detect(head.to_slice)
    end

    # Detects the format of *io* from its buffered bytes without consuming
    # them, so the same *io* can then be passed to the reader.
    #
    # Only the bytes *io* already holds in its buffer are inspected, so input
    # that starts with more blank lines than one buffer holds is reported as
    # empty. Raises `ArgumentError` if *io* cannot peek (see `IO#peek`); `File`,
    # `IO::Memory`, and sockets can.
    def detect(io : IO) : String
      head = io.peek || raise ArgumentError.new("Cannot detect the format of an IO that does not support peek")
      detect(head)
    end
  end
end
