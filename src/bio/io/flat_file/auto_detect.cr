module Bio::FlatFile
  # Maps detected format names to the entry classes that read them.
  #
  # Detection itself is `Bio::FormatDetector`'s: an `AutoDetect` asks its
  # detector for the one format matching the start of the input, then looks up
  # the entry class registered under that name. Entry classes register when
  # their file is required, so `.default` knows every class in the program:
  #
  # ```
  # Bio::FlatFile::AutoDetect.default.names # => ["FASTA", "QUAL", "FASTQ", "GenBank", "GenPept", "EMBL", "UniProtKB"]
  # ```
  #
  # It never guesses. Unknown and ambiguous input raise the detector's
  # `Bio::FormatDetectionError`; a format that is detected but has no entry
  # class raises one too, with that format as its only candidate. When the
  # format is known, skip detection with `Bio::FlatFile.open(Klass, ...)`.
  class AutoDetect
    # How to read one format: a new splitter per input, and a parser.
    record Format, name : String, splitter : Proc(Splitter), parser : Proc(RawEntry, Bool, Bio::DB)

    @@registered = {} of String => Format

    # Registers *klass* for every `AutoDetect` later returned by `.default`,
    # replacing a class registered under the same *name*. *name* must be the
    # name the format's detector registers with `Bio::FormatDetector`.
    #
    # *klass* must be a `Bio::DB` subclass that defines the class methods
    # `flat_file_splitter : Bio::FlatFile::Splitter` and
    # `from_flat_file(entry : Bio::FlatFile::RawEntry, *, lenient : Bool)`.
    def self.register(name : String, klass : T.class) : Nil forall T
      @@registered[name] = format(name, klass)
    end

    # A new instance using `Bio::FormatDetector.default` and every registered
    # class. Registering on it does not affect other instances.
    def self.default : AutoDetect
      new(FormatDetector.default, @@registered.values)
    end

    # :nodoc:
    def self.format(name : String, klass : T.class) : Format forall T
      {% unless T < Bio::DB %}
        {% raise "#{T} must be a Bio::DB subclass to be autodetected" %}
      {% end %}
      Format.new(name, -> { T.flat_file_splitter.as(Splitter) },
        ->(raw : RawEntry, lenient : Bool) { T.from_flat_file(raw, lenient: lenient).as(Bio::DB) })
    end

    # The detector that names the format.
    getter detector : FormatDetector

    @formats : Hash(String, Format)

    def initialize(@detector : FormatDetector = FormatDetector.default, formats : Enumerable(Format) = [] of Format)
      @formats = formats.to_h { |format| {format.name, format} }
    end

    # Registers *klass* on this instance only. See `.register`.
    def register(name : String, klass : T.class) : self forall T
      @formats[name] = AutoDetect.format(name, klass)
      self
    end

    # The names that have an entry class, in registration order.
    def names : Array(String)
      @formats.keys
    end

    # Returns how to read the one format that matches *head*.
    #
    # Raises `Bio::FormatDetectionError` if no format or more than one
    # matches, or if the match has no registered entry class.
    def detect(head : Bytes) : Format
      name = @detector.detect(head)
      @formats[name]? || raise FormatDetectionError.new(
        "Detected #{name} input, but no FlatFile entry class is registered for it", candidates: [name])
    end
  end
end
