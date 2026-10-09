class Bio::FlatFileIndex
  # How to index one format: its entry class, how to split and parse it, and
  # which IDs go in which namespace.
  #
  # The primary ID is always the entry's `entry_id`. Register a scheme for
  # another `Bio::DB` class to index it:
  #
  # ```
  # Bio::FlatFileIndex::Scheme.register(Bio::FlatFileIndex::Scheme.new(
  #   "QUAL", "qual", Bio::FastaNumericFormat, "ID"))
  # ```
  class Scheme
    # A secondary namespace: its name and the IDs it gives each entry.
    record Namespace, name : String, keys : Proc(Bio::DB, Array(String))

    @@registered = {} of String => Scheme

    # The `Bio::FlatFile` format name, such as `"GenBank"`.
    getter format : String

    # The OBDA format name stored in `config.dat` as
    # `URN:LSID:open-bio.org:<name>`, such as `"genbank"`.
    getter obda_format : String

    # The class entries are parsed into.
    getter entry_class : Bio::DB.class

    # The name of the primary namespace.
    getter primary : String

    # The secondary namespaces this format offers.
    getter secondary : Array(Namespace)

    # :nodoc:
    getter splitter : Proc(FlatFile::Splitter)

    # :nodoc:
    getter parser : Proc(FlatFile::RawEntry, Bool, Bio::DB)

    # Creates a scheme for *klass*, a `Bio::DB` subclass with the class
    # methods `Bio::FlatFile` needs (`flat_file_splitter`, `from_flat_file`).
    # Namespace names may use letters, digits, `_`, and `-`.
    def self.new(format : String, obda_format : String, klass : T.class, primary : String,
                 secondary : Enumerable(Namespace) = [] of Namespace) : self forall T
      reader = FlatFile::AutoDetect.format(format, klass)
      new(format, obda_format, klass, primary, secondary.to_a, reader.splitter, reader.parser)
    end

    # :nodoc:
    def initialize(@format : String, @obda_format : String, @entry_class : Bio::DB.class, @primary : String,
                   @secondary : Array(Namespace), @splitter : Proc(FlatFile::Splitter),
                   @parser : Proc(FlatFile::RawEntry, Bool, Bio::DB))
      ([@primary] + @secondary.map(&.name)).each { |name| Scheme.check_namespace(name) }
      if @secondary.map(&.name).push(@primary).uniq.size != @secondary.size + 1
        raise ArgumentError.new("Namespace names must be distinct")
      end
    end

    # Makes *scheme* available to `Bio::FlatFileIndex` under its format and
    # OBDA names, replacing one registered under the same format name.
    def self.register(scheme : Scheme) : Nil
      @@registered[scheme.format] = scheme
    end

    # The registered format names.
    def self.names : Array(String)
      @@registered.keys
    end

    # The scheme for a format name, OBDA name (bare or as an
    # `URN:LSID:open-bio.org:` URN, in any case), or entry class.
    #
    # Raises `ArgumentError` if none is registered.
    def self.for(format : String | Bio::DB.class) : Scheme
      found = case format
              in String
                name = format.downcase.lchop("urn:lsid:open-bio.org:")
                @@registered.values.find { |scheme| scheme.format.downcase == name || scheme.obda_format == name }
              in Bio::DB.class
                @@registered.values.find { |scheme| scheme.entry_class == format }
              end
      found || raise ArgumentError.new("No flat-file index scheme for #{format} (known: #{names.join(", ")})")
    end

    # :nodoc:
    def self.check_namespace(name : String) : Nil
      if name.empty? || !name.each_char.all? { |char| char.ascii_alphanumeric? || char.in?('_', '-') }
        raise ArgumentError.new("Invalid namespace name #{name.inspect}")
      end
    end

    # The secondary namespace called *name*. Raises `ArgumentError` if there
    # is none.
    def namespace(name : String) : Namespace
      @secondary.find(&.name.==(name)) ||
        raise ArgumentError.new("#{@format} has no namespace #{name.inspect} (known: #{@secondary.join(", ", &.name)})")
    end

    # The primary ID of *entry*.
    def primary_key(entry : Bio::DB) : String?
      entry.entry_id
    end

    # Reads *io* from position 0 and yields each entry with its offset and
    # length; *path* is for errors. See `Bio::FlatFileIndex.scan`.
    def scan(io : IO, path : String?, lenient : Bool, & : Bio::DB, Int64, Int64 ->) : Nil
      check_seekable(io, path)
      io.pos = 0
      parser = @parser
      reader = FlatFile::Reader(Bio::DB).new(io, @splitter.call, lenient: lenient, gzip: false, path: path) do |raw, mode|
        parser.call(raw, mode)
      end
      reader.each do |entry|
        start = reader.entry_start_pos || raise "BUG: entry without a position"
        stop = reader.entry_ended_pos || raise "BUG: entry without a position"
        yield entry, start, stop - start
      end
    end

    private def check_seekable(io : IO, path : String?) : Nil
      case io
      when IO::FileDescriptor
        type = io.info.type
        raise UnseekableSourceError.new("Cannot index a #{type.to_s.underscore.tr("_", " ")}; " \
                                        "index needs a regular file", path) unless type.file?
      when IO::Memory
      else
        raise UnseekableSourceError.new("Cannot index a #{io.class}; index needs a regular file or IO::Memory", path)
      end
      io.pos = 0
      magic = Bytes.new(FlatFile::GZIP_MAGIC.size)
      count = io.read(magic)
      io.pos = 0
      if magic[0, count] == FlatFile::GZIP_MAGIC
        raise UnseekableSourceError.new("Cannot index gzip-compressed input; decompress it first", path)
      end
    end
  end

  # A namespace of the IDs *keys* gives each entry, which must be a *klass*.
  private def self.namespace(name : String, klass : T.class, keys : T -> Enumerable(String?)) : Scheme::Namespace forall T
    Scheme::Namespace.new(name, ->(entry : Bio::DB) { keys.call(entry.as(T)).to_a.compact })
  end

  Scheme.register Scheme.new(Fasta::FORMAT_NAME, "fasta", FastaFormat, "ID",
    [namespace("ACC", FastaFormat, ->(entry : FastaFormat) { entry.accessions })])
  Scheme.register Scheme.new(Fastq::FORMAT_NAME, "fastq", Fastq, "ID")
  Scheme.register Scheme.new(GenBank::FORMAT_NAME, "genbank", GenBank, "LOCUS", [
    namespace("ACCESSION", GenBank, ->(entry : GenBank) { entry.accessions }),
    namespace("VERSION", GenBank, ->(entry : GenBank) { [entry.acc_version] }),
  ])
  Scheme.register Scheme.new(GenPept::FORMAT_NAME, "genpept", GenPept, "LOCUS", [
    namespace("ACCESSION", GenPept, ->(entry : GenPept) { entry.accessions }),
    namespace("VERSION", GenPept, ->(entry : GenPept) { [entry.acc_version] }),
  ])
  Scheme.register Scheme.new(EMBL::FORMAT_NAME, "embl", EMBL, "ID", [
    namespace("AC", EMBL, ->(entry : EMBL) { entry.accessions }),
    namespace("SV", EMBL, ->(entry : EMBL) { [entry.sv] }),
  ])
  Scheme.register Scheme.new(UniProtKB::FORMAT_NAME, "swiss", UniProtKB, "ID",
    [namespace("AC", UniProtKB, ->(entry : UniProtKB) { entry.accessions })])
end
