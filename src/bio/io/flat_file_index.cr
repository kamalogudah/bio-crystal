require "./flat_file"
require "../db/fasta"
require "../db/fastq"
require "../db/genbank"
require "../db/embl"
require "../db/uniprotkb"

module Bio
  # A random-access index of flat files: fetches entries by ID without
  # reading the files from the start.
  #
  # An index is a directory in the OBDA `flat/1` layout that BioRuby, BioPerl,
  # and Biopython used: `config.dat` lists the indexed files and namespaces,
  # `key_<NS>.key` maps each primary ID to a file, byte offset, and length, and
  # `id_<NS>.index` maps each secondary ID (an accession, say) to primary IDs.
  # Both are files of fixed-width records sorted by key, searched with a binary
  # search, so a lookup reads O(log n) records and nothing is loaded up front.
  #
  # ```
  # Bio::FlatFileIndex.build("gb.idx", ["gbpri1.seq", "gbpri2.seq"], format: Bio::GenBank)
  #
  # Bio::FlatFileIndex.open("gb.idx") do |index|
  #   entry = index["SCU49845"].as(Bio::GenBank) # by LOCUS name
  #   index.fetch_all("U49845")                  # by accession or version too
  #   index.locate("SCU49845").first.offset      # where it is
  # end
  #
  # Bio::FlatFileIndex.update("gb.idx", ["gbpri3.seq"]) # re-reads only new and changed files
  # ```
  #
  # ## Formats and namespaces
  #
  # | Format | Primary namespace | Secondary namespaces |
  # | --- | --- | --- |
  # | FASTA | `ID` (`entry_id`, the first word) | `ACC` (accessions in the header) |
  # | FASTQ | `ID` (`entry_id`) | none |
  # | GenBank, GenPept | `LOCUS` (`entry_id`) | `ACCESSION`, `VERSION` |
  # | EMBL | `ID` (`entry_id`) | `AC`, `SV` |
  # | UniProtKB | `ID` (`entry_id`) | `AC` |
  #
  # `Scheme.register` adds others. Each entry must have a primary ID without
  # whitespace; secondary IDs with whitespace are skipped.
  #
  # ## Sources
  #
  # Offsets are byte positions in the file on disk, so only uncompressed
  # regular files can be indexed. Pipes, sockets, character devices, and gzip
  # files raise `UnseekableSourceError` before anything is read. Paths are
  # stored absolute.
  #
  # Each source's size and modification time are recorded. A fetch from a
  # source that has changed since raises `StaleSourceError`, and so does a
  # record whose bytes no longer split and parse to one entry with the
  # requested ID, so a stale index never returns the wrong entry. `.update`
  # re-reads changed sources.
  #
  # ## Duplicate IDs
  #
  # *duplicates* decides what happens when two entries share a primary ID
  # (see `Duplicates`); it is stored in the index and applies to updates too.
  # Secondary IDs can map to any number of entries.
  #
  # ## Compatibility
  #
  # Indexes written here can be read by other OBDA `flat/1` readers: extra
  # settings use `config.dat` keys those readers ignore. Indexes they wrote
  # can be opened here; without recorded modification times only file sizes
  # are checked. Berkeley DB indexes (`BerkeleyDB/1`) are not supported;
  # rebuild them with `.build`. An optional SQLite-backed index is planned as
  # a separate shard, keeping this one free of dependencies.
  #
  # Building holds every key in memory, and one entry at a time. Opening and
  # fetching hold neither. An index has a single writer: do not run `.build`
  # or `.update` on a directory while another process writes it.
  class FlatFileIndex
    # The `index` value of a `config.dat` this class reads and writes.
    MAGIC = "flat/1"

    # The `index` value of BioRuby's Berkeley DB indexes, which are not supported.
    MAGIC_BDB = "BerkeleyDB/1"

    # The name of the configuration file in an index directory.
    CONFIG_FILE = "config.dat"

    # Base class of index errors.
    class Error < Bio::Error
    end

    # The index directory is missing, malformed, or of an unsupported kind.
    class InvalidIndexError < Error
    end

    # A source cannot be indexed because its byte offsets cannot be seeked
    # back to: a pipe, socket, device, or compressed file.
    class UnseekableSourceError < Error
      getter path : String?

      def initialize(message : String, @path : String? = nil)
        super(@path ? "#{message}: #{@path}" : message)
      end
    end

    # A source changed, disappeared, or was truncated after it was indexed.
    class StaleSourceError < Error
      getter path : String

      def initialize(message : String, @path : String)
        super("#{message}: #{@path} (run Bio::FlatFileIndex.update or .build again)")
      end
    end

    # Two entries share a primary ID under `Duplicates::Raise`.
    class DuplicateKeyError < Error
      getter key : String
      getter locations : Array(Location)

      def initialize(@key : String, @locations : Array(Location))
        where = @locations.map { |location| "#{location.path} byte #{location.offset}" }.join(", ")
        super("Duplicate primary ID #{@key.inspect} at #{where}")
      end
    end

    # What `.build` and `.update` do with entries that share a primary ID.
    enum Duplicates
      # Raise `DuplicateKeyError` and leave the index unchanged.
      Raise
      # Keep the entry that comes first (by source order, then offset).
      First
      # Keep every entry; lookups return them in source order.
      All
    end

    # Where an entry is: its primary ID, source, and byte range in the source.
    record Location, key : String, path : String, file_id : Int32, offset : Int64, length : Int64 do
      # The offset just past the entry's last byte.
      def end_offset : Int64
        offset + length
      end
    end

    # A source file and the state it was indexed in. `mtime` is `nil` for
    # indexes written by other OBDA implementations.
    record Source, path : String, size : Int64, mtime : String?

    # The index directory.
    getter path : String

    # The `Bio::FlatFile` name of the indexed format, such as `"GenBank"`.
    getter format : String

    # The namespace of the unique entry IDs.
    getter primary_namespace : String

    # The namespaces of secondary IDs, in `config.dat` order.
    getter secondary_namespaces : Array(String)

    # The indexed files, by file ID.
    getter sources : Array(Source)

    # The duplicate policy the index was built with.
    getter duplicates : Duplicates

    # Returns `true` if fetched entries are parsed leniently.
    getter? lenient : Bool

    getter? closed : Bool = false

    @scheme : Scheme
    @primary : MappingFile? = nil
    @secondary = {} of String => MappingFile

    # Opens the index in directory *path*. The caller must `close` it; prefer
    # the block form. *lenient* is passed to the format's parser when
    # entries are fetched.
    #
    # Raises `InvalidIndexError` if *path* holds no readable `flat/1` index.
    def self.open(path : Path | String, *, lenient : Bool = false) : self
      new(path, lenient: lenient)
    end

    # Opens the index in directory *path*, yields it, and closes it.
    def self.open(path : Path | String, *, lenient : Bool = false, & : self -> U) : U forall U
      index = new(path, lenient: lenient)
      begin
        yield index
      ensure
        index.close
      end
    end

    def initialize(path : Path | String, *, @lenient : Bool = false)
      @path = path.to_s
      config = Config.read(@path)
      @scheme = config.scheme
      @format = @scheme.format
      @primary_namespace = config.primary
      @secondary_namespaces = config.secondary
      @sources = config.sources
      @duplicates = config.duplicates
    end

    # Creates (or replaces) the index in directory *path* over *sources* and
    # returns nothing; open it with `.open`.
    #
    # *format* is a `Bio::FlatFile` format name (`"GenBank"`), an entry class
    # (`Bio::GenBank`), or `nil` to detect it from the first source.
    # *namespaces* selects secondary namespaces of the format's scheme (all by
    # default). Sources are read in order, and a path given twice is indexed
    # once.
    #
    # Raises `UnseekableSourceError` for sources that are not uncompressed
    # regular files, `DuplicateKeyError` (with `Duplicates::Raise`),
    # `Bio::ParseError` for malformed entries (unless *lenient*), and `Error`
    # for entries without an ID. Nothing is written unless every source is
    # read.
    def self.build(path : Path | String, sources : Enumerable(Path | String), *,
                   format : String | Bio::DB.class | Nil = nil, namespaces : Enumerable(String)? = nil,
                   duplicates : Duplicates = Duplicates::Raise, lenient : Bool = false) : Nil
      Builder.build(path.to_s, sources.map(&.to_s).to_a, format, namespaces.try(&.to_a), duplicates, lenient)
    end

    # Brings the index in directory *path* up to date and adds *sources* it
    # does not have yet. Returns the paths that were (re-)read: new sources
    # and indexed ones whose size or modification time changed. Entries of
    # other sources are kept without reading them; an unchanged index is not
    # rewritten.
    #
    # Raises `StaleSourceError` if an indexed source no longer exists (build
    # the index again without it), and otherwise as `.build`, leaving the
    # index unchanged.
    def self.update(path : Path | String, sources : Enumerable(Path | String) = [] of String, *,
                    lenient : Bool = false) : Array(String)
      Builder.update(path.to_s, sources.map(&.to_s).to_a, lenient)
    end

    # Reads *io* as *format* entries and yields each parsed entry with its
    # byte offset in *io* (counted from position 0) and its length. This is
    # what `.build` does per source; use it for custom indexes.
    #
    # Raises `UnseekableSourceError` unless *io* is a regular `File` or an
    # `IO::Memory` holding uncompressed data, since offsets into anything else
    # cannot be read back.
    def self.scan(io : IO, format : String | Bio::DB.class, *, lenient : Bool = false,
                  & : Bio::DB, Int64, Int64 ->) : Nil
      scheme = Scheme.for(format)
      scheme.scan(io, nil, lenient) { |entry, offset, length| yield entry, offset, length }
    end

    # The locations of the entries *key* names, without reading them.
    #
    # With *namespace* `nil`, *key* is looked up as a primary ID and in every
    # secondary namespace; primary matches come first and each entry appears
    # once. Otherwise only the named namespace is searched.
    #
    # Raises `ArgumentError` for a namespace the index does not have.
    def locate(key : String, namespace : String? = nil) : Array(Location)
      check_open
      if namespace.nil?
        keys = [key]
        @secondary_namespaces.each { |name| keys.concat(secondary_keys(name, key)) }
        keys.uniq.flat_map { |primary| primary_locations(primary) }
      elsif namespace == @primary_namespace
        primary_locations(key)
      elsif @secondary_namespaces.includes?(namespace)
        secondary_keys(namespace, key).uniq.flat_map { |primary| primary_locations(primary) }
      else
        raise ArgumentError.new("Unknown namespace #{namespace.inspect} (index has #{namespaces.join(", ")})")
      end
    end

    # Every namespace, primary first.
    def namespaces : Array(String)
      [@primary_namespace] + @secondary_namespaces
    end

    # Returns `true` if *key* names an entry in any namespace.
    def includes?(key : String) : Bool
      !locate(key).empty?
    end

    # The first entry *key* names (see `#locate`), or `nil`.
    #
    # Raises `StaleSourceError` if its source changed since it was indexed.
    def []?(key : String) : Bio::DB?
      locate(key).first?.try { |location| read(location) }
    end

    # The first entry *key* names. Raises `KeyError` if there is none.
    def [](key : String) : Bio::DB
      self[key]? || raise KeyError.new("No entry #{key.inspect} in index #{@path}")
    end

    # Every entry *key* names in *namespace* (all namespaces if `nil`), in
    # the order of `#locate`.
    def fetch_all(key : String, namespace : String? = nil) : Array(Bio::DB)
      locate(key, namespace).map { |location| read(location) }
    end

    # The text of the first entry *key* names, as it is in the file, or `nil`.
    def raw?(key : String) : String?
      locate(key).first?.try { |location| raw(location) }
    end

    # The text of every entry *key* names, concatenated; empty if none. This
    # is the OBDA registry `get_by_id`, as in BioRuby.
    def get_by_id(key : String) : String
      String.build { |io| locate(key).each { |location| io << raw(location) } }
    end

    # Parses the entry at *location* after checking that its source is
    # unchanged and that its bytes hold exactly one entry with the location's
    # primary ID.
    #
    # Raises `StaleSourceError` if not, and `Bio::ParseError` if the entry is
    # malformed (unless the index is lenient). Error positions are byte
    # offsets in the source; line numbers count from the entry's first line.
    def read(location : Location) : Bio::DB
      parse(location, read_bytes(location))
    end

    # The text of the entry at *location*, checked as `#read` checks it.
    def raw(location : Location) : String
      bytes = read_bytes(location)
      parse(location, bytes)
      String.new(bytes)
    end

    # The number of primary records.
    def size : Int32
      primary_file.size
    end

    # Yields every primary record's location, in key order.
    def each_location(& : Location ->) : Nil
      check_open
      primary_file.each { |fields| yield location(fields) }
    end

    # The sources that changed since they were indexed: missing, or with a
    # different size or modification time. `.update` re-reads them.
    def stale_sources : Array(String)
      @sources.reject { |source| Builder.unchanged?(source) }.map(&.path)
    end

    # Closes the index files. Closing twice does nothing.
    def close : Nil
      return if @closed
      @closed = true
      @primary.try(&.close)
      @secondary.each_value(&.close)
    end

    private def check_open : Nil
      raise IO::Error.new("Closed flat file index") if @closed
    end

    private def primary_file : MappingFile
      @primary ||= MappingFile.open(File.join(@path, "key_#{@primary_namespace}.key"))
    end

    private def secondary_keys(namespace : String, key : String) : Array(String)
      file = @secondary[namespace] ||= MappingFile.open(File.join(@path, "id_#{namespace}.index"))
      file.search(key).compact_map(&.[1]?)
    end

    private def primary_locations(key : String) : Array(Location)
      primary_file.search(key).map { |fields| location(fields) }
    end

    private def location(fields : Array(String)) : Location
      key = fields[0]
      file_id = fields[1]?.try(&.to_i32?)
      offset = fields[2]?.try(&.to_i64?)
      length = fields[3]?.try(&.to_i64?)
      unless file_id && offset && length && (source = @sources[file_id]?) && offset >= 0 && length >= 0
        raise InvalidIndexError.new("Malformed primary record #{fields.join('\t').inspect} in #{@path}")
      end
      Location.new(key, source.path, file_id, offset, length)
    end

    private def parse(location : Location, bytes : Bytes) : Bio::DB
      entry = @scheme.parser.call(split_one(location, bytes), @lenient)
      unless @scheme.primary_key(entry) == location.key
        raise StaleSourceError.new("Entry at byte #{location.offset} is no longer #{location.key.inspect}", location.path)
      end
      entry
    end

    private def read_bytes(location : Location) : Bytes
      check_open
      source = @sources[location.file_id]
      unless Builder.unchanged?(source)
        raise StaleSourceError.new("Source changed since it was indexed", source.path)
      end
      File.open(source.path, "rb") do |file|
        if location.end_offset > file.size
          raise StaleSourceError.new("Source is shorter than the indexed entry #{location.key.inspect}", source.path)
        end
        file.pos = location.offset
        bytes = Bytes.new(location.length)
        file.read_fully(bytes)
        bytes
      end
    end

    # Splits *bytes* with the format's splitter and returns the one entry,
    # positioned at *location*, if it spans all of them.
    private def split_one(location : Location, bytes : Bytes) : FlatFile::RawEntry
      buffer = FlatFile::Buffer.new(IO::Memory.new(bytes, writable: false))
      splitter = @scheme.splitter.call
      entry = begin
        splitter.next_entry(buffer, @lenient)
      rescue error : ParseError
        raise StaleSourceError.new("Bytes at #{location.offset} are not a #{@format} entry (#{error.message})",
          location.path)
      end
      unless entry && entry.byte_offset == 0 && entry.byte_size == bytes.size && splitter.next_entry(buffer, @lenient).nil?
        raise StaleSourceError.new("Bytes at #{location.offset} are not one #{@format} entry", location.path)
      end
      FlatFile::RawEntry.new(bytes, 1_i64, location.offset, entry.format)
    end
  end
end

require "./flat_file_index/scheme"
require "./flat_file_index/mapping_file"
require "./flat_file_index/config"
require "./flat_file_index/builder"
