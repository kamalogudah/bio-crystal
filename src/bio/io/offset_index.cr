require "./bgzf"
require "./flat_file_index"

module Bio
  # An in-memory index of one flat file: maps each entry's primary ID to
  # where the entry starts, so `#fetch` reads one entry without scanning the
  # file. Plain files are indexed by byte offset, BGZF files by `BGZF::VirtualOffset`.
  #
  # ```
  # index = Bio::OffsetIndex.build("reads.fa.gz", format: Bio::FastaFormat) # BGZF, found by its header
  # index.size                                                              # => 20_000
  # index["read_17"].seq                                                    # reads one block, not the file
  # index.locate("read_17").try(&.offset)                                   # => packed virtual offset
  # ```
  #
  # The formats are those `Bio::FlatFileIndex::Scheme` knows (FASTA, FASTQ,
  # GenBank, EMBL, UniProtKB, and any registered). Unlike `FlatFileIndex`,
  # nothing is written to disk and secondary IDs are not kept; rebuild it
  # when the file changes. This is the structure for a single process that
  # wants random access; use `FlatFileIndex` for a shared, persistent one.
  #
  # ## Stale sources
  #
  # The file's size and modification time are recorded while building. A
  # fetch from a file that changed since raises
  # `FlatFileIndex::StaleSourceError`, and so does a stored position whose
  # bytes no longer parse to one entry with the requested ID (a file edited
  # in place in a way that kept its size and time).
  #
  # ## Storage
  #
  # Entries live in a `Store`, `MemoryStore` unless given. A persistent
  # store, such as an SQLite table, belongs in a separate shard that
  # implements `Store`, so this one has no runtime dependency; that shard is
  # not written yet.
  class OffsetIndex
    # Where one entry is. *offset* is a byte offset in a plain file, or a
    # packed `BGZF::VirtualOffset` in a BGZF file; *length* is the entry's
    # size in uncompressed bytes.
    record Entry, key : String, offset : UInt64, length : Int64

    # Holds the entries of an index. Implement it to keep them elsewhere.
    abstract class Store
      # Adds *entry*; entries with one key keep insertion order.
      abstract def add(entry : Entry) : Nil
      # The entries for *key*, in the order added.
      abstract def get(key : String) : Array(Entry)
      # The number of entries.
      abstract def size : Int32
      # Yields every entry, in the order added.
      abstract def each(& : Entry ->) : Nil
    end

    # The default `Store`, a `Hash` in memory.
    class MemoryStore < Store
      @by_key = {} of String => Array(Entry)
      @order = [] of Entry

      def add(entry : Entry) : Nil
        (@by_key[entry.key] ||= [] of Entry) << entry
        @order << entry
      end

      def get(key : String) : Array(Entry)
        @by_key[key]? || [] of Entry
      end

      def size : Int32
        @order.size
      end

      def each(& : Entry ->) : Nil
        @order.each { |entry| yield entry }
      end
    end

    # The source file, as an absolute path.
    getter path : String
    # Whether the source is BGZF.
    getter? bgzf : Bool
    # The source's size and modification time when it was indexed.
    getter source_size : Int64
    getter source_mtime : String

    # Returns the number of entries.
    delegate size, to: @store

    protected def initialize(@path : String, @bgzf : Bool, @scheme : FlatFileIndex::Scheme, @store : Store,
                             @source_size : Int64, @source_mtime : String, @lenient : Bool)
    end

    # Reads the whole of *path* once and indexes its entries by primary ID.
    #
    # *format* is a format name or entry class `FlatFileIndex::Scheme` knows;
    # `nil` detects it from the content. BGZF is recognized by its header;
    # plain gzip is refused (`FlatFileIndex::UnseekableSourceError`) because
    # its bytes cannot be seeked to. *duplicates* is as for `FlatFileIndex`.
    #
    # Raises `FlatFileIndex::Error` for an entry without a usable ID or a
    # source that changes while it is read, and `Bio::ParseError` for
    # malformed content (or, with *lenient*, logs and skips it).
    def self.build(path : Path | String, format : String | Bio::DB.class | Nil = nil, *,
                   duplicates : FlatFileIndex::Duplicates = FlatFileIndex::Duplicates::Raise,
                   lenient : Bool = false, store : Store = MemoryStore.new) : self
      path = File.expand_path(path.to_s)
      info = File.info?(path) || raise FlatFileIndex::Error.new("No such source file: #{path}")
      unless info.file?
        raise FlatFileIndex::UnseekableSourceError.new("Cannot index a #{info.type.to_s.underscore.tr("_", " ")}; " \
                                                       "index needs a regular file", path)
      end
      head = File.open(path, "rb") do |file|
        buffer = Bytes.new(512)
        buffer[0, file.read(buffer)].dup
      end
      bgzf = BGZF.bgzf?(head)
      if !bgzf && head.size >= 2 && head[0] == 0x1f && head[1] == 0x8b
        raise FlatFileIndex::UnseekableSourceError.new(
          "Cannot index plain gzip; compress it with bgzip so blocks can be seeked", path)
      end
      scheme = if format
                 FlatFileIndex::Scheme.for(format)
               else
                 detected = bgzf ? File.open(path, "rb") { |file| detect_bgzf(file) } : FlatFile.detect(path, gzip: false)
                 FlatFileIndex::Scheme.for(detected)
               end

      index = new(path, bgzf, scheme, store, info.size, mtime(info), lenient)
      index.scan(duplicates)
      after = File.info(path)
      unless after.size == info.size && mtime(after) == mtime(info)
        raise FlatFileIndex::StaleSourceError.new("Source changed while it was being indexed", path)
      end
      index
    end

    private def self.detect_bgzf(file : IO) : String
      BGZF::Reader.open(file) do |reader|
        head = Bytes.new(8192)
        FlatFile.detect(IO::Memory.new(head[0, reader.read(head)]), gzip: false)
      end
    end

    protected def self.mtime(info : File::Info) : String
      time = info.modification_time
      "#{time.to_unix}.#{time.nanosecond.to_s.rjust(9, '0')}"
    end

    # The first entry for *key*, or `nil`. Reads only that entry.
    def []?(key : String) : Bio::DB?
      locate(key).try { |entry| read(entry) }
    end

    # The first entry for *key*. Raises `KeyError` if there is none.
    def [](key : String) : Bio::DB
      self[key]? || raise KeyError.new("Missing OffsetIndex key: #{key.inspect}")
    end

    # Every entry for *key*, in file order (several under `Duplicates::All`).
    def fetch_all(key : String) : Array(Bio::DB)
      @store.get(key).map { |entry| read(entry) }
    end

    # The first entry's raw text for *key*, or `nil`.
    def raw?(key : String) : String?
      locate(key).try { |entry| String.new(read_bytes(entry)) }
    end

    # The location of the first entry for *key*, without reading the file.
    def locate(key : String) : Entry?
      @store.get(key).first?
    end

    def includes?(key : String) : Bool
      !@store.get(key).empty?
    end

    # Yields every key's entry location, in file order.
    def each_location(& : Entry ->) : Nil
      @store.each { |entry| yield entry }
    end

    # The primary IDs, in file order, each once.
    def keys : Array(String)
      seen = Set(String).new
      list = [] of String
      @store.each { |entry| list << entry.key if seen.add?(entry.key) }
      list
    end

    # Returns `true` if the source's size or modification time differs from
    # when it was indexed, or it is gone.
    def stale? : Bool
      info = File.info?(@path)
      info.nil? || !info.file? || info.size != @source_size || OffsetIndex.mtime(info) != @source_mtime
    end

    # Reads and parses the entry at *entry*. Raises
    # `FlatFileIndex::StaleSourceError` if the source changed or the bytes no
    # longer hold one entry with that key.
    def read(entry : Entry) : Bio::DB
      bytes = read_bytes(entry)
      parsed = [] of Bio::DB
      begin
        reader = FlatFile::Reader(Bio::DB).new(IO::Memory.new(bytes), @scheme.splitter.call, lenient: false,
          gzip: false, path: @path, &@scheme.parser)
        reader.each { |record| parsed << record }
      rescue Bio::ParseError
        raise FlatFileIndex::StaleSourceError.new("Entry #{entry.key.inspect} at #{entry.offset} no longer parses", @path)
      end
      unless parsed.size == 1 && @scheme.primary_key(parsed.first) == entry.key
        raise FlatFileIndex::StaleSourceError.new("Entry at #{entry.offset} is not #{entry.key.inspect} any more", @path)
      end
      parsed.first
    end

    protected def scan(duplicates : FlatFileIndex::Duplicates) : Nil
      File.open(@path, "rb") do |file|
        if @bgzf
          BGZF::Reader.open(file, record_blocks: true) do |bgzf|
            each_entry(bgzf, duplicates, bgzf: bgzf)
          end
        else
          each_entry(file, duplicates)
        end
      end
    end

    private def each_entry(io : IO, duplicates : FlatFileIndex::Duplicates, bgzf : BGZF::Reader? = nil) : Nil
      reader = FlatFile::Reader(Bio::DB).new(io, @scheme.splitter.call, lenient: @lenient, gzip: false,
        path: @path, &@scheme.parser)
      seen = {} of String => Entry
      reader.each do |record|
        start = reader.entry_start_pos || raise "BUG: entry without a position"
        stop = reader.entry_ended_pos || raise "BUG: entry without a position"
        key = @scheme.primary_key(record)
        unless key && !key.empty? && !key.matches?(/\s/)
          raise FlatFileIndex::Error.new("Entry at byte #{start} of #{@path} has no usable " \
                                         "#{@scheme.primary} ID (#{key.inspect})")
        end
        offset = bgzf ? virtual_offset(bgzf, start).to_u64 : start.to_u64
        entry = Entry.new(key, offset, stop - start)
        if (first = seen[key]?)
          case duplicates
          in .raise?
            raise FlatFileIndex::DuplicateKeyError.new(key, [first, entry].map { |item|
              FlatFileIndex::Location.new(item.key, @path, 0, item.offset.to_i64!, item.length)
            })
          in .first?
            FlatFileIndex::Log.warn { "Dropped duplicate #{key.inspect} at #{start} of #{@path}" }
            next
          in .all?
          end
        end
        seen[key] ||= entry
        @store.add(entry)
      end
    end

    # The virtual offset of decompressed byte *position*, from the blocks
    # the reader has recorded. The block holding it has been read by the
    # time the splitter yields an entry that starts in it.
    private def virtual_offset(reader : BGZF::Reader, position : Int64) : BGZF::VirtualOffset
      blocks = reader.blocks
      low = 0
      high = blocks.size - 1
      found = nil
      while low <= high
        mid = (low + high) // 2
        block = blocks[mid]
        if position < block.data_start
          high = mid - 1
        elsif position >= block.data_start + block.data_size
          low = mid + 1
        else
          found = block
          break
        end
      end
      block = found || raise "BUG: position #{position} is in no recorded BGZF block"
      BGZF::VirtualOffset.new(block.offset, (position - block.data_start).to_u16)
    end

    private def read_bytes(entry : Entry) : Bytes
      if stale?
        raise FlatFileIndex::StaleSourceError.new("Indexed source changed or disappeared", @path)
      end
      bytes = Bytes.new(entry.length.to_i32)
      begin
        File.open(@path, "rb") do |file|
          if @bgzf
            BGZF::Reader.open(file) do |reader|
              reader.seek(BGZF::VirtualOffset.from_u64(entry.offset))
              reader.read_fully(bytes)
            end
          else
            file.pos = entry.offset.to_i64
            file.read_fully(bytes)
          end
        end
      rescue IO::EOFError | Bio::ParseError
        raise FlatFileIndex::StaleSourceError.new("Entry #{entry.key.inspect} lies beyond the source", @path)
      end
      bytes
    end
  end
end
