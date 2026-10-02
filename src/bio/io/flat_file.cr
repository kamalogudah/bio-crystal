require "compress/gzip"
require "log"
require "../db"
require "../errors"
require "../format_detector"

module Bio
  # Streaming entry-by-entry reading of flat files of any registered format.
  #
  # Open a known format by its entry class, or let `.auto` detect it:
  #
  # ```
  # Bio::FlatFile.open(Bio::FastaFormat, "seqs.fa.gz") do |file|
  #   file.each { |entry| puts entry.entry_id }
  # end
  #
  # Bio::FlatFile.foreach("unknown.txt") do |entry| # detected; a Bio::DB
  #   puts entry.to_biosequence.size
  # end
  # ```
  #
  # Input can be any `IO`: a `File`, `STDIN`, a pipe, a socket, or an HTTP
  # response body (`HTTP::Client.get(url) { |r| Bio::FlatFile.auto(r.body_io) }`).
  # Nothing seeks or reads ahead more than one `Buffer`, and only the entry
  # being parsed is held, so memory stays bounded by the largest entry. Gzip
  # input is recognised by its magic bytes and decompressed as it is read.
  #
  # ## Entry classes
  #
  # A format is read by a `Bio::DB` subclass that defines two class methods:
  #
  # * `flat_file_splitter : Bio::FlatFile::Splitter`, a new splitter that cuts
  #   the input into raw entries (`Bio::FlatFile::Delimited` for most text
  #   formats);
  # * `from_flat_file(entry : Bio::FlatFile::RawEntry, *, lenient : Bool)`,
  #   which parses one raw entry, copying what it keeps, and raises
  #   `Bio::ParseError` with positions in the whole input (the entry's
  #   `line_number` and `byte_offset` say where it starts).
  #
  # `.open(Klass, ...)` reads that class without detection. Registering it with
  # `AutoDetect.register` under the name its `Bio::FormatDetector` matcher uses
  # makes `.auto` find it.
  #
  # ## Errors
  #
  # Malformed entries raise `Bio::ParseError`; with `lenient: true` the
  # splitter and parser log and recover as they document. Detection raises
  # `Bio::FormatDetectionError` for unknown or ambiguous input and never
  # guesses; pass the class explicitly to read such input. I/O and
  # decompression errors propagate unchanged.
  module FlatFile
    # Destination of lenient-mode warnings from splitters.
    Log = ::Log.for("bio.flat_file")

    # The first two bytes of every gzip member.
    GZIP_MAGIC = Bytes[0x1f, 0x8b]

    # Returns an `IO` that reads *io* decompressed if it is gzip, or *io*
    # itself otherwise.
    #
    # With `gzip: nil` (the default) the first two bytes decide: gzip starts
    # with `GZIP_MAGIC`. They are peeked when *io* can peek and otherwise read
    # and replayed, so nothing is lost on a pipe. `gzip: true` always
    # decompresses (raising `Compress::Gzip::Error` on other input, or
    # `IO::EOFError` if it is shorter than a gzip header) and
    # `gzip: false` never does. A returned wrapper closes *io* when closed only
    # with *sync_close*.
    def self.uncompressed(io : IO, *, gzip : Bool? = nil, sync_close : Bool = false) : IO
      if gzip.nil?
        head = io.peek
        if head && (head.size >= GZIP_MAGIC.size || head.empty?)
          gzip = head[0, Math.min(head.size, GZIP_MAGIC.size)] == GZIP_MAGIC
        else
          prefix = Bytes.new(GZIP_MAGIC.size)
          count = 0
          while count < prefix.size && (read = io.read(prefix[count..])) > 0
            count += read
          end
          gzip = prefix[0, count] == GZIP_MAGIC
          io = Replay.new(prefix[0, count], io, sync_close: sync_close)
        end
      end
      gzip ? Compress::Gzip::Reader.new(io, sync_close: sync_close) : io
    end

    # :nodoc:
    #
    # Reads *prefix*, then *io*: puts back bytes read to check for gzip.
    class Replay < IO
      getter? sync_close : Bool

      def initialize(@prefix : Bytes, @io : IO, *, @sync_close : Bool = false)
      end

      def read(slice : Bytes) : Int32
        check_open
        return 0 if slice.empty?
        if @prefix.empty?
          @io.read(slice)
        else
          count = Math.min(slice.size, @prefix.size)
          slice.copy_from(@prefix.to_unsafe, count)
          @prefix += count
          count
        end
      end

      def write(slice : Bytes) : NoReturn
        raise IO::Error.new("Can't write to a FlatFile input")
      end

      def close : Nil
        return if closed?
        @closed = true
        @io.close if @sync_close
      end

      def closed? : Bool
        @closed
      end

      @closed = false
    end

    # Opens the file at *path* and returns a reader of *klass* entries. The
    # caller must `close` it; prefer the block form.
    #
    # Gzip files are decompressed whatever their name; see `.uncompressed`
    # for *gzip*.
    def self.open(klass : T.class, path : Path | String, *, lenient : Bool = false,
                  gzip : Bool? = nil) : Reader(T) forall T
      file = File.open(path, "rb")
      begin
        open(klass, file, lenient: lenient, gzip: gzip, sync_close: true, path: path.to_s)
      rescue error
        file.close
        raise error
      end
    end

    # Opens the file at *path*, yields a reader of *klass* entries, and closes
    # the file when the block returns.
    def self.open(klass : T.class, path : Path | String, *, lenient : Bool = false,
                  gzip : Bool? = nil, & : Reader(T) -> U) : U forall T, U
      reader = open(klass, path, lenient: lenient, gzip: gzip)
      begin
        yield reader
      ensure
        reader.close
      end
    end

    # Returns a reader of *klass* entries from *io*. Closing the reader closes
    # *io* only with *sync_close*.
    def self.open(klass : T.class, io : IO, *, lenient : Bool = false, gzip : Bool? = nil,
                  sync_close : Bool = false, path : String? = nil) : Reader(T) forall T
      Reader(T).new(io, klass.flat_file_splitter, lenient: lenient, gzip: gzip, sync_close: sync_close,
        path: path) { |raw, lenient_mode| klass.from_flat_file(raw, lenient: lenient_mode) }
    end

    # Yields a reader of *klass* entries from *io*. Leaves *io* open unless
    # *sync_close*.
    def self.open(klass : T.class, io : IO, *, lenient : Bool = false, gzip : Bool? = nil,
                  sync_close : Bool = false, & : Reader(T) -> U) : U forall T, U
      reader = open(klass, io, lenient: lenient, gzip: gzip, sync_close: sync_close)
      begin
        yield reader
      ensure
        reader.close
      end
    end

    # Opens the file at *path*, detects its format with *autodetect*, and
    # returns a reader of its entries as `Bio::DB`. The caller must `close` it.
    #
    # Raises `Bio::FormatDetectionError` if the format is unknown, ambiguous,
    # or has no registered entry class (see `AutoDetect`).
    def self.auto(path : Path | String, *, lenient : Bool = false, gzip : Bool? = nil,
                  autodetect : AutoDetect = AutoDetect.default) : Reader(Bio::DB)
      file = File.open(path, "rb")
      begin
        auto(file, lenient: lenient, gzip: gzip, sync_close: true, autodetect: autodetect, path: path.to_s)
      rescue error
        file.close
        raise error
      end
    end

    # Opens the file at *path*, detects its format, yields a reader of its
    # entries, and closes the file when the block returns.
    def self.auto(path : Path | String, *, lenient : Bool = false, gzip : Bool? = nil,
                  autodetect : AutoDetect = AutoDetect.default, & : Reader(Bio::DB) -> U) : U forall U
      reader = auto(path, lenient: lenient, gzip: gzip, autodetect: autodetect)
      begin
        yield reader
      ensure
        reader.close
      end
    end

    # Detects the format of *io* from its first `Bio::FormatDetector::HEAD_SIZE`
    # (decompressed) bytes and returns a reader of its entries. The bytes read
    # for detection are buffered and read again as entries, so *io* need not
    # be able to peek or seek.
    def self.auto(io : IO, *, lenient : Bool = false, gzip : Bool? = nil, sync_close : Bool = false,
                  autodetect : AutoDetect = AutoDetect.default, path : String? = nil) : Reader(Bio::DB)
      input = uncompressed(io, gzip: gzip, sync_close: sync_close)
      closer = sync_close || !input.same?(io) ? input : nil
      begin
        buffer = Buffer.new(input)
        format = autodetect.detect(buffer.peek(FormatDetector::HEAD_SIZE))
      rescue error
        closer.try(&.close)
        raise error
      end
      parser = format.parser
      Reader(Bio::DB).new(buffer, format.splitter.call, closer: closer, lenient: lenient, path: path) do |raw, lenient_mode|
        parser.call(raw, lenient_mode)
      end
    end

    # Detects the format of *io*, yields a reader of its entries, and closes
    # what the reader owns when the block returns.
    def self.auto(io : IO, *, lenient : Bool = false, gzip : Bool? = nil, sync_close : Bool = false,
                  autodetect : AutoDetect = AutoDetect.default, & : Reader(Bio::DB) -> U) : U forall U
      reader = auto(io, lenient: lenient, gzip: gzip, sync_close: sync_close, autodetect: autodetect)
      begin
        yield reader
      ensure
        reader.close
      end
    end

    # Yields each *klass* entry of the file at *path*, then closes it.
    def self.foreach(klass : T.class, path : Path | String, *, lenient : Bool = false,
                     gzip : Bool? = nil, & : T ->) : Nil forall T
      open(klass, path, lenient: lenient, gzip: gzip, &.each { |entry| yield entry })
    end

    # Detects the format of the file at *path*, yields each entry, then
    # closes it.
    def self.foreach(path : Path | String, *, lenient : Bool = false, gzip : Bool? = nil,
                     autodetect : AutoDetect = AutoDetect.default, & : Bio::DB ->) : Nil
      auto(path, lenient: lenient, gzip: gzip, autodetect: autodetect, &.each { |entry| yield entry })
    end

    # Detects the format of the file at *path* without reading entries.
    # Raises `Bio::FormatDetectionError` like `.auto`.
    def self.detect(path : Path | String, *, gzip : Bool? = nil,
                    autodetect : AutoDetect = AutoDetect.default) : String
      File.open(path, "rb") { |file| detect(file, gzip: gzip, autodetect: autodetect) }
    end

    # Detects the format of *io*, consuming up to
    # `Bio::FormatDetector::HEAD_SIZE` bytes. Use `.auto` to detect and read.
    def self.detect(io : IO, *, gzip : Bool? = nil, autodetect : AutoDetect = AutoDetect.default) : String
      input = uncompressed(io, gzip: gzip)
      begin
        autodetect.detect(Buffer.new(input).peek(FormatDetector::HEAD_SIZE)).name
      ensure
        input.close unless input.same?(io)
      end
    end
  end

  abstract class DB
    # Opens the file at *path* as entries of this class, yields a
    # `Bio::FlatFile::Reader`, and closes the file when the block returns. See
    # `Bio::FlatFile.open`.
    def self.open(path : Path | String, *, lenient : Bool = false, gzip : Bool? = nil, &)
      FlatFile.open(self, path, lenient: lenient, gzip: gzip) { |reader| yield reader }
    end
  end
end

require "./flat_file/buffer"
require "./flat_file/splitter"
require "./flat_file/reader"
require "./flat_file/auto_detect"
