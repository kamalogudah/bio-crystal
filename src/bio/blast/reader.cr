require "../errors"
require "../format_detector"
require "../io/flat_file"
require "./report"

module Bio::Blast
  # Base class of the report readers. A reader streams one `Report` per query
  # and holds only the report being built, so memory stays bounded by the
  # largest single report however many queries the input has.
  #
  # Readers take an `IO` (decompressing gzip, recognised by its magic bytes)
  # or, with `.open`, a path. `#close` closes what the reader opened, and the
  # caller's `IO` only with `sync_close: true`.
  abstract class Reader
    include Iterator(Report)

    # Returns `true` once `#close` has been called.
    getter? closed : Bool = false

    @input : FlatFile::Buffer
    @closer : IO?

    # :nodoc:
    def initialize(@input : FlatFile::Buffer, @closer : IO?)
    end

    # The layout this reader parses.
    abstract def format : Format

    # Stops reading and closes what the reader owns: a decompressing wrapper
    # it created, and the original `IO` with *sync_close*.
    def close : Nil
      return if @closed
      @closed = true
      @closer.try(&.close)
    end

    # Opens *io* for `Reader` subclasses: returns the line buffer and what
    # `#close` closes.
    protected def self.buffer(io : IO, gzip : Bool?, sync_close : Bool) : {FlatFile::Buffer, IO?}
      input = FlatFile.uncompressed(io, gzip: gzip, sync_close: sync_close)
      {FlatFile::Buffer.new(input), sync_close || !input.same?(io) ? input : nil}
    end
  end

  # :nodoc:
  alias ReaderFactory = FlatFile::Buffer, IO?, Int64? -> Reader

  @@factories = {} of Format => ReaderFactory

  # :nodoc:
  #
  # Makes `Bio::Blast.reader` able to build readers for *format*. Each reader
  # registers itself when its file is required.
  def self.register_reader(format : Format, &factory : ReaderFactory) : Nil
    @@factories[format] = factory
  end

  # Returns the layout of a BLAST report from its first bytes, or `nil`:
  #
  # * `Format::XML`: an XML declaration or `<BlastOutput>`, with
  #   `<BlastOutput` in *head* (BLAST XML2, `-outfmt 16`, does not match);
  # * `Format::WUBlast`: a program line whose version names WashU, as
  #   `BLASTP 2.0MP-WashU [04-May-2006]`;
  # * `Format::Text`: a first line naming the program and version, as
  #   `BLASTN 2.16.0+` or `BLASTP 2.2.10 [Oct-19-2004]`;
  # * `Format::Tabular`: a `# BLASTN 2.16.0+` comment, a first line with a
  #   tab, or nothing but whitespace, since `-outfmt 6` writes nothing when
  #   no query has a hit.
  def self.detect(head : Bytes) : Format?
    text = String.new(head)
    start = text.each_char.index { |char| !char.whitespace? }
    return Format::Tabular unless start
    text = text[start..]
    if text.starts_with?("<?xml") || text.starts_with?("<BlastOutput")
      return text.includes?("<BlastOutput") ? Format::XML : nil
    end
    line = text.each_line.first
    if PROGRAM_LINE.matches?(line)
      return line.includes?("WashU") ? Format::WUBlast : Format::Text
    end
    return Format::Tabular if line.starts_with?('#') && PROGRAM_LINE.matches?(line.lchop('#').lstrip)
    return Format::Tabular if line.includes?('\t')
    nil
  end

  # :nodoc:
  #
  # A program and version line: the upper-case program name, a space, and a
  # version starting with a digit.
  PROGRAM_LINE = /\A(?:[A-Z]+-)?[A-Z]*BLAST[A-Z]*\s+\d/

  # Returns a reader for *io* in *format*, or in the layout `.detect` finds.
  #
  # Raises `Bio::FormatDetectionError` if detection fails, and
  # `ArgumentError` for `Format::XML` unless `bio-crystal/bio/blast/xml` is
  # required (it links libxml2, so it is not part of `bio-crystal`).
  # *max_line_size* caps one line of a text or tabular report.
  def self.reader(io : IO, *, format : Format? = nil, gzip : Bool? = nil, sync_close : Bool = false,
                  max_line_size : Int? = nil) : Reader
    if max_line_size && max_line_size <= 0
      raise ArgumentError.new("max_line_size must be positive")
    end
    buffer, closer = Reader.buffer(io, gzip, sync_close)
    format ||= detect(buffer.peek(FormatDetector::HEAD_SIZE)) ||
               raise FormatDetectionError.new("Unknown BLAST report format (checked BLAST text, WU-BLAST text, BLAST tabular, BLAST XML)")
    factory = @@factories[format]? ||
              raise ArgumentError.new("No reader for #{format.error_name}; require \"bio-crystal/bio/blast/#{format.to_s.downcase}\"")
    factory.call(buffer, closer, max_line_size.try(&.to_i64))
  end

  # Opens the file at *path* (decompressing gzip), yields a reader for it
  # (see `.reader`), and closes the file when the block returns.
  def self.open(path : Path | String, *, format : Format? = nil, gzip : Bool? = nil,
                max_line_size : Int? = nil, & : Reader -> T) : T forall T
    File.open(path, "rb") do |file|
      reader = self.reader(file, format: format, gzip: gzip, max_line_size: max_line_size)
      begin
        yield reader
      ensure
        reader.close
      end
    end
  end

  # Parses every report in *input*, a report's text or an `IO` (see
  # `.reader`). BioRuby's `Bio::Blast.reports`.
  #
  # ```
  # Bio::Blast.reports(File.read("hits.tsv")).map(&.query_id) # => ["q1", "q2"]
  # ```
  def self.reports(input : String | IO, *, format : Format? = nil) : Array(Report)
    io = input.is_a?(String) ? IO::Memory.new(input) : input
    reader(io, format: format).to_a
  end

  # :nodoc:
  #
  # Reads lines from a `FlatFile::Buffer` for the line-based readers, with
  # one line of lookahead and the position of the line last returned.
  class Lines
    # Position of the line last returned by `#gets`: 1-based line number and
    # 0-based byte offset.
    getter line_number : Int64 = 0
    getter byte_offset : Int64 = 0

    @pending : {String, Int64, Int64}? = nil
    @scratch = IO::Memory.new

    def initialize(@input : FlatFile::Buffer, @max_line_size : Int64?, @format : Format)
    end

    # The next line without its line ending, or `nil` at the end.
    def gets : String?
      line, @line_number, @byte_offset = @pending || read || return
      @pending = nil
      line
    end

    # The next line, which the next `#gets` returns too, or `nil` at the end.
    def peek : String?
      (@pending ||= read).try(&.[0])
    end

    # A `ParseError` at the line last returned.
    def error(message : String, entry_id : String? = nil) : ParseError
      ParseError.new(message, format: @format.error_name, line_number: @line_number,
        byte_offset: @byte_offset, entry_id: entry_id)
    end

    private def read : {String, Int64, Int64}?
      number = @input.line_number
      offset = @input.byte_offset
      @scratch.clear
      begin
        return unless @input.read_line(@scratch, @max_line_size)
      rescue ex : FlatFile::Buffer::LimitError
        raise ParseError.new("Line longer than #{ex.limit} bytes", format: @format.error_name,
          line_number: number, byte_offset: offset)
      end
      line = String.new(@scratch.to_slice)
      line = line.chomp
      {line, number, offset}
    end
  end

  # :nodoc:
  #
  # Number parsing shared by the readers. Each returns `nil` for text that is
  # not a number of that kind.
  module Numbers
    # An integer, allowing thousands separators (`1,030`).
    def self.int64?(text : String) : Int64?
      text = text.strip
      text = text.delete(',') if text.matches?(/\A\d{1,3}(?:,\d{3})+\z/)
      text.to_i64?
    end

    def self.int32?(text : String) : Int32?
      int64?(text).try { |value| value.to_i32 if Int32::MIN <= value <= Int32::MAX }
    end

    # A float. BLAST text reports print small E-values without the leading
    # `1` (`e-110`).
    def self.float?(text : String) : Float64?
      text = text.strip
      text = "1#{text}" if text.starts_with?('e') || text.starts_with?('E')
      return unless text.matches?(/\A[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?\z/)
      text.to_f64?
    end
  end
end
