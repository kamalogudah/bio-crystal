require "./residues"
require "./io/offset_index"

module Bio
  # A sequence that stays in a file and is read on demand: nothing is read
  # when it is made, and a read fetches only the bytes it needs.
  #
  # The residues are in a FASTA-style layout: lines of `line_bases` residues
  # with `line_width - line_bases` terminator bytes (1 for `\n`, 2 for
  # `\r\n`), the last line possibly shorter and possibly unterminated. That is
  # the layout of a `samtools faidx` index, which `.fai` reads, and `.fasta`
  # finds it from an `OffsetIndex`.
  #
  # ```
  # chr = Bio::FileSequence.fai("genome.fa", "chr1")   # one line of the .fai, no residues read
  # chr.size                                           # => 248_956_422
  # chr[10_000, 50].to_s                               # reads one small region of the file
  # chr[10_000, 50].reverse_complement.to_s            # same read, complemented
  #
  # index = Bio::OffsetIndex.build("genome.fa", format: Bio::FastaFormat)
  # Bio::FileSequence.fasta("genome.fa", "chr1", index) # scans chr1's lines once, keeps no residues
  # ```
  #
  # ## Lazy reads, caching, and stale sources
  #
  # `#read` opens the file, reads the bytes of the requested range in one
  # piece, and closes it: no file handle is held between calls, so many
  # sequences of one file cost nothing, and a sequence can be dropped without
  # closing it. `#byte_at` reads and keeps one block of `block_size` residues
  # (the last one only), so sequential single-residue access costs one read
  # per block.
  #
  # Before every read the file's size and modification time are compared with
  # those seen when the sequence was made. A change raises
  # `Residues::StaleSourceError`; a missing or unreadable file raises
  # `Residues::UnavailableSourceError`. A read also checks that the bytes
  # between lines are the expected terminators and that no residue is a line
  # break, which catches an edit that kept the file's size and time. A file
  # edited in place with the same layout, size, and time cannot be detected.
  class FileSequence < Residues::Source
    # The residues of a block, from `start`. Immutable once made.
    private class Block
      getter start : Int64
      getter bytes : Bytes

      def initialize(@start : Int64, @bytes : Bytes)
      end
    end

    getter path : String

    # The file offset of the first residue.
    getter offset : Int64

    # The number of residues.
    getter size : Int64

    # Residues on each full line, and bytes on each full line including its
    # terminator.
    getter line_bases : Int32
    getter line_width : Int32

    getter? rna : Bool

    # Residues read and kept by `#byte_at` at a time.
    getter block_size : Int32

    @file_size : Int64
    @file_mtime : Time
    @block : Block?

    # Makes the sequence of *size* residues whose first is at byte *offset* of
    # *path*. *line_bases* residues fill each line, whose width with the
    # terminator is *line_width*; the default of 0 means the residues are on
    # one line. Raises `Residues::UnavailableSourceError` if the file cannot
    # be read, and `ArgumentError` for an impossible layout or one that
    # reaches past the end of the file.
    def initialize(path : Path | String, *, @offset : Int64, @size : Int64, line_bases : Int = 0,
                   line_width : Int = 0, @rna : Bool = false, @block_size : Int32 = 65_536)
      @path = File.expand_path(path.to_s)
      raise ArgumentError.new("offset and size must not be negative") if @offset < 0 || @size < 0
      raise ArgumentError.new("block size must be positive, not #{@block_size}") unless @block_size > 0
      if line_bases == 0 && line_width == 0
        line_bases = line_width = Math.max(Math.min(@size, Int32::MAX.to_i64), 1_i64).to_i32
        raise ArgumentError.new("a sequence on one line is limited to #{Int32::MAX} residues; give its line layout") if @size > Int32::MAX
      end
      unless line_bases > 0 && line_width >= line_bases && line_width - line_bases <= 2
        raise ArgumentError.new("Impossible line layout: #{line_bases} residues in #{line_width} bytes " \
                                "(a line ends in 1 or 2 terminator bytes, or none if it is the only line)")
      end
      @line_bases = line_bases.to_i32
      @line_width = line_width.to_i32
      info = FileSequence.stat(@path)
      @file_size = info.size
      @file_mtime = info.modification_time
      if @size > 0 && file_offset(@size - 1) >= @file_size
        raise ArgumentError.new("#{@size} residues at offset #{@offset} reach past the end of #{@path} (#{@file_size} bytes)")
      end
    end

    # The sequence called *name* in the `samtools faidx` index of the FASTA
    # file *path*, which is *index_path*, by default `"#{path}.fai"`. Reads
    # the index (one line per sequence) and no residues.
    #
    # Raises `KeyError` if *name* is not in the index, `ArgumentError` for a
    # malformed index line, and `Residues::UnavailableSourceError` if either
    # file cannot be read.
    def self.fai(path : Path | String, name : String, index_path : Path | String? = nil, *,
                 rna : Bool = false, block_size : Int32 = 65_536) : FileSequence
      index_path = index_path.try(&.to_s) || "#{path}.fai"
      lines = begin
        File.each_line(index_path) { |line| break line if line.split('\t', 2).first == name }
      rescue ex : File::Error
        raise Residues::UnavailableSourceError.new("Cannot read the FASTA index", index_path, ex)
      end
      raise KeyError.new("No sequence #{name.inspect} in #{index_path}") unless lines.is_a?(String)
      fields = lines.split('\t')
      unless fields.size >= 5 && (numbers = fields[1, 4].map(&.to_i64?)).all?
        raise ArgumentError.new("Malformed FASTA index line in #{index_path}: #{lines.inspect}")
      end
      length, offset, bases, width = numbers.map(&.not_nil!)
      new(path, offset: offset, size: length, line_bases: bases, line_width: width, rna: rna, block_size: block_size)
    end

    # The FASTA record *id* of *index*, an `OffsetIndex` of the plain file
    # *path*. Scans the record's lines once, in 64 KiB reads, to find its
    # layout and length; no residues are kept.
    #
    # Raises `KeyError` if *id* is not in the index, `ArgumentError` for a
    # BGZF file (its bytes cannot be addressed by offset) or a record whose
    # lines are not all the same width, `Residues::StaleSourceError` if the
    # file changed since it was indexed, and `Residues::UnavailableSourceError`
    # if it cannot be read.
    def self.fasta(path : Path | String, id : String, index : OffsetIndex, *, rna : Bool = false,
                   block_size : Int32 = 65_536) : FileSequence
      path = File.expand_path(path.to_s)
      raise ArgumentError.new("#{path} is not the file #{index.path} that was indexed") unless path == index.path
      raise ArgumentError.new("#{path} is BGZF; byte offsets cannot address it, so read the entry instead") if index.bgzf?
      entry = index.locate(id) || raise KeyError.new("No entry #{id.inspect} in the index of #{path}")
      raise Residues::StaleSourceError.new("The file changed since it was indexed", path) if index.stale?
      layout = begin
        File.open(path, "rb") { |file| file.read_buffering = false; scan_layout(file, entry.offset.to_i64, entry.offset.to_i64 + entry.length, path, id) }
      rescue ex : File::Error
        raise Residues::UnavailableSourceError.new("Cannot read the FASTA file", path, ex)
      end
      new(path, offset: layout[:offset], size: layout[:size], line_bases: layout[:bases], line_width: layout[:width],
        rna: rna, block_size: block_size)
    end

    # Finds the layout of the record that starts at *start* and ends before
    # *stop*: where the residues begin, how many there are, and the shape of
    # a line. Streams the record without holding it.
    private def self.scan_layout(file : File, start : Int64, stop : Int64, path : String, id : String)
      file.seek(start)
      buffer = Bytes.new(65_536)
      position = start
      header_end = -1_i64       # file offset just past the header line
      line_start = start
      last_byte = 0_u8
      lines = [] of Tuple(Int64, Int64) # sequence lines: {content bytes, line bytes}
      bases = 0_i64
      width = 0_i64
      blank_seen = false
      total = 0_i64
      finish = ->(line_end : Int64, terminated : Bool) do
        length = line_end - line_start
        if header_end < 0
          header_end = line_end
        elsif length > 0
          content = length - (terminated ? (last_byte == '\r'.ord ? 2 : 1) : 0)
          if content == 0
            blank_seen = true
          else
            raise ArgumentError.new("Record #{id.inspect} has text after a blank line (#{path})") if blank_seen
            if bases == 0
              bases = content
              width = length
            else
              raise ArgumentError.new("Record #{id.inspect} is not wrapped uniformly: a line of #{content} " \
                                      "residues follows a short line (#{path})") if total % bases != 0
              raise ArgumentError.new("Record #{id.inspect} is not wrapped uniformly: a line of #{content} " \
                                      "residues where #{bases} were expected (#{path})") if content > bases
              raise ArgumentError.new("Record #{id.inspect} mixes line terminators (#{path})") if terminated && content == bases && length != width
            end
            total += content
          end
        end
        line_start = line_end
      end
      previous = 0_u8
      while position < stop
        count = file.read(buffer[0, Math.min(buffer.size.to_i64, stop - position)])
        break if count == 0
        chunk = buffer[0, count]
        at = 0
        while (found = chunk.index('\n'.ord.to_u8, at))
          last_byte = found > 0 ? chunk[found - 1] : previous
          finish.call(position + found + 1, true)
          at = found + 1
          # A new record's header ends this one.
          if header_end >= 0 && at < chunk.size && chunk[at] == '>'.ord
            stop = position + at
            break
          end
        end
        previous = chunk[chunk.size - 1]
        position += count
      end
      finish.call(Math.min(position, stop), false) if line_start < Math.min(position, stop)
      raise ArgumentError.new("Record #{id.inspect} has no header line (#{path})") if header_end < 0
      if bases == 0
        {offset: header_end, size: 0_i64, bases: 1_i64, width: 1_i64}
      else
        {offset: header_end, size: total, bases: bases, width: Math.max(width, bases)}
      end
    end

    def read(start : Int64, dest : Bytes) : Nil
      count = dest.size
      return if count == 0
      first = file_offset(start)
      last = file_offset(start + count - 1)
      raw = Bytes.new(last - first + 1)
      read_raw(first, raw)
      terminator = @line_width - @line_bases
      target = dest.to_unsafe
      source = raw.to_unsafe
      done = 0
      position = start
      while done < count
        in_line = (position % @line_bases).to_i32
        take = Math.min(@line_bases - in_line, count - done)
        from = file_offset(position) - first
        (source + from).copy_to(target + done, take)
        # The bytes after a full line must be its terminator.
        if in_line + take == @line_bases && done + take < count
          unless valid_terminator?(raw, from + take, terminator)
            raise Residues::StaleSourceError.new("The file no longer has the line layout it was indexed with", @path)
          end
        end
        done += take
        position += take
      end
      if dest.includes?('\n'.ord.to_u8) || dest.includes?('\r'.ord.to_u8)
        raise Residues::StaleSourceError.new("The file no longer has the line layout it was indexed with", @path)
      end
    end

    protected def unsafe_byte_at(index : Int64) : UInt8
      block = @block
      unless block && block.start <= index < block.start + block.bytes.size
        start = index - index % @block_size
        bytes = Bytes.new(Math.min(@block_size.to_i64, @size - start))
        read(start, bytes)
        block = Block.new(start, bytes)
        @block = block
      end
      block.bytes.unsafe_fetch(index - block.start)
    end

    # The file offset of residue *index*.
    private def file_offset(index : Int64) : Int64
      @offset + (index // @line_bases) * @line_width + index % @line_bases
    end

    private def valid_terminator?(raw : Bytes, at : Int64, length : Int32) : Bool
      return true if length == 0
      return false unless at + length <= raw.size
      raw[at + length - 1] == '\n'.ord && (length == 1 || raw[at] == '\r'.ord)
    end

    # Reads *raw.size* bytes from file offset *from*, after checking that the
    # file is unchanged.
    private def read_raw(from : Int64, raw : Bytes) : Nil
      info = FileSequence.stat(@path)
      unless info.size == @file_size && info.modification_time == @file_mtime
        raise Residues::StaleSourceError.new("The file changed after the sequence was made " \
                                             "(was #{@file_size} bytes at #{@file_mtime.to_rfc3339}, " \
                                             "now #{info.size} bytes at #{info.modification_time.to_rfc3339})", @path)
      end
      begin
        File.open(@path, "rb") do |file|
          file.read_buffering = false # the range is read in one piece; a buffer would read 32 KiB more
          file.seek(from)
          file.read_fully(raw)
        end
      rescue ex : IO::EOFError
        raise Residues::StaleSourceError.new("The file is shorter than when the sequence was made", @path)
      rescue ex : File::Error
        raise Residues::UnavailableSourceError.new("Cannot read the sequence file", @path, ex)
      end
    end

    protected def self.stat(path : String) : File::Info
      info = File.info?(path)
      raise Residues::UnavailableSourceError.new("The sequence file does not exist or cannot be read", path) unless info
      raise Residues::UnavailableSourceError.new("The sequence source is not a regular file", path) unless info.file?
      info
    rescue ex : File::Error
      raise Residues::UnavailableSourceError.new("The sequence file cannot be read", path, ex)
    end
  end
end
