require "./errors"
require "./data/na"
require "./sequence"

module Bio
  # Read-only random access to the residues of a nucleotide sequence that need
  # not be held in memory as a `String`: packed bits (`Bio::PackedSequence`),
  # a region of a file (`Bio::FileSequence`), a remote record
  # (`Bio::RemoteSequence`), or a `String` (`Bio::Residues::Text`).
  #
  # Every residues object gives the same answers an ordinary `String` of the
  # same residues would: `#size`, `#[]` with the semantics of
  # `String#byte_slice`, and `#to_s`. Residues are single ASCII bytes and
  # positions count bytes, zero-based, as in `Bio::Sequence`.
  #
  # ```
  # chr = Bio::PackedSequence.new("ACGTNNacgtRY")
  # chr.size                          # => 12
  # chr[4, 4].to_s                    # => "NNac"
  # chr[4, 4].reverse_complement      # => a `View`; nothing is copied
  # chr[4, 4].reverse_complement.to_s # => "gtNN"
  # chr[8, 4].rna.to_s               # => "guRY"
  # ```
  #
  # ## Views
  #
  # `#[]`, `#reverse`, `#forward_complement`, `#reverse_complement`, `#rna`,
  # and `#dna` return a `View`, an immutable window onto the residues that
  # reads through to the source on demand. A view is a `struct` of a
  # reference to its source and five scalar fields: making one, and making a
  # view of a view, allocates nothing on the heap. Views of views are
  # flattened, so a view always refers directly to a source and its cost does
  # not grow with the depth of the chain. `#to_s`, `#to_bytes`, `#to_na`, and
  # `#to_sequence` copy the residues out; the result owns its memory.
  #
  # ## Lifetime and buffer ownership
  #
  # * A source is immutable once constructed. No method exposes its storage
  #   for writing: `PackedSequence#data` is a read-only `Slice`, and the
  #   buffers handed to `#each_chunk` are only valid inside the block.
  # * A view holds its source, so the source stays alive (and its memory is
  #   not freed) as long as any view of it does. A tiny view of a
  #   chromosome-scale source therefore keeps the whole source alive; copy it
  #   out with `#to_s` or `#to_na` to release the source.
  # * Views are values: they can be copied freely, shared between fibers, and
  #   used as `Hash` keys (equality and hashing are by residues, not identity).
  # * Sources backed by a file or a remote service hold no open handle and no
  #   residues beyond a few cached blocks. A read that finds the origin
  #   changed raises `StaleSourceError`; one that cannot reach it raises
  #   `UnavailableSourceError`. Views of such a source report the same errors
  #   when read; creating a view never touches the origin.
  #
  # ## Differences from `Bio::Sequence::NA`
  #
  # `NA#complement` is the reverse complement, as in BioRuby; a view has no
  # bare `complement`. Use `#forward_complement` or `#reverse_complement`.
  # Complementing twice returns the original residues, so a view keeps one
  # flag for it, as long as the sequence does not mix `t` and `u`.
  module Residues
    # Base class of the errors a residue source raises.
    class Error < Bio::Error
      # The path or URL of the origin the error is about.
      getter origin : String

      def initialize(message : String, @origin : String, cause : Exception? = nil)
        super("#{message} (#{@origin})", cause)
      end
    end

    # The origin of a lazily read source changed after the source was made, so
    # its layout or residues can no longer be trusted: the file was modified,
    # or the remote record was revised.
    class StaleSourceError < Error
    end

    # The origin of a lazily read source could not be read: the file is gone
    # or unreadable, or the remote service did not answer.
    class UnavailableSourceError < Error
    end

    # How a view rewrites the alphabet of its source.
    enum Transcription : UInt8
      # Keep `t` or `u` as the source has it.
      None
      # Show `t` as `u` (RNA).
      ToRNA
      # Show `u` as `t` (DNA).
      ToDNA
    end

    # The residue of each byte under every combination of complement flag,
    # transcription, and source alphabet. Indexed by `Residues.table_index`.
    private TABLES = begin
      tables = Array(StaticArray(UInt8, 256)).new(12)
      {false, true}.each do |complement|
        {Transcription::None, Transcription::ToRNA, Transcription::ToDNA}.each do |transcription|
          {false, true}.each do |source_rna|
            rna = case transcription
                  in .to_rna? then true
                  in .to_dna? then false
                  in .none?   then source_rna
                  end
            table = StaticArray(UInt8, 256).new(&.to_u8)
            128.times do |byte|
              char = byte.unsafe_chr
              next unless NucleicAcid.valid?(char)
              # Complement with the alphabet the view shows, then rewrite t/u.
              result = complement ? NucleicAcid.complement(char, rna).ord.to_u8 : byte.to_u8
              result = case transcription
                       in .to_rna? then result == 't'.ord ? 'u'.ord.to_u8 : (result == 'T'.ord ? 'U'.ord.to_u8 : result)
                       in .to_dna? then result == 'u'.ord ? 't'.ord.to_u8 : (result == 'U'.ord ? 'T'.ord.to_u8 : result)
                       in .none?   then result
                       end
              table[byte] = result
            end
            tables << table
          end
        end
      end
      tables
    end

    # :nodoc:
    def self.table_index(complement : Bool, transcription : Transcription, source_rna : Bool) : Int32
      (complement ? 6 : 0) + transcription.value.to_i32 * 2 + (source_rna ? 1 : 0)
    end

    # :nodoc:
    def self.table(index : Int32) : StaticArray(UInt8, 256)
      TABLES.unsafe_fetch(index)
    end

    # :nodoc:
    # Resolves `(start, count)` against *size* as `String#byte_slice` does:
    # a negative *start* counts from the end, a *count* past the end is
    # truncated. Raises `IndexError` for a *start* outside `0..size` or a
    # negative *count*.
    def self.resolve(start : Int, count : Int, size : Int64) : {Int64, Int64}
      start = start.to_i64
      start += size if start < 0
      raise IndexError.new("Index out of range: start #{start} of a sequence of #{size} residues") if start < 0 || start > size
      raise IndexError.new("Negative count: #{count}") if count < 0
      {start, Math.min(count.to_i64, size - start)}
    end

    # The number of residues.
    abstract def size : Int64

    # Returns `true` if the residues are RNA: they show `u` where DNA has `t`
    # and complement `a` to `u`.
    abstract def rna? : Bool

    # Fills *dest* with the residues from *start* on. The range
    # `start...start + dest.size` must lie inside the sequence (this is not
    # checked; use `#[]` and `#to_bytes` for checked access).
    abstract def read(start : Int64, dest : Bytes) : Nil

    # The window of the whole sequence, as a `View`.
    abstract def to_view : View

    # The residue at *index* (already checked to be in range).
    protected def unsafe_byte_at(index : Int64) : UInt8
      buffer = uninitialized UInt8[1]
      read(index, buffer.to_slice)
      buffer[0]
    end

    # :ditto:
    def length : Int64
      size
    end

    # Returns `true` if there are no residues.
    def empty? : Bool
      size == 0
    end

    # Returns the byte of the residue at *index*, which counts from the end if
    # negative. Raises `IndexError` outside the sequence.
    def byte_at(index : Int) : UInt8
      byte_at?(index) || raise IndexError.new("Index #{index} out of range for a sequence of #{size} residues")
    end

    # Like `#byte_at`, but returns `nil` outside the sequence.
    def byte_at?(index : Int) : UInt8?
      index = index.to_i64
      index += size if index < 0
      return nil unless 0 <= index < size
      unsafe_byte_at(index)
    end

    # Returns the residue at *index* as a `Char`. Raises `IndexError` outside
    # the sequence.
    def [](index : Int) : Char
      byte_at(index).unsafe_chr
    end

    # Like `#[]`, but returns `nil` outside the sequence.
    def []?(index : Int) : Char?
      byte_at?(index).try(&.unsafe_chr)
    end

    # Returns a view of *count* residues from the zero-based *start*, with
    # the semantics of `String#byte_slice`: a negative *start* counts from
    # the end and a *count* past the end is truncated. Raises `IndexError`
    # for a *start* outside the sequence.
    def [](start : Int, count : Int) : View
      to_view.window(start, count)
    end

    # Returns a view of the residues in the zero-based, half-open *range*.
    # Raises `IndexError` if the range starts outside the sequence.
    def [](range : Range) : View
      start, count = Indexable.range_to_index_and_count(range, size) || raise IndexError.new
      self[start, count]
    end

    # Returns a view of the residues in reverse order.
    def reverse : View
      to_view.flip(reversed: true, complemented: false, transcription: Transcription::None)
    end

    # Returns a view of the base-by-base complement, in place order, keeping
    # case, as `Bio::Sequence::NA#forward_complement` does.
    def forward_complement : View
      to_view.flip(reversed: false, complemented: true, transcription: Transcription::None)
    end

    # Returns a view of the other strand, read 5' to 3'.
    def reverse_complement : View
      to_view.flip(reversed: true, complemented: true, transcription: Transcription::None)
    end

    # Returns a view that shows `t` as `u`.
    def rna : View
      to_view.flip(reversed: false, complemented: false, transcription: Transcription::ToRNA)
    end

    # Returns a view that shows `u` as `t`.
    def dna : View
      to_view.flip(reversed: false, complemented: false, transcription: Transcription::ToDNA)
    end

    # Yields the residues in consecutive chunks of at most *chunk_size*
    # bytes. The `Bytes` is reused between calls and is only valid inside the
    # block: copy it to keep it.
    def each_chunk(chunk_size : Int = 65_536, & : Bytes ->) : Nil
      raise ArgumentError.new("chunk size must be positive, not #{chunk_size}") unless chunk_size > 0
      total = size
      buffer = Bytes.new(Math.min(chunk_size.to_i64, Math.max(total, 1_i64)))
      position = 0_i64
      while position < total
        count = Math.min(buffer.size.to_i64, total - position)
        chunk = buffer[0, count]
        read(position, chunk)
        yield chunk
        position += count
      end
    end

    # Yields each residue's byte, in order.
    def each_byte(& : UInt8 ->) : Nil
      each_chunk { |chunk| chunk.each { |byte| yield byte } }
    end

    # Returns the residues as a new `String`. Raises `ArgumentError` if they
    # do not fit in one (more than `Int32::MAX` bytes).
    def to_s : String
      bytes = checked_size("a String")
      String.new(bytes) do |buffer|
        read(0_i64, Bytes.new(buffer, bytes)) if bytes > 0
        {bytes, bytes}
      end
    end

    # Writes the residues to *io*, a chunk at a time.
    def to_s(io : IO) : Nil
      each_chunk { |chunk| io.write(chunk) }
    end

    # Returns the residues as a new `Bytes` that the caller owns.
    def to_bytes : Bytes
      bytes = Bytes.new(checked_size("a Slice"))
      read(0_i64, bytes) unless bytes.empty?
      bytes
    end

    # Returns the residues as a `Bio::Sequence::NA`.
    def to_na : Sequence::NA
      Sequence::NA.new(to_s)
    end

    # Returns the residues as a `Bio::Sequence` carrying the given fields.
    def to_sequence(entry_id : String? = nil, definition : String? = nil) : Sequence
      Sequence.new(to_s, entry_id: entry_id, definition: definition)
    end

    # Returns `true` if *other* has the same residues.
    def ==(other : Residues) : Bool
      return false unless size == other.size
      mine = Bytes.new(Math.min(size, 65_536_i64).to_i32)
      theirs = Bytes.new(mine.size)
      position = 0_i64
      while position < size
        count = Math.min(mine.size.to_i64, size - position)
        read(position, mine[0, count])
        other.read(position, theirs[0, count])
        return false unless mine.to_unsafe.memcmp(theirs.to_unsafe, count) == 0
        position += count
      end
      true
    end

    # Returns `true` if the residues are those of *other*.
    def ==(other : String) : Bool
      return false unless size == other.bytesize
      pointer = other.to_unsafe
      position = 0_i64
      mine = Bytes.new(Math.min(size, 65_536_i64).to_i32)
      while position < size
        count = Math.min(mine.size.to_i64, size - position)
        read(position, mine[0, count])
        return false unless mine.to_unsafe.memcmp(pointer + position, count) == 0
        position += count
      end
      true
    end

    def hash(hasher)
      hasher = size.hash(hasher)
      each_chunk { |chunk| hasher = hasher.bytes(chunk) }
      hasher
    end

    # Returns the first 20 residues, not the whole sequence.
    def inspect(io : IO) : Nil
      io << "#<" << self.class << " size=" << size << ' '
      head = Math.min(size, 20_i64)
      preview = Bytes.new(head.to_i32)
      read(0_i64, preview) unless preview.empty?
      io << String.new(preview).inspect
      io << "..." if size > head
      io << '>'
    end

    private def checked_size(what : String) : Int32
      total = size
      if total > Int32::MAX
        raise ArgumentError.new("#{total} residues do not fit in #{what}; read them with #each_chunk or #read")
      end
      total.to_i32
    end

    # Base class of the sources that views read from. Implement `#size`,
    # `#rna?`, and `#read` to add one; a source must not change after it is
    # constructed.
    abstract class Source
      include Residues

      def to_view : View
        View.new(self, 0_i64, size, false, false, Transcription::None)
      end
    end

    # A sequence held in memory as a `String`, for use where residues are
    # expected, and as the base of views over text.
    #
    # The string is not copied, and strings are immutable here, so the source
    # shares it safely. *rna* is detected by looking for `u` unless given.
    class Text < Source
      getter text : String
      getter? rna : Bool

      def initialize(@text : String, rna : Bool? = nil)
        @rna = rna.nil? ? @text.to_slice.any? { |byte| byte == 'u'.ord || byte == 'U'.ord } : rna
      end

      def size : Int64
        @text.bytesize.to_i64
      end

      def read(start : Int64, dest : Bytes) : Nil
        (@text.to_unsafe + start).copy_to(dest.to_unsafe, dest.size)
      end

      protected def unsafe_byte_at(index : Int64) : UInt8
        @text.to_unsafe[index]
      end
    end

    # An immutable window onto a source: a range of it, optionally reversed,
    # complemented, or rewritten to RNA or DNA. See `Residues` for lifetime
    # and allocation rules.
    struct View
      include Residues

      # The source the window reads from.
      getter source : Source

      # Where the window starts in `source`, and how many residues it covers.
      getter offset : Int64
      getter size : Int64

      # Whether the window is read backwards, complemented, or rewritten.
      getter? reversed : Bool
      getter? complemented : Bool
      getter transcription : Transcription

      protected def initialize(@source : Source, @offset : Int64, @size : Int64, @reversed : Bool,
                               @complemented : Bool, @transcription : Transcription)
      end

      def to_view : View
        self
      end

      def rna? : Bool
        case @transcription
        in .to_rna? then true
        in .to_dna? then false
        in .none?   then @source.rna?
        end
      end

      def read(start : Int64, dest : Bytes) : Nil
        return if dest.empty?
        # A reversed window's residue `i` is the source's `offset + size - 1 - i`.
        from = @reversed ? @offset + @size - start - dest.size : @offset + start
        @source.read(from, dest)
        dest.reverse! if @reversed
        if @complemented || !@transcription.none?
          table = Residues.table(Residues.table_index(@complemented, @transcription, @source.rna?))
          pointer = dest.to_unsafe
          dest.size.times { |i| pointer[i] = table.unsafe_fetch(pointer[i]) }
        end
      end

      protected def unsafe_byte_at(index : Int64) : UInt8
        byte = @source.unsafe_byte_at(@reversed ? @offset + @size - 1 - index : @offset + index)
        if @complemented || !@transcription.none?
          byte = Residues.table(Residues.table_index(@complemented, @transcription, @source.rna?)).unsafe_fetch(byte)
        end
        byte
      end

      # :nodoc:
      def window(start : Int, count : Int) : View
        start, count = Residues.resolve(start, count, @size)
        origin = @reversed ? @offset + @size - start - count : @offset + start
        View.new(@source, origin, count, @reversed, @complemented, @transcription)
      end

      # :nodoc:
      # Applies one more operation after the ones this view has. Reversal and
      # complement toggle; the last transcription wins.
      def flip(*, reversed : Bool, complemented : Bool, transcription : Transcription) : View
        View.new(@source, @offset, @size, @reversed != reversed, @complemented != complemented,
          transcription.none? ? @transcription : transcription)
      end
    end
  end
end
