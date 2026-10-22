require "../../errors"
require "../../read_only"
require "../../sequence"

module Bio
  # A Sanger sequencing trace: the four dye traces, the called bases, where
  # each base was called on the traces, and its quality. `Bio::Abif` reads
  # ABIF (`.ab1`) files and `Bio::Scf` reads SCF files.
  #
  # ```
  # trace = Bio::Abif.read("sample.ab1")
  # trace.sequence           # => "nnnnnnnnnnnttggttgg..."
  # trace.qualities[0, 3]    # => [0, 0, 0] (one Phred score per base)
  # trace.peak_indices[11]   # => sample index of the 12th base on the traces
  # trace.atrace.size        # => 5236 (one intensity per sample)
  # trace.complement.sequence # reverse complement, traces swapped and reversed
  # trace.to_biosequence     # => a Bio::Sequence with Phred quality scores
  # ```
  #
  # If the traces are plotted with the sample index on the x axis, the
  # `*trace` arrays are the y values of each dye, and `peak_indices[i]` is
  # the x position at which base `i` of `sequence` was called. `sequence`
  # is lowercase, as the file's bases are, and may contain IUPAC codes and
  # `n`.
  #
  # A chromatogram is immutable; `#complement` returns a new one. Reading
  # checks every offset and count against the size of the data and raises
  # `Bio::ParseError`, with the format and the byte offset of the field or
  # block that does not fit, instead of reading past the end.
  #
  # ## Differences from BioRuby
  #
  # Chromatograms are read from bytes, a path, or an `IO`, not through
  # `Bio::FlatFile`, and are immutable: `complement!` is not ported. Lists
  # are read-only `Slice(Int32)`s. `#to_biosequence` carries the quality
  # scores (as Phred) instead of the version as the primary accession. A
  # missing dye mobility is `nil`, not `"Unnown"`.
  abstract class SangerChromatogram
    # The pairs of bases that `#complement` exchanges, in `sequence`'s
    # lowercase letters.
    COMPLEMENT_FROM = "atgcnrykmswbvdh"
    COMPLEMENT_TO   = "tacgnyrmkswvbhd"

    # The file's magic: `"ABIF"` or `".scf"`.
    getter chromatogram_type : String

    # The file format version, for example `"1.01"` (ABIF) or `"3.00"` (SCF).
    getter version : String

    # The called bases, lowercase.
    getter sequence : String

    # The quality of each base of `sequence`, normally a Phred score. Empty
    # if the file has none.
    getter qualities : Slice(Int32)

    # The trace sample at which each base of `sequence` was called.
    getter peak_indices : Slice(Int32)

    getter atrace : Slice(Int32)
    getter ctrace : Slice(Int32)
    getter gtrace : Slice(Int32)
    getter ttrace : Slice(Int32)

    # The dye mobility file used in base calling, or `nil` if the file does
    # not name one.
    getter dye_mobility : String?

    # :nodoc:
    def initialize(@chromatogram_type : String, @version : String, @sequence : String,
                             qualities : Enumerable(Int32), peak_indices : Enumerable(Int32),
                             atrace : Enumerable(Int32), ctrace : Enumerable(Int32),
                             gtrace : Enumerable(Int32), ttrace : Enumerable(Int32),
                             @dye_mobility : String?)
      @qualities = Bio.read_only(qualities)
      @peak_indices = Bio.read_only(peak_indices)
      @atrace = Bio.read_only(atrace)
      @ctrace = Bio.read_only(ctrace)
      @gtrace = Bio.read_only(gtrace)
      @ttrace = Bio.read_only(ttrace)
    end

    # The format name used for `Bio::ParseError#format`.
    abstract def format_name : String

    # The trace of *base* (`'a'`, `'c'`, `'g'`, or `'t'`, either case).
    # Raises `ArgumentError` for any other character.
    def trace(base : Char) : Slice(Int32)
      case base.downcase
      when 'a' then atrace
      when 'c' then ctrace
      when 'g' then gtrace
      when 't' then ttrace
      else          raise ArgumentError.new("No trace for base #{base.inspect}")
      end
    end

    # The bases as a `Bio::Sequence::NA`.
    def seq : Sequence::NA
      Sequence::NA.new(@sequence)
    end

    # The same as `#sequence`.
    def sequence_string : String
      @sequence
    end

    # The bases as a `Bio::Sequence`, with `qualities` as Phred quality
    # scores when there is one per base.
    def to_biosequence : Sequence
      scores = @qualities.size == @sequence.size && !@sequence.empty? ? @qualities : nil
      Sequence.new(@sequence, quality_scores: scores, quality_score_type: scores ? Sequence::QualityScoreType::Phred : nil)
    end

    # The same as `#to_biosequence`.
    def to_seq : Sequence
      to_biosequence
    end

    # Returns a chromatogram of the other strand: `sequence` reverse
    # complemented, the `a`/`t` and `c`/`g` traces exchanged and reversed,
    # `qualities` reversed, and each peak index `i` moved to
    # `atrace.size - i` in reverse order.
    def complement : self
      copy = dup
      copy.complement_fields
      copy
    end

    # Reverses and exchanges the fields of this copy (see `#complement`).
    # Subclasses with per-base fields of their own extend it.
    protected def complement_fields : Nil
      @atrace, @ttrace = SangerChromatogram.reversed(@ttrace), SangerChromatogram.reversed(@atrace)
      @ctrace, @gtrace = SangerChromatogram.reversed(@gtrace), SangerChromatogram.reversed(@ctrace)
      @qualities = SangerChromatogram.reversed(@qualities)
      size = @atrace.size
      @peak_indices = Bio.read_only(@peak_indices.to_a.reverse!.map! { |index| size - index })
      @sequence = @sequence.reverse.tr(COMPLEMENT_FROM, COMPLEMENT_TO)
    end

    # :nodoc:
    def self.reversed(values : Slice(Int32)) : Slice(Int32)
      Bio.read_only(values.to_a.reverse!)
    end

    # :nodoc:
    #
    # Bounds-checked big-endian reads from a chromatogram file's bytes.
    struct Data
      getter bytes : Bytes

      def initialize(@bytes : Bytes, @format : String)
      end

      def size : Int64
        @bytes.size.to_i64
      end

      # The *count* bytes at *offset*, or raises `Bio::ParseError` naming
      # *what* if they are not all in the data.
      def slice(offset : Int, count : Int, what : String) : Bytes
        offset = offset.to_i64
        count = count.to_i64
        if offset < 0 || count < 0 || offset + count > size
          raise ParseError.new("Truncated file: #{what} needs bytes #{offset}...#{offset + count} " \
                               "but the file has #{size}", format: @format, byte_offset: offset.clamp(0_i64, size))
        end
        @bytes[offset, count]
      end

      def uint8(offset : Int, what : String) : UInt8
        slice(offset, 1, what)[0]
      end

      def uint16(offset : Int, what : String) : UInt16
        IO::ByteFormat::BigEndian.decode(UInt16, slice(offset, 2, what))
      end

      def int16(offset : Int, what : String) : Int16
        IO::ByteFormat::BigEndian.decode(Int16, slice(offset, 2, what))
      end

      def uint32(offset : Int, what : String) : UInt32
        IO::ByteFormat::BigEndian.decode(UInt32, slice(offset, 4, what))
      end

      def int32(offset : Int, what : String) : Int32
        IO::ByteFormat::BigEndian.decode(Int32, slice(offset, 4, what))
      end

      def error(message : String, offset : Int) : ParseError
        ParseError.new(message, format: @format, byte_offset: offset.to_i64)
      end
    end
  end
end
