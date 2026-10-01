require "./coordinates"

module Bio
  # A biological sequence record: residues plus an identifier and definition.
  #
  # This is the format-neutral record that parsers produce and writers consume
  # (BioRuby's "biosequence"). The residues are an immutable `String`; every
  # transformation returns a new `Sequence` and leaves the receiver unchanged.
  #
  # ```
  # seq = Bio::Sequence.new("acgtn", entry_id: "chr1", definition: "chr1 test")
  # seq.upcase.seq   # => "ACGTN"
  # seq[1...3].seq   # => "cg"
  # seq.reverse.to_s # => "ntgca"
  # ```
  #
  # Residues are single ASCII bytes, so `size`, indices, and ranges count bytes.
  # Ranges and indices are zero-based and half-open, like `String#[]`; see
  # `Bio::Span` for coordinates read from files. Phase 1 adds nucleic-acid and
  # amino-acid operations on top of this type.
  #
  # ## Ownership
  #
  # A `Sequence` and the `String`s it holds are immutable values, so they can
  # be kept, shared between fibers, and used as hash keys freely.
  #
  # * `seq` and `to_s` return the stored `String` itself; nothing is copied.
  # * Slicing (`#[]`) and every transformation return a new `Sequence`. A
  #   slice is not a view: a partial slice copies its residues, so it does not
  #   keep a large original alive. Unchanged residues, as in a full-range
  #   slice, may be shared, which is safe because they are immutable.
  # * A parser builds each record from its own copies. It may reuse its input
  #   buffers for the next record, but records it already returned never change
  #   and do not refer to those buffers.
  class Sequence
    # The residues, without line breaks or whitespace.
    getter seq : String

    # The record identifier, for example the first word of a FASTA header.
    getter entry_id : String?

    # The free-text definition. For FASTA input this is the whole header line
    # after `>`, so it normally begins with `entry_id`.
    getter definition : String?

    # Whether the molecule is linear or circular. Formats without topology,
    # such as FASTA, read as `Topology::Linear`.
    getter topology : Topology

    def initialize(@seq : String, *, @entry_id : String? = nil, @definition : String? = nil,
                   @topology : Topology = Topology::Linear)
    end

    def_equals_and_hash @seq, @entry_id, @definition, @topology

    # Returns a copy with the given fields replaced. Pass `nil` explicitly to
    # clear `entry_id` or `definition`.
    def copy_with(seq : String = @seq, entry_id : String? = @entry_id,
                  definition : String? = @definition, topology : Topology = @topology) : Sequence
      Sequence.new(seq, entry_id: entry_id, definition: definition, topology: topology)
    end

    # Returns `self`: a `Sequence` is already the normalized record that
    # `Bio::DB#to_biosequence` produces, so writers can accept either.
    def to_biosequence : Sequence
      self
    end

    # Returns `true` if `topology` is `Topology::Circular`.
    def circular? : Bool
      @topology.circular?
    end

    # Number of residues.
    def size : Int32
      @seq.bytesize
    end

    # :ditto:
    def length : Int32
      size
    end

    # Returns `true` if the sequence has no residues.
    def empty? : Bool
      @seq.empty?
    end

    # Returns a copy whose residues are upper-cased (ASCII only).
    def upcase : Sequence
      copy_with(seq: map_bytes { |byte| 'a'.ord <= byte <= 'z'.ord ? byte - 32 : byte })
    end

    # Returns a copy whose residues are lower-cased (ASCII only).
    def downcase : Sequence
      copy_with(seq: map_bytes { |byte| 'A'.ord <= byte <= 'Z'.ord ? byte + 32 : byte })
    end

    # Returns a copy with the residues in reverse order. A circular sequence
    # stays circular.
    def reverse : Sequence
      copy_with(seq: @seq.reverse)
    end

    # Returns a copy holding the residues in the zero-based, half-open *range*.
    # A range past the end is truncated, as with `String#[]`. The slice of a
    # circular sequence is linear and does not wrap around the origin.
    #
    # Raises `IndexError` if the range starts outside the sequence.
    def [](range : Range) : Sequence
      start, count = Indexable.range_to_index_and_count(range, size) || raise IndexError.new
      self[start, count]
    end

    # Returns a copy holding *count* residues from the zero-based *start*.
    #
    # Raises `IndexError` if *start* is outside the sequence.
    def [](start : Int, count : Int) : Sequence
      copy_with(seq: @seq.byte_slice(start, count), topology: Topology::Linear)
    end

    # Returns the residues: the same `String` as `seq`, not a copy.
    def to_s : String
      @seq
    end

    # Writes the residues to *io*.
    def to_s(io : IO) : Nil
      io << @seq
    end

    # Maps each byte of the residues. The block must leave non-ASCII bytes
    # unchanged so the result stays valid UTF-8.
    private def map_bytes(& : UInt8 -> UInt8) : String
      source = @seq.to_slice
      String.new(source.size) do |buffer|
        source.each_with_index { |byte, index| buffer[index] = yield byte }
        {source.size, 0}
      end
    end
  end
end
