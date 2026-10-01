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
  # Ranges and indices are zero-based and half-open, like `String#[]`.
  # Phase 1 adds nucleic-acid and amino-acid operations on top of this type.
  class Sequence
    # The residues, without line breaks or whitespace.
    getter seq : String

    # The record identifier, for example the first word of a FASTA header.
    getter entry_id : String?

    # The free-text definition. For FASTA input this is the whole header line
    # after `>`, so it normally begins with `entry_id`.
    getter definition : String?

    def initialize(@seq : String, *, @entry_id : String? = nil, @definition : String? = nil)
    end

    def_equals_and_hash @seq, @entry_id, @definition

    # Returns a copy with the given fields replaced. Pass `nil` explicitly to
    # clear `entry_id` or `definition`.
    def copy_with(seq : String = @seq, entry_id : String? = @entry_id,
                  definition : String? = @definition) : Sequence
      Sequence.new(seq, entry_id: entry_id, definition: definition)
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

    # Returns a copy with the residues in reverse order.
    def reverse : Sequence
      copy_with(seq: @seq.reverse)
    end

    # Returns a copy holding the residues in the zero-based, half-open *range*.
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
      copy_with(seq: @seq.byte_slice(start, count))
    end

    # Returns the residues.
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
