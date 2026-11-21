require "./residues"

module Bio
  # An immutable nucleotide sequence stored in two or four bits per residue,
  # about a quarter or half of the memory of a `String`, with random access
  # that agrees with the `String` it was made from.
  #
  # ```
  # chr = Bio::PackedSequence.new("ACGTNNNNacgtnnRY")
  # chr.size           # => 16
  # chr.to_s           # => "ACGTNNNNacgtnnRY"
  # chr[4, 6].to_s     # => "NNNNac"
  # chr.byte_at(8)     # => 97_u8
  # chr[0, 4].reverse_complement.to_s # => "ACGT"
  #
  # four = Bio::PackedSequence.new("ACGTRYN-", :four_bit)
  # four.bytesize      # => 4 (bytes of residue data)
  # ```
  #
  # Both encodings are **lossless**: `#to_s` returns exactly the residues the
  # sequence was built from, including case, ambiguity codes, and gaps.
  #
  # ## Encodings
  #
  # * `Encoding::TwoBit` stores `A`, `C`, `G`, and `T` (or `U`) in two bits.
  #   Every other byte (`N`, IUPAC codes, gaps, any other symbol) is kept as
  #   a run of equal bytes in a sorted *exception list*, whose positions hold
  #   a placeholder in the two-bit data. This is the layout of UCSC `.2bit`.
  #   It is the smallest encoding when non-ACGT residues come in runs, as
  #   `N` does in a genome assembly, and grows by 17 bytes per run when they
  #   do not (one scattered ambiguity code in a sequence is cheap; a sequence
  #   that alternates ACGT with `N` is larger than a `String`).
  # * `Encoding::FourBit` stores each of the 15 IUPAC nucleotide codes and
  #   `-` in four bits, with no exception list, so memory does not depend on
  #   the content. It raises `ArgumentError` for any other residue.
  #
  # Case is a list of runs of lower-case letters (soft-masked repeats in a
  # genome assembly are long runs), and a non-letter inside a run does not
  # break it. `T` and `U` share a code: a sequence is DNA or RNA, and one that
  # holds both raises `ArgumentError`.
  #
  # ## Access cost
  #
  # `#byte_at` is O(log r) for r runs (exceptions and case runs), and
  # `#read` (so `#to_s`, `#[]`, and views) decodes a range in O(length +
  # runs in the range). Nothing is cached, and no method allocates but those
  # that return new `Bytes` or `String`.
  #
  # ## Building without a `String`
  #
  # `Builder` appends strings or byte chunks, so a chromosome can be packed as
  # it is read without holding it as one `String`:
  #
  # ```
  # builder = Bio::PackedSequence::Builder.new(capacity: 250_000_000)
  # File.open("chr1.fa") { |io| io.each_line { |line| builder << line unless line.starts_with?('>') } }
  # chr1 = builder.build
  # ```
  class PackedSequence < Residues::Source
    # How many bits each residue takes.
    enum Encoding
      TwoBit
      FourBit
    end

    # The four-bit alphabet, indexed by code. `T` is code 3 in both.
    private ALPHABET4 = "ACGTRYSWKMBDHVN-".to_slice

    # Code of each upper-case byte in the four-bit alphabet, `0xFF` if absent;
    # `U` has the code of `T`.
    private CODE4 = begin
      table = StaticArray(UInt8, 256).new(0xFF_u8)
      ALPHABET4.each_with_index { |byte, code| table[byte] = code.to_u8 }
      table['U'.ord] = 3_u8
      table
    end

    # Code of each upper-case byte in the two-bit alphabet, `0xFF` if absent.
    private CODE2 = begin
      table = StaticArray(UInt8, 256).new(0xFF_u8)
      {'A', 'C', 'G', 'T', 'U'}.each_with_index { |char, code| table[char.ord] = Math.min(code, 3).to_u8 }
      table
    end

    getter encoding : Encoding

    # The number of residues.
    getter size : Int64

    getter? rna : Bool

    # The packed residues: two or four bits each, the first residue in the
    # low bits of the first byte. Read-only.
    getter data : Bytes

    @mask_starts : Slice(Int64)
    @mask_stops : Slice(Int64)
    @exception_starts : Slice(Int64)
    @exception_stops : Slice(Int64)
    @exception_bytes : Bytes
    @mask_index : Slice(Int32)
    @exception_index : Slice(Int32)

    # Packs *text*. *rna* says whether `t` or `u` is expected; `nil` takes it
    # from the first `t` or `u` found (DNA if there is none).
    #
    # Raises `ArgumentError` for a residue the *encoding* cannot store, or a
    # sequence that mixes `t` and `u`.
    def self.new(text : String, encoding : Encoding = Encoding::TwoBit, *, rna : Bool? = nil) : PackedSequence
      Builder.new(encoding, rna: rna, capacity: text.bytesize).<<(text).build
    end

    # Packs the residues of a `Bio::Sequence::NA`.
    def self.new(na : Sequence::NA, encoding : Encoding = Encoding::TwoBit, *, rna : Bool? = nil) : PackedSequence
      new(na.seq, encoding, rna: rna)
    end

    # Packs the residues of a `Bio::Sequence`.
    def self.new(sequence : Sequence, encoding : Encoding = Encoding::TwoBit, *, rna : Bool? = nil) : PackedSequence
      new(sequence.seq, encoding, rna: rna)
    end

    # Packs any other residues object chunk by chunk, so a lazily read
    # sequence is packed without ever being a `String`.
    def self.new(residues : Residues, encoding : Encoding = Encoding::TwoBit, *, rna : Bool? = nil) : PackedSequence
      builder = Builder.new(encoding, rna: rna, capacity: residues.size)
      residues.each_chunk { |chunk| builder << chunk }
      builder.build
    end

    protected def initialize(@encoding : Encoding, @size : Int64, @rna : Bool, @data : Bytes,
                             @mask_starts : Slice(Int64), @mask_stops : Slice(Int64),
                             @exception_starts : Slice(Int64), @exception_stops : Slice(Int64),
                             @exception_bytes : Bytes)
      @mask_index = PackedSequence.run_index(@mask_stops, @size)
      @exception_index = PackedSequence.run_index(@exception_stops, @size)
    end

    # The number of runs of lower-case letters.
    def lowercase_runs : Int32
      @mask_starts.size
    end

    # The number of runs in the exception list (always 0 for `FourBit`).
    def exception_runs : Int32
      @exception_starts.size
    end

    # The bytes of heap memory the residues, runs, and exceptions occupy,
    # not counting the object header.
    def bytesize : Int64
      @data.size.to_i64 + 16_i64 * @mask_starts.size + 17_i64 * @exception_starts.size +
        4_i64 * (@mask_index.size + @exception_index.size)
    end

    def read(start : Int64, dest : Bytes) : Nil
      count = dest.size
      return if count == 0
      case @encoding
      in .two_bit? then decode2(start, dest)
      in .four_bit? then decode4(start, dest)
      end
      stop = start + count
      unless @exception_starts.empty?
        j = first_ending_after(@exception_stops, @exception_index, start)
        while j < @exception_starts.size && @exception_starts[j] < stop
          from = Math.max(@exception_starts[j], start)
          to = Math.min(@exception_stops[j], stop)
          (dest.to_unsafe + (from - start)).fill(to - from, @exception_bytes[j])
          j += 1
        end
      end
      unless @mask_starts.empty?
        j = first_ending_after(@mask_stops, @mask_index, start)
        while j < @mask_starts.size && @mask_starts[j] < stop
          from = Math.max(@mask_starts[j], start)
          to = Math.min(@mask_stops[j], stop)
          pointer = dest.to_unsafe
          (from - start).upto(to - start - 1) do |i|
            byte = pointer[i]
            pointer[i] = byte | 0x20_u8 if (byte &- 65_u8) < 26_u8
          end
          j += 1
        end
      end
    end

    protected def unsafe_byte_at(index : Int64) : UInt8
      byte = case @encoding
             in .two_bit?
               alphabet[(@data.unsafe_fetch(index >> 2) >> ((index & 3) * 2)) & 3]
             in .four_bit?
               ALPHABET4[(@data.unsafe_fetch(index >> 1) >> ((index & 1) * 4)) & 15]
             end
      byte = rna_byte(byte) if @rna && @encoding.four_bit?
      unless @exception_starts.empty?
        j = first_ending_after(@exception_stops, @exception_index, index)
        byte = @exception_bytes[j] if j < @exception_starts.size && @exception_starts[j] <= index
      end
      unless @mask_starts.empty?
        j = first_ending_after(@mask_stops, @mask_index, index)
        if j < @mask_starts.size && @mask_starts[j] <= index && (byte &- 65_u8) < 26_u8
          byte |= 0x20_u8
        end
      end
      byte
    end

    # Positions per bucket of a run index: `1 << INDEX_SHIFT`.
    private INDEX_SHIFT = 12

    # Run lists of 16 runs or fewer are searched directly.
    private INDEX_MIN_RUNS = 16

    # For each bucket of positions, the index of the first run in *stops* that
    # ends after the bucket's first position, so a lookup searches only the
    # few runs that touch one bucket instead of the whole list. Empty for a
    # short list. Costs 4 bytes per 4,096 residues.
    protected def self.run_index(stops : Slice(Int64), size : Int64) : Slice(Int32)
      return Slice(Int32).empty if stops.size <= INDEX_MIN_RUNS
      run = 0
      Slice(Int32).new(((size >> INDEX_SHIFT) + 2).to_i32) do |bucket|
        boundary = bucket.to_i64 << INDEX_SHIFT
        while run < stops.size && stops.unsafe_fetch(run) <= boundary
          run += 1
        end
        run
      end
    end

    # The index of the first run in *stops* that ends after *position*, or
    # `stops.size`. Runs are sorted and disjoint, and *index* is
    # `run_index(stops, size)`. The search steps by halving the span with no
    # data-dependent branch, which compilers turn into conditional moves, and
    # over the few runs of one bucket when there is an index: a binary search
    # of the whole list is a chain of dependent cache misses.
    private def first_ending_after(stops : Slice(Int64), index : Slice(Int32), position : Int64) : Int32
      low = 0
      span = stops.size
      unless index.empty?
        bucket = position >> INDEX_SHIFT
        low = index.unsafe_fetch(bucket)
        span = index.unsafe_fetch(bucket + 1) - low
        span = stops.size - low if low + span > stops.size
      end
      return low if span <= 0
      while span > 1
        half = span >> 1
        low += (stops.unsafe_fetch(low + half - 1) <= position ? half : 0)
        span -= half
      end
      low + (stops.unsafe_fetch(low) <= position ? 1 : 0)
    end

    private LETTERS_DNA = "ACGT".to_slice
    private LETTERS_RNA = "ACGU".to_slice

    private def alphabet : Bytes
      @rna ? LETTERS_RNA : LETTERS_DNA
    end

    private def rna_byte(byte : UInt8) : UInt8
      byte == 'T'.ord ? 'U'.ord.to_u8 : byte
    end

    private def decode2(start : Int64, dest : Bytes) : Nil
      letters = alphabet
      target = dest.to_unsafe
      data = @data.to_unsafe
      count = dest.size
      position = start
      i = 0
      # Up to the next byte boundary, one residue at a time.
      while i < count && (position & 3) != 0
        target[i] = letters.unsafe_fetch((data[position >> 2] >> ((position & 3) * 2)) & 3)
        i += 1
        position += 1
      end
      # Whole bytes: four residues each.
      while i + 4 <= count
        packed = data[position >> 2]
        target[i] = letters.unsafe_fetch(packed & 3)
        target[i + 1] = letters.unsafe_fetch((packed >> 2) & 3)
        target[i + 2] = letters.unsafe_fetch((packed >> 4) & 3)
        target[i + 3] = letters.unsafe_fetch(packed >> 6)
        i += 4
        position += 4
      end
      while i < count
        target[i] = letters.unsafe_fetch((data[position >> 2] >> ((position & 3) * 2)) & 3)
        i += 1
        position += 1
      end
    end

    private def decode4(start : Int64, dest : Bytes) : Nil
      target = dest.to_unsafe
      data = @data.to_unsafe
      t = @rna ? 'U'.ord.to_u8 : 'T'.ord.to_u8
      dest.size.times do |i|
        position = start + i
        byte = ALPHABET4.unsafe_fetch((data[position >> 1] >> ((position & 1) * 4)) & 15)
        target[i] = byte == 'T'.ord ? t : byte
      end
    end

    # Packs residues appended in pieces, then makes the sequence. A builder
    # is used once: after `#build`, or after an `ArgumentError` from `#<<`, it
    # raises `ArgumentError` for every call.
    #
    # *capacity* is the expected number of residues. Without it the packed
    # data grows by doubling, so a build briefly holds up to twice its final
    # size. With it, memory is exactly the packed size until `#build` releases
    # any excess.
    class Builder
      getter encoding : Encoding

      # The number of residues appended so far.
      getter size : Int64 = 0_i64

      @data : Pointer(UInt8)
      @capacity_bytes : Int64
      @rna : Bool?
      @finished = false
      @lower_start = -1_i64
      @exception_start = 0_i64
      @exception_byte = -1
      @mask_starts = [] of Int64
      @mask_stops = [] of Int64
      @exception_starts = [] of Int64
      @exception_stops = [] of Int64
      @exception_bytes = [] of UInt8

      def initialize(@encoding : Encoding = Encoding::TwoBit, *, rna : Bool? = nil, capacity : Int = 0)
        raise ArgumentError.new("capacity must not be negative, not #{capacity}") if capacity < 0
        @rna = rna
        @capacity_bytes = bytes_for(capacity.to_i64)
        @data = Pointer(UInt8).malloc(Math.max(@capacity_bytes, 1_i64))
      end

      # Appends *text*.
      def <<(text : String) : self
        append(text.to_slice)
      end

      # Appends *chunk*.
      def <<(chunk : Bytes) : self
        append(chunk)
      end

      # Makes the sequence. The builder cannot be used afterwards.
      def build : PackedSequence
        check_open
        @finished = true
        close_lowercase(@size)
        close_exception(@size)
        used = bytes_for(@size)
        data = Math.max(used, 1_i64) < @capacity_bytes ? @data.realloc(Math.max(used, 1_i64)) : @data
        PackedSequence.new(@encoding, @size, @rna || false, Slice.new(data, used.to_i32, read_only: true),
          freeze(@mask_starts), freeze(@mask_stops), freeze(@exception_starts), freeze(@exception_stops),
          Slice.new(@exception_bytes.size) { |i| @exception_bytes[i] })
      end

      private def freeze(runs : Array(Int64)) : Slice(Int64)
        Slice.new(runs.size) { |i| runs.unsafe_fetch(i) }
      end

      private def bytes_for(residues : Int64) : Int64
        per_byte = @encoding.two_bit? ? 4_i64 : 2_i64
        bytes = (residues + per_byte - 1) // per_byte
        if bytes > Int32::MAX
          raise ArgumentError.new("#{residues} residues need #{bytes} bytes, more than a Slice holds " \
                                  "(at most #{Int32::MAX * per_byte} in #{@encoding.to_s.underscore})")
        end
        bytes
      end

      private def check_open : Nil
        raise ArgumentError.new("This builder has already been used") if @finished
      end

      private def grow(needed_residues : Int64) : Nil
        needed = bytes_for(needed_residues)
        return if needed <= @capacity_bytes
        capacity = Math.min(Math.max(needed, @capacity_bytes * 2), Int32::MAX.to_i64)
        @data = @data.realloc(capacity)
        @capacity_bytes = capacity
      end

      private def append(chunk : Bytes) : self
        check_open
        grow(@size + chunk.size)
        position = @size
        two_bit = @encoding.two_bit?
        data = @data
        begin
          chunk.each do |byte|
            lower = (byte &- 97_u8) < 26_u8
            if lower
              @lower_start = position if @lower_start < 0
            elsif (byte &- 65_u8) < 26_u8
              close_lowercase(position) if @lower_start >= 0
            end
            upper = lower ? byte &- 32_u8 : byte
            code = two_bit ? CODE2.unsafe_fetch(upper) : CODE4.unsafe_fetch(upper)
            if code == 0xFF_u8
              unless two_bit
                raise ArgumentError.new("Residue #{upper.unsafe_chr.inspect} at position #{position} cannot be " \
                                        "stored in four bits: only IUPAC nucleotide codes and '-' can")
              end
              code = 0_u8
              if @exception_byte != upper.to_i
                close_exception(position)
                @exception_start = position
                @exception_byte = upper.to_i
              end
            else
              close_exception(position) if @exception_byte >= 0
              if code == 3_u8
                is_rna = upper == 'U'.ord
                if (expected = @rna).nil?
                  @rna = is_rna
                elsif expected != is_rna
                  raise ArgumentError.new("Residue #{upper.unsafe_chr.inspect} at position #{position} mixes t and u " \
                                          "in a #{expected ? "RNA" : "DNA"} sequence")
                end
              end
            end
            if two_bit
              index = position >> 2
              shift = ((position & 3) * 2).to_u8
              data[index] = shift == 0 ? code : data[index] | (code << shift)
            else
              index = position >> 1
              data[index] = (position & 1) == 0 ? code : data[index] | (code << 4)
            end
            position += 1
          end
        rescue ex
          @finished = true
          raise ex
        end
        @size = position
        self
      end

      private def close_lowercase(stop : Int64) : Nil
        return if @lower_start < 0
        @mask_starts << @lower_start
        @mask_stops << stop
        @lower_start = -1_i64
      end

      private def close_exception(stop : Int64) : Nil
        return if @exception_byte < 0
        @exception_starts << @exception_start
        @exception_stops << stop
        @exception_bytes << @exception_byte.to_u8
        @exception_byte = -1
      end
    end
  end
end
