require "../coordinates"
require "../location"

module Bio
  class Sequence
    # Operations shared by `Bio::Sequence`, `Bio::Sequence::NA`, and
    # `Bio::Sequence::AA`, ported from BioRuby's `Bio::Sequence::Common`.
    #
    # ```
    # na = Bio::Sequence::NA.new("atgcatgcaaaa")
    # na.subseq(1, 3).seq                                       # => "atg" (one-based, both ends included)
    # na.composition['a']                                       # => 6
    # na.total({'a' => 1.0})                                    # => 6.0
    # na.splice([Bio::Span.new(0, 3), Bio::Span.new(6, 9)]).seq # => "atggca"
    # ```
    #
    # Every method returns a new value and leaves the receiver unchanged.
    # BioRuby's `Common` is mixed into `String` subclasses, so it also
    # inherits (and mutates through) the `String` API; here only the
    # operations below exist, and `#seq` gives the residues as a `String`.
    #
    # Residues are single ASCII bytes, so sizes and positions count bytes, as
    # in `Bio::Sequence`. Positions are zero-based and half-open except in
    # `#subseq`, which keeps BioRuby's one-based, closed arguments.
    #
    # An including type defines `seq : String`, `[](start : Int, count : Int)`,
    # and the private hooks `derived(residues : String) : self` (a value of the
    # same type built from residues that no longer line up with the receiver's)
    # and `reverse_complement_residues(residues : String) : String` (the other
    # strand, used by `#splice`).
    module Common
      # Number of residues.
      def size : Int32
        seq.bytesize
      end

      # :ditto:
      def length : Int32
        size
      end

      # Returns `true` if there are no residues.
      def empty? : Bool
        seq.empty?
      end

      # Returns the residues: the same `String` as `seq`, not a copy.
      def to_s : String
        seq
      end

      # Writes the residues to *io*.
      def to_s(io : IO) : Nil
        io << seq
      end

      # Returns the residues in the zero-based, half-open *range*. A range
      # past the end is truncated, as with `String#[]`.
      #
      # Raises `IndexError` if the range starts outside the sequence.
      def [](range : Range) : self
        start, count = Indexable.range_to_index_and_count(range, size) || raise IndexError.new
        self[start, count]
      end

      # Returns residues *first* through *last*, counted from 1 and both
      # included, as in BioRuby: `subseq(5, 7)` of `"hahasubhehe"` is
      # `"sub"`. *last* defaults to the last residue, and `last == first - 1`
      # gives an empty sequence.
      #
      # Raises `ArgumentError` if *first* is less than 1 or *last* is less
      # than `first - 1` (see `Bio::Span.from_one_based`), and `IndexError`
      # if *last* is past the end. BioRuby raises `RuntimeError` and
      # truncates a *last* past the end instead.
      def subseq(first : Int, last : Int = size) : self
        span = Span.from_one_based(first, last)
        if span.stop > size
          raise IndexError.new("Position #{last} is past the end of a sequence of #{size} residues")
        end
        self[span.start, span.size]
      end

      # Yields each window of *window_size* residues, starting at residue 0
      # and moving *step_size* residues at a time, and returns the residues
      # after the end of the last window.
      #
      # ```
      # na = Bio::Sequence::NA.new("agtcat")
      # rest = na.window_search(3, 2) { |window| puts window } # prints agt, tca
      # rest.seq                                               # => "t"
      # ```
      #
      # Windows never wrap around the origin of a circular sequence. If no
      # window fits, nothing is yielded and the whole sequence is returned
      # (BioRuby returns `nil`). Raises `ArgumentError` unless both sizes are
      # positive.
      def window_search(window_size : Int, step_size : Int = 1, & : self ->) : self
        unless window_size > 0 && step_size > 0
          raise ArgumentError.new("Window and step sizes must be positive: #{window_size}, #{step_size}")
        end
        stop = 0
        0.step(to: size - window_size, by: step_size) do |start|
          yield self[start, window_size]
          stop = start + window_size
        end
        self[stop, size - stop]
      end

      # Returns how many times each residue occurs, case-sensitively. Absent
      # residues read as 0.
      #
      # ```
      # Bio::Sequence::NA.new("aggt").composition # => {'a' => 1, 'g' => 2, 't' => 1}
      # ```
      def composition : Hash(Char, Int32)
        counts = Hash(Char, Int32).new(0)
        if Common.ascii?(seq)
          histogram = byte_counts
          histogram.each_with_index { |count, byte| counts[byte.unsafe_chr] = count if count > 0 }
        else
          seq.each_char { |char| counts[char] += 1 }
        end
        counts
      end

      # Returns the sum of *weights* over the residues: each residue adds its
      # value in *weights*, and residues without one add 0.
      #
      # ```
      # Bio::Sequence::NA.new("catcc").total({'a' => 1000, 't' => 10, 'c' => 1}) # => 1013.0
      # ```
      def total(weights : Hash(Char, V)) : Float64 forall V
        sum = 0.0
        composition.each { |residue, count| sum += weights.fetch(residue, 0).to_f64 * count }
        sum
      end

      # Returns the residues in random order, using *random*.
      #
      # The result keeps the composition and type of the receiver; for a
      # `Bio::Sequence`, it keeps the identifiers but not features or quality
      # scores. Pass a seeded `Random` for a reproducible order.
      def randomize(random : Random = Random.new) : self
        derived(Common.shuffle(seq, random))
      end

      # Yields the residues one at a time in random order, using *random*.
      # BioRuby yields one-residue sequences and returns an empty one.
      def randomize(random : Random = Random.new, & : Char ->) : Nil
        Common.shuffle(seq, random).each_char { |char| yield char }
      end

      # Returns the residues covered by *spans*, joined in the order given.
      #
      # A span on `Strand::Reverse` contributes the reverse complement of its
      # residues; other strands contribute them as they are. A feature that
      # crosses the origin of a circular sequence is two spans, as in
      # `CONTRACTS.md`, and splices like any other join. Fuzzy ends are read
      # as exact.
      #
      # ```
      # # INSDC "join(1..4,13..16)"
      # na = Bio::Sequence::NA.new("atgcatgcatgcatgcaaaa")
      # na.splice([Bio::Span.from_one_based(1, 4), Bio::Span.from_one_based(13, 16)]).seq # => "atgcatgc"
      # ```
      #
      # Raises `IndexError` if a span ends past the sequence, and
      # `ArgumentError` for a remote span (one with an `accession`) or, on an
      # `AA`, a reverse-strand span. BioRuby takes a location string; pass
      # `Bio::Locations.parse(text)` instead.
      def splice(spans : Enumerable(Span)) : self
        residues = String.build do |io|
          spans.each do |span|
            if span.remote?
              raise ArgumentError.new("Cannot splice span #{span.start}...#{span.stop} on remote record #{span.accession}")
            end
            if span.stop > size
              raise IndexError.new("Span #{span.start}...#{span.stop} ends past a sequence of #{size} residues")
            end
            piece = seq.byte_slice(span.start, span.size)
            io << (span.strand.reverse? ? reverse_complement_residues(piece) : piece)
          end
        end
        derived(residues)
      end

      # :ditto:
      def splice(span : Span) : self
        splice({span})
      end

      # Returns the residues covered by *locations*, in biological order, with
      # each `complement(...)` applied. A `replace(...)` is read as its
      # location; the replacement is not applied.
      #
      # ```
      # na = Bio::Sequence::NA.new("atgcccttt")
      # na.splice(Bio::Locations.parse("complement(join(1..3,7..9))")).seq # => "aaacat"
      # ```
      def splice(locations : Locations) : self
        splice(locations.spans)
      end

      # :nodoc:
      # Number of times each byte occurs in the residues.
      def byte_counts : StaticArray(Int32, 256)
        histogram = StaticArray(Int32, 256).new(0)
        seq.each_byte { |byte| histogram[byte] += 1 }
        histogram
      end

      macro included
        # Returns a sequence of the residues in *counts*, each repeated its
        # count times, in random order. BioRuby builds its input the same way
        # in `randomize(hash)`.
        #
        # Raises `ArgumentError` for a negative count.
        def self.randomize(counts : Hash(Char, V), random : Random = Random.new) : self forall V
          residues = String.build do |io|
            counts.each do |residue, count|
              raise ArgumentError.new("Negative count #{count} for #{residue.inspect}") if count < 0
              count.times { io << residue }
            end
          end
          new(::Bio::Sequence::Common.shuffle(residues, random))
        end
      end

      # :nodoc:
      # Returns `true` if every byte of *residues* is ASCII. Unlike
      # `String#ascii_only?`, this scans bytes without counting characters.
      def self.ascii?(residues : String) : Bool
        # OR-ing every byte, without an early exit, lets the loop vectorize.
        bits = 0_u8
        pointer = residues.to_unsafe
        residues.bytesize.times { |i| bits |= pointer[i] }
        bits < 0x80
      end

      # :nodoc:
      # Returns *residues* shuffled with *random*. ASCII residues are shuffled
      # in one buffer; anything else is shuffled by character so the result
      # stays valid UTF-8.
      def self.shuffle(residues : String, random : Random) : String
        return residues.chars.shuffle!(random).join unless Common.ascii?(residues)
        size = residues.bytesize
        String.new(size) do |buffer|
          buffer.copy_from(residues.to_unsafe, size)
          Slice.new(buffer, size).shuffle!(random)
          {size, size}
        end
      end

      # :nodoc:
      # Returns *residues* without spaces, tabs, or line breaks, upper-cased
      # (*upcase* `true`) or lower-cased (ASCII only). Returns *residues*
      # itself when nothing changes.
      def self.normalize(residues : String, upcase : Bool) : String
        flags = NORMALIZE_FLAGS
        pointer = residues.to_unsafe
        changes = 0_u8
        residues.bytesize.times { |i| changes |= flags[pointer[i]] }
        return residues if changes & (upcase ? CHANGES_UPCASE : CHANGES_DOWNCASE) == 0
        String.new(residues.bytesize) do |buffer|
          size = 0
          residues.bytesize.times do |i|
            byte = pointer[i]
            next if whitespace?(byte)
            if upcase && 'a'.ord <= byte <= 'z'.ord
              byte -= 32
            elsif !upcase && 'A'.ord <= byte <= 'Z'.ord
              byte += 32
            end
            buffer[size] = byte
            size += 1
          end
          {size, 0}
        end
      end

      private CHANGES_DOWNCASE = 1_u8
      private CHANGES_UPCASE   = 2_u8

      # For each byte, whether `.normalize` changes it when lower-casing
      # (`CHANGES_DOWNCASE`) or upper-casing (`CHANGES_UPCASE`).
      private NORMALIZE_FLAGS = StaticArray(UInt8, 256).new do |index|
        byte = index.to_u8
        if whitespace?(byte)
          CHANGES_DOWNCASE | CHANGES_UPCASE
        elsif 'A'.ord <= byte <= 'Z'.ord
          CHANGES_DOWNCASE
        elsif 'a'.ord <= byte <= 'z'.ord
          CHANGES_UPCASE
        else
          0_u8
        end
      end

      private def self.whitespace?(byte : UInt8) : Bool
        byte == ' '.ord || byte == '\t'.ord || byte == '\n'.ord || byte == '\r'.ord
      end
    end
  end
end
