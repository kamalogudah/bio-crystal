module Bio
  module RestrictionEnzyme
    # Where a cut separates the two strands of a `SequenceRange`. Positions
    # are zero-based; a cut at *i* is between bases *i* and *i + 1*.
    abstract struct CutRange
      # The cut after *p_cut_left* on the primary strand, or `nil`.
      abstract def p_cut_left : Int32?
      # A second cut on the primary strand, or `nil`.
      abstract def p_cut_right : Int32?
      # The cut on the complementary strand, or `nil`.
      abstract def c_cut_left : Int32?
      # A second cut on the complementary strand, or `nil`.
      abstract def c_cut_right : Int32?
      # The lowest position the range covers, or `nil`.
      abstract def min : Int32?
      # The highest position the range covers, or `nil`.
      abstract def max : Int32?

      # Returns `true` if *position* is from `#min` to `#max`.
      def includes?(position : Int32) : Bool
        low, high = min, max
        !!(low && high && low <= position <= high)
      end
    end

    # Up to two cuts on each strand, joined by the break between the strands
    # from the leftmost to the rightmost cut. An enzyme's action at one site
    # is a `VerticalCutRange` per cut pair.
    struct VerticalCutRange < CutRange
      getter p_cut_left : Int32?
      getter p_cut_right : Int32?
      getter c_cut_left : Int32?
      getter c_cut_right : Int32?
      getter min : Int32?
      getter max : Int32?

      def initialize(@p_cut_left : Int32? = nil, @p_cut_right : Int32? = nil, @c_cut_left : Int32? = nil,
                     @c_cut_right : Int32? = nil)
        cuts = {@p_cut_left, @c_cut_left, @p_cut_right, @c_cut_right}.compact_map(&.itself)
        @min = cuts.min?
        @max = cuts.max?
      end

      # `#min..#max`, or `nil` without cuts.
      def range : ::Range(Int32, Int32)?
        low, high = @min, @max
        low && high ? low..high : nil
      end
    end

    # A break between the strands from *left* to *right* with no cut across
    # either strand. Raises `ArgumentError` if *left* is greater than *right*.
    struct HorizontalCutRange < CutRange
      getter min : Int32
      getter max : Int32

      def initialize(left : Int32, right : Int32 = left)
        raise ArgumentError.new("Left #{left} is greater than right #{right}") if left > right
        @min = left
        @max = right
      end

      # The positions where the strands are apart.
      def hcuts : ::Range(Int32, Int32)
        @min..@max
      end

      def p_cut_left : Int32?
        nil
      end

      def p_cut_right : Int32?
        nil
      end

      def c_cut_left : Int32?
        nil
      end

      def c_cut_right : Int32?
        nil
      end
    end

    # A list of `CutRange`s.
    struct CutRanges
      include Indexable(CutRange)

      @ranges : Array(CutRange)

      # Takes any `Enumerable` of `CutRange`s, such as an
      # `Array(VerticalCutRange)`.
      def initialize(ranges : Enumerable = [] of CutRange)
        @ranges = ranges.map(&.as(CutRange)).to_a
      end

      def size : Int32
        @ranges.size
      end

      def unsafe_fetch(index : Int) : CutRange
        @ranges.unsafe_fetch(index)
      end

      # The lowest position of any range, or `nil`.
      def min : Int32?
        @ranges.compact_map(&.min).min?
      end

      # The highest position of any range, or `nil`.
      def max : Int32?
        @ranges.compact_map(&.max).max?
      end

      # Returns `true` if any range includes *position*.
      def includes?(position : Int32) : Bool
        @ranges.any?(&.includes?(position))
      end

      # The lowest position of the vertical ranges, or `nil`.
      def min_vertical : Int32?
        @ranges.compact_map { |range| range.min if range.is_a?(VerticalCutRange) }.min?
      end

      # The highest position of the vertical ranges, or `nil`.
      def max_vertical : Int32?
        @ranges.compact_map { |range| range.max if range.is_a?(VerticalCutRange) }.max?
      end
    end
  end
end
