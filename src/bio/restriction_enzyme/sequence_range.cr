require "./string_formatting"
require "./cut_range"

module Bio
  module RestrictionEnzyme
    # One fragment of a digest: its primary strand and its complementary
    # strand in the primary strand's columns (3' to 5'), with spaces where
    # one strand overhangs the other.
    #
    # `p_left`, `p_right`, `c_left`, and `c_right` are the zero-based
    # positions of each strand's first and last base in the cut sequence;
    # they are `nil` unless the analysis was asked for them (`view_ranges`),
    # and for a strand the fragment does not have.
    record Fragment, primary : String, complement : String, p_left : Int32? = nil, p_right : Int32? = nil,
      c_left : Int32? = nil, c_right : Int32? = nil

    # The fragments of a digest.
    #
    # `#primary` and `#complement` list the strands without overhang spaces,
    # sorted, as BioRuby does; index the fragments for them in sequence
    # order.
    struct Fragments
      include Indexable(Fragment)

      @fragments : Array(Fragment)

      def initialize(fragments : Enumerable(Fragment) = [] of Fragment)
        @fragments = fragments.to_a
      end

      def size : Int32
        @fragments.size
      end

      def unsafe_fetch(index : Int) : Fragment
        @fragments.unsafe_fetch(index)
      end

      # The primary strands, without spaces, sorted.
      def primary : Array(String)
        @fragments.map(&.primary.delete(' ')).sort!
      end

      # The complementary strands, without spaces, sorted.
      def complement : Array(String)
        @fragments.map(&.complement.delete(' ')).sort!
      end
    end

    # The cuts of a digest resolved to positions: vertical cuts across each
    # strand and horizontal breaks between the strands.
    #
    # A vertical cut at *i* is between bases *i* and *i + 1*; a horizontal cut
    # at *i* is a break between the strands before base *i*.
    # `#remove_incomplete_cuts` drops cuts that do not separate the two
    # strands. `#strands_for_display` draws the result.
    #
    # Unlike BioRuby's, `#dup` copies the cut lists, and circular sequences
    # are not supported (BioRuby has an unfinished `circular` flag).
    class CalculatedCuts
      # The number of positions, or `nil`.
      getter size : Int32?

      @vc_primary = [] of Int32
      @vc_complement = [] of Int32
      @hc_between_strands = [] of Int32

      def initialize(@size : Int32? = nil)
      end

      # Vertical cuts on the primary strand, sorted.
      def vc_primary : Array(Int32)
        @vc_primary.dup
      end

      # Vertical cuts on the complementary strand, sorted.
      def vc_complement : Array(Int32)
        @vc_complement.dup
      end

      # Horizontal cuts, sorted.
      def hc_between_strands : Array(Int32)
        @hc_between_strands.dup
      end

      def dup : self
        copy = CalculatedCuts.new(@size)
        copy.set_cuts(@vc_primary.dup, @vc_complement.dup, @hc_between_strands.dup)
        copy
      end

      # Adds the cuts of *cut_ranges*: each strand's cuts, and the horizontal
      # cuts between the leftmost and rightmost cut of a vertical range or
      # across a horizontal one.
      def add_cuts_from_cut_ranges(cut_ranges : Enumerable) : self
        primary = @vc_primary.dup
        complement = @vc_complement.dup
        between = @hc_between_strands.dup
        cut_ranges.each do |item|
          cut_range = item.as(CutRange)
          primary.concat({cut_range.p_cut_left, cut_range.p_cut_right}.compact_map(&.itself))
          complement.concat({cut_range.c_cut_left, cut_range.c_cut_right}.compact_map(&.itself))
          low, high = cut_range.min, cut_range.max
          case cut_range
          when VerticalCutRange
            ((low + 1)..high).each { |i| between << i } if low && high && low < high
          when HorizontalCutRange
            (cut_range.min..cut_range.max).each { |i| between << i }
          end
        end
        set_cuts(primary, complement, between)
        self
      end

      # Keeps only the cuts that separate the strands: a horizontal run must
      # start and end at vertical cuts, and a vertical cut must meet a kept
      # horizontal cut or a vertical cut on the other strand. *size* replaces
      # the size given to `.new`.
      #
      # Raises `ArgumentError` without a size, and `IndexError` for a
      # horizontal cut outside it.
      def remove_incomplete_cuts(size : Int32? = nil) : self
        @size = size if size
        last_index = (@size || raise ArgumentError.new("The size of the strands is unknown")) - 1
        vcuts = (@vc_primary + @vc_complement).to_set
        vcuts << -1 << last_index
        good = [] of Int32
        potential = [] of Int32
        @hc_between_strands.each do |hcut|
          raise IndexError.new("Horizontal cut #{hcut} is outside 0..#{last_index}") if hcut < -1 || hcut > last_index
          potential.clear if !potential.empty? && (hcut - potential.last).abs > 1
          if potential.empty?
            if vcuts.includes?(hcut) && vcuts.includes?(hcut - 1)
              good << hcut
            elsif vcuts.includes?(hcut - 1)
              potential << hcut
            end
          elsif vcuts.includes?(hcut)
            good.concat(potential)
            good << hcut
            potential.clear
          else
            potential << hcut
          end
        end
        good_set = good.to_set
        primary = complete(@vc_primary, @vc_complement, good_set)
        complement = complete(@vc_complement, primary, good_set)
        set_cuts(primary, complement, good)
        self
      end

      # Draws the strands and the cuts as three lines: the primary strand
      # with `|` at its cuts, the breaks between the strands (`-`, and `+`
      # under a vertical cut), and the complementary strand.
      #
      # The strands default to a digit ruler (`0123456789`, repeated) as long
      # as `#size`; *primary_cuts*, *complement_cuts*, and *between* replace
      # the calculated cuts.
      #
      # ```
      # cuts = Bio::RestrictionEnzyme::CalculatedCuts.new(6)
      # cuts.add_cuts_from_cut_ranges([Bio::RestrictionEnzyme::VerticalCutRange.new(0, nil, nil, 3)])
      # cuts.strands_for_display # => {"0|1 2 3 4 5", " +-----+   ", "0 1 2 3|4 5"}
      # ```
      def strands_for_display(primary : String? = nil, complement : String? = nil,
                              primary_cuts : Enumerable(Int32)? = nil, complement_cuts : Enumerable(Int32)? = nil,
                              between : Enumerable(Int32)? = nil) : {String, String, String}
        size = @size || raise ArgumentError.new("The size of the strands is unknown")
        top = with_bars(primary || CalculatedCuts.ruler(size), primary_cuts || @vc_primary)
        bottom = with_bars(complement || CalculatedCuts.ruler(size), complement_cuts || @vc_complement)
        gap = Array.new(size, ' ')
        (between || @hc_between_strands).each { |hcut| gap[hcut] = '-' if 0 <= hcut < size }
        spaced_top = StringFormatting.add_spacing(top, '|')
        spaced_bottom = StringFormatting.add_spacing(bottom, '|')
        {spaced_top, middle_line(spaced_top, spaced_bottom, gap.join), spaced_bottom}
      end

      # :nodoc:
      def self.ruler(size : Int32) : String
        String.new(size) do |buffer|
          size.times { |i| buffer[i] = '0'.ord.to_u8 + (i % 10) }
          {size, size}
        end
      end

      protected def set_cuts(primary : Array(Int32), complement : Array(Int32), between : Array(Int32)) : Nil
        @vc_primary = primary.uniq.sort!
        @vc_complement = complement.uniq.sort!
        @hc_between_strands = between.uniq.sort!
      end

      private def complete(cuts : Array(Int32), opposite : Array(Int32), good : Set(Int32)) : Array(Int32)
        opposite_set = opposite.to_set
        cuts.select { |cut| good.includes?(cut) || good.includes?(cut + 1) || opposite_set.includes?(cut) }
      end

      # The breaks between the strands, spaced like them: `+` under a cut on
      # either strand, and `-` joining breaks on both sides of a space.
      private def middle_line(top : String, bottom : String, gap : String) : String
        middle = StringFormatting.add_spacing(gap).chars
        top.size.times do |i|
          if top[i]? == '|' || bottom[i]? == '|'
            middle[i] = '+' if i < middle.size
          elsif i != 0 && middle[i - 1]? == '-' && middle[i + 1]? == '-'
            middle[i] = '-'
          end
        end
        middle.join
      end

      private def with_bars(strand : String, cuts : Enumerable(Int32)) : String
        chars = strand.chars
        cuts.to_a.sort!.reverse_each { |cut| chars.insert(cut + 1, '|') }
        chars.join
      end
    end

    # A stretch of double-stranded sequence and the cut ranges added to it,
    # which `#fragments` turns into the pieces they separate.
    #
    # ```
    # range = Bio::RestrictionEnzyme::SequenceRange.new(0, 5)
    # range.add_cut_range(0, nil, nil, 3)
    # range.add_cut_range(nil, 2, nil, nil)
    # range.fragments.for_display.map { |f| {f.primary, f.complement} }
    # # => [{"0   ", "0123"}, {"12", "  "}, {"345", " 45"}]
    # ```
    #
    # Positions are zero-based. `p_left`/`p_right` bound the primary strand
    # and `c_left`/`c_right` the complementary one; either may be `nil` but
    # not both on one side.
    class SequenceRange
      # The primary and complementary bins of one fragment: the positions of
      # each strand in it.
      struct Fragment
        getter primary_bin : Array(Int32)
        getter complement_bin : Array(Int32)

        def initialize(@primary_bin : Array(Int32), @complement_bin : Array(Int32))
        end

        # The fragment's strands taken from *primary* and *complement*, with
        # spaces where a strand has no base, and its bounds.
        def for_display(primary : String, complement : String) : RestrictionEnzyme::Fragment
          top = @primary_bin.to_set
          bottom = @complement_bin.to_set
          positions = (top | bottom).to_a.sort!
          p_text = String.build(positions.size) { |io| positions.each { |i| io << (top.includes?(i) ? primary.byte_at(i).chr : ' ') } }
          c_text = String.build(positions.size) { |io| positions.each { |i| io << (bottom.includes?(i) ? complement.byte_at(i).chr : ' ') } }
          RestrictionEnzyme::Fragment.new(p_text, c_text, @primary_bin.first?, @primary_bin.last?,
            @complement_bin.first?, @complement_bin.last?)
        end
      end

      # The fragments of a `SequenceRange`, in order along the sequence.
      struct Fragments
        include Indexable(Fragment)

        # The text `#for_display` takes the primary strand from by default.
        getter primary : String
        # The text `#for_display` takes the complementary strand from by
        # default.
        getter complement : String

        @fragments : Array(Fragment)

        def initialize(@primary : String, @complement : String, fragments : Enumerable(Fragment))
          @fragments = fragments.to_a
        end

        def size : Int32
          @fragments.size
        end

        def unsafe_fetch(index : Int) : Fragment
          @fragments.unsafe_fetch(index)
        end

        # Each fragment's strands taken from *primary* and *complement* (by
        # default `#primary` and `#complement`).
        def for_display(primary : String? = nil, complement : String? = nil) : Array(RestrictionEnzyme::Fragment)
          @fragments.map(&.for_display(primary || @primary, complement || @complement))
        end
      end

      getter p_left : Int32?
      getter p_right : Int32?
      getter c_left : Int32?
      getter c_right : Int32?
      # The leftmost position of either strand.
      getter left : Int32
      # The rightmost position of either strand.
      getter right : Int32
      # The number of positions from `#left` to `#right`.
      getter size : Int32

      @cut_ranges = [] of CutRange

      # Raises `ArgumentError` if both left or both right bounds are `nil`, or
      # a strand's left bound is greater than its right.
      def initialize(@p_left : Int32? = nil, @p_right : Int32? = nil, @c_left : Int32? = nil,
                     @c_right : Int32? = nil)
        raise ArgumentError.new("Neither strand has a left bound") if @p_left.nil? && @c_left.nil?
        raise ArgumentError.new("Neither strand has a right bound") if @p_right.nil? && @c_right.nil?
        {@p_left, @c_left}.zip({@p_right, @c_right}) do |low, high|
          if low && high && low > high
            raise ArgumentError.new("Left bound #{low} is greater than right bound #{high}")
          end
        end
        @left = {@p_left, @c_left}.compact_map(&.itself).min
        @right = {@p_right, @c_right}.compact_map(&.itself).max
        @size = @right - @left + 1
      end

      # The cut ranges added so far.
      def cut_ranges : CutRanges
        CutRanges.new(@cut_ranges)
      end

      # Adds a `VerticalCutRange` with the cuts given. Raises `IndexError` for
      # a cut outside `#left` to `#right`.
      def add_cut_range(p_cut_left : Int32? = nil, p_cut_right : Int32? = nil, c_cut_left : Int32? = nil,
                        c_cut_right : Int32? = nil) : Nil
        {p_cut_left, p_cut_right, c_cut_left, c_cut_right}.each do |cut|
          next unless cut
          raise IndexError.new("Cut #{cut} is outside #{@left}..#{@right}") unless @left <= cut <= @right
        end
        @cut_ranges << VerticalCutRange.new(p_cut_left, p_cut_right, c_cut_left, c_cut_right)
      end

      # Adds *cut_range*.
      def add_cut_range(cut_range : CutRange) : Nil
        @cut_ranges << cut_range
      end

      # Adds each of *cut_ranges*.
      def add_cut_ranges(cut_ranges : Enumerable) : Nil
        cut_ranges.each { |cut_range| add_cut_range(cut_range.as(CutRange)) }
      end

      # Adds a `HorizontalCutRange`.
      def add_horizontal_cut_range(left : Int32, right : Int32 = left) : Nil
        @cut_ranges << HorizontalCutRange.new(left, right)
      end

      # The fragments the cut ranges separate, after removing incomplete cuts,
      # in order along the sequence. Their default text is a digit ruler.
      def fragments : Fragments
        cuts = CalculatedCuts.new(@size)
        cuts.add_cuts_from_cut_ranges(@cut_ranges)
        cuts.remove_incomplete_cuts
        ruler = CalculatedCuts.ruler(@size)
        Fragments.new(ruler, ruler, bins(cuts))
      end

      # Assigns each position of each strand to a bin, starting a new bin
      # after each cut and merging the strands' bins again where they are not
      # separated by a horizontal cut. Bins are numbered in order; bin -1
      # holds the position before the sequence and is dropped.
      private def bins(cuts : CalculatedCuts) : Array(Fragment)
        p_cut = cuts.vc_primary.to_set << -1
        c_cut = cuts.vc_complement.to_set << -1
        h_cut = cuts.hc_between_strands.to_set
        unique_id = -1
        p_bin = c_bin = unique_id
        bins = {unique_id => {[] of Int32, [] of Int32}}
        (-1..@size - 1).each do |position|
          if p_bin != c_bin && !h_cut.includes?(position)
            low, high = {p_bin, c_bin}.minmax
            bins.delete(high)
            p_bin = c_bin = low
          end
          bins[p_bin][0] << position
          bins[c_bin][1] << position
          if p_cut.includes?(position)
            p_bin = (unique_id += 1)
            bins[p_bin] = {[] of Int32, [] of Int32}
          end
          if c_cut.includes?(position)
            c_bin = (unique_id += 1)
            bins[c_bin] = {[] of Int32, [] of Int32}
          end
        end
        bins.delete(-1)
        bins.to_a.sort_by!(&.[0]).map { |(_, (primary, complement))| Fragment.new(primary, complement) }
      end
    end
  end
end
