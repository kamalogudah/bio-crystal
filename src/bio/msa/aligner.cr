require "./substitution_matrix"

module Bio
  module MSA
    # Scores and gap penalties of an alignment.
    #
    # A gap of *k* columns costs `gap_open + (k - 1) * gap_extend`: the first
    # gap column pays `gap_open`, each further one `gap_extend`. Penalties are
    # given as non-negative numbers and subtracted. A gap in one sequence
    # directly followed by a gap in the other is two gaps, each paying
    # `gap_open`. End gaps are charged like any other.
    struct Scoring
      getter matrix : SubstitutionMatrix
      getter gap_open : Float64
      getter gap_extend : Float64

      # Raises `ArgumentError` unless both penalties are finite and
      # `0 <= gap_extend <= gap_open`.
      def initialize(@matrix : SubstitutionMatrix, @gap_open : Float64 = 10.0, @gap_extend : Float64 = 1.0)
        unless @gap_open.finite? && @gap_extend.finite? && 0 <= @gap_extend && @gap_extend <= @gap_open
          raise ArgumentError.new("Gap penalties must satisfy 0 <= gap_extend <= gap_open (got #{@gap_open}, #{@gap_extend})")
        end
      end

      # Match 5, mismatch -4 over `ACGTU`, anything else (such as `N`) 0; gaps 8 and 2.
      def self.nucleotide : Scoring
        symbols = "ACGTU".chars
        scores = Array(Float64).new(25) { |index| index // 5 == index % 5 ? 5.0 : -4.0 }
        # T and U are the same base.
        scores[3 * 5 + 4] = scores[4 * 5 + 3] = 5.0
        new(SubstitutionMatrix.new(symbols, scores), 8.0, 2.0)
      end

      # The cost of a gap of *length* columns (`0` for no gap).
      def gap_cost(length : Int32) : Float64
        length <= 0 ? 0.0 : @gap_open + (length - 1) * @gap_extend
      end
    end

    # A fixed, gap-free match of `length` residues of the first sequence
    # starting at `a` with the second starting at `b`.
    record Anchor, a : Int32, b : Int32, length : Int32

    # One step of a pairwise alignment.
    enum Op : UInt8
      # A column pairing a residue (column) of each side.
      Pair = 0
      # A column of the first side against a gap.
      GapB = 1
      # A column of the second side against a gap.
      GapA = 2
    end

    # A group of aligned rows. A single sequence is a profile of one row.
    class Profile
      GAP = '-'.ord.to_u8

      getter rows : Array(Bytes)
      # The input position of each row, in the same order.
      getter ids : Array(Int32)
      getter length : Int32

      def initialize(@rows : Array(Bytes), @ids : Array(Int32))
        raise ArgumentError.new("A profile needs rows") if @rows.empty?
        @length = @rows.first.size
        raise ArgumentError.new("Rows of a profile must have the same length") unless @rows.all?(&.size.==(@length))
      end

      def self.single(id : Int32, residues : String) : Profile
        new([residues.to_slice.dup], [id])
      end

      def size : Int32
        @rows.size
      end

      # The profile with columns that are gaps in every row removed.
      def without_empty_columns : Profile
        keep = (0...@length).select { |column| @rows.any? { |row| row[column] != GAP } }
        return self if keep.size == @length
        Profile.new(@rows.map { |row| Bytes.new(keep.size) { |index| row[keep[index]] } }, @ids)
      end

      # The most common residue of each column, upper-cased; the first of any
      # tie by byte value. Columns of gaps (none after `#without_empty_columns`)
      # read `-`.
      def consensus : String
        String.build do |io|
          @length.times do |column|
            counts = Hash(UInt8, Int32).new(0)
            @rows.each { |row| counts[row[column].unsafe_chr.upcase.ord.to_u8] += 1 unless row[column] == GAP }
            best = counts.to_a.sort_by { |(byte, count)| {-count, byte} }.first?
            io << (best ? best[0].unsafe_chr : '-')
          end
        end
      end

      # This profile and *other* joined along *ops* (which must consume exactly
      # `length` columns of this one and `other.length` of the other): the
      # rows of this profile first.
      def merge(other : Profile, ops : Array(UInt8)) : Profile
        width = ops.size
        mine = @rows.map { Bytes.new(width, GAP) }
        theirs = other.rows.map { Bytes.new(width, GAP) }
        i = 0
        j = 0
        ops.each_with_index do |op, column|
          if op != Op::GapA.value
            @rows.each_with_index { |row, index| mine[index][column] = row[i] }
            i += 1
          end
          if op != Op::GapB.value
            other.rows.each_with_index { |row, index| theirs[index][column] = row[j] }
            j += 1
          end
        end
        unless i == @length && j == other.length
          raise ArgumentError.new("Alignment of #{i} and #{j} columns does not fit profiles of #{@length} and #{other.length}")
        end
        Profile.new(mine + theirs, @ids + other.ids)
      end
    end

    # Pairwise alignment of two profiles by dynamic programming.
    #
    # The score of a column of one profile against a column of the other is
    # the **average of the matrix score over all pairs of rows**: the sum, over
    # each residue in the first column and each residue in the second, of
    # `matrix[a, b]`, divided by `rows_a * rows_b`. A gap in a row adds
    # nothing to the sum but still counts in the divisor, so gappy columns
    # score closer to zero. For two single sequences this is exactly the
    # matrix score. Gap penalties do not depend on the number of rows.
    #
    # Three ways to find the best alignment, all for the same global,
    # affine-gap score:
    #
    # * `#full` keeps one byte per cell for the traceback: `O(n·m)` memory.
    # * `#linear` is Hirschberg's divide and conquer with the affine-gap
    #   changes of Myers and Miller (1988): `O(n + m)` memory, twice the time.
    # * `#anchored` forces the given `Anchor`s into the alignment and aligns
    #   only the stretches between them, by either method.
    #
    # Ties are broken the same way every time (see the source of `#full`:
    # diagonal before gap), so the result for a given input never varies. The
    # three methods can differ from each other in which of several equally good
    # alignments they return, never in the score of the optimal one.
    class Aligner
      NEG = -Float64::INFINITY

      @starts_a : Array(Int32)
      @codes_a : Array(Int32)
      @counts_a : Array(Float64)
      @starts_b : Array(Int32)
      @codes_b : Array(Int32)
      @counts_b : Array(Float64)
      @inv : Float64
      @matrix : SubstitutionMatrix
      @open : Float64
      @ext : Float64
      # Buffers for the linear-memory sweeps.
      @cc : Array(Float64)
      @dd : Array(Float64)
      @rr : Array(Float64)
      @ss : Array(Float64)

      getter a : Profile
      getter b : Profile

      def initialize(@a : Profile, @b : Profile, scoring : Scoring)
        @matrix = scoring.matrix
        @open = scoring.gap_open
        @ext = scoring.gap_extend
        @starts_a, @codes_a, @counts_a = compress(@a)
        @starts_b, @codes_b, @counts_b = compress(@b)
        @inv = 1.0 / (@a.size * @b.size)
        width = @b.length + 1
        @cc = Array(Float64).new(width, 0.0)
        @dd = Array(Float64).new(width, 0.0)
        @rr = Array(Float64).new(width, 0.0)
        @ss = Array(Float64).new(width, 0.0)
      end

      # Column *i* of the first profile against column *j* of the second.
      @[AlwaysInline]
      def score(i : Int32, j : Int32) : Float64
        sum = 0.0
        pa = @starts_a.unsafe_fetch(i)
        ea = @starts_a.unsafe_fetch(i + 1)
        pb0 = @starts_b.unsafe_fetch(j)
        eb = @starts_b.unsafe_fetch(j + 1)
        while pa < ea
          code = @codes_a.unsafe_fetch(pa)
          weight = @counts_a.unsafe_fetch(pa)
          pb = pb0
          while pb < eb
            sum += weight * @counts_b.unsafe_fetch(pb) * @matrix.score(code, @codes_b.unsafe_fetch(pb))
            pb += 1
          end
          pa += 1
        end
        sum * @inv
      end

      # Sparse columns: for each, the matrix codes of its residues and how
      # many rows have each, in code order.
      private def compress(profile : Profile) : {Array(Int32), Array(Int32), Array(Float64)}
        starts = [0]
        codes = [] of Int32
        counts = [] of Float64
        profile.length.times do |column|
          tally = {} of Int32 => Int32
          profile.rows.each do |row|
            next if row[column] == Profile::GAP
            code = @matrix.code(row[column].unsafe_chr)
            tally[code] = (tally[code]? || 0) + 1
          end
          tally.keys.sort!.each do |code|
            codes << code
            counts << tally[code].to_f
          end
          starts << codes.size
        end
        {starts, codes, counts}
      end

      # The best global alignment by full dynamic programming: its steps and
      # its score.
      def full : {Array(UInt8), Float64}
        ops = [] of UInt8
        full(0, @a.length, 0, @b.length, ops)
        {ops, score_of(ops)}
      end

      # The best global alignment in linear memory.
      def linear : {Array(UInt8), Float64}
        ops = [] of UInt8
        diff(0, @a.length, 0, @b.length, @open - @ext, @open - @ext, ops)
        {ops, score_of(ops)}
      end

      # An alignment that contains every anchor, with the stretches between
      # them (and before the first and after the last) aligned optimally by
      # `#linear` when *linear* is true and by `#full` otherwise. Anchors must
      # be in increasing order on both profiles without overlapping, and inside
      # them; otherwise `ArgumentError`. The anchored columns are paired whether
      # or not that scores well.
      def anchored(anchors : Array(Anchor), *, linear : Bool = false) : {Array(UInt8), Float64}
        ops = [] of UInt8
        i = 0
        j = 0
        anchors.each do |anchor|
          unless anchor.length > 0 && anchor.a >= i && anchor.b >= j &&
                 anchor.a + anchor.length <= @a.length && anchor.b + anchor.length <= @b.length
            raise ArgumentError.new("Anchor #{anchor} is out of order, overlaps another, or leaves the sequences")
          end
          segment(i, anchor.a, j, anchor.b, ops, linear)
          anchor.length.times { ops << Op::Pair.value }
          i = anchor.a + anchor.length
          j = anchor.b + anchor.length
        end
        segment(i, @a.length, j, @b.length, ops, linear)
        {ops, score_of(ops)}
      end

      # The score of *ops* as an alignment of the two profiles, recomputed
      # from the columns.
      def score_of(ops : Array(UInt8)) : Float64
        total = 0.0
        previous = 255_u8
        i = 0
        j = 0
        ops.each do |op|
          case op
          when Op::Pair.value
            total += score(i, j)
            i += 1
            j += 1
          when Op::GapB.value
            total -= previous == op ? @ext : @open
            i += 1
          else
            total -= previous == op ? @ext : @open
            j += 1
          end
          previous = op
        end
        total
      end

      private def segment(a0 : Int32, a1 : Int32, b0 : Int32, b1 : Int32, ops : Array(UInt8), linear : Bool) : Nil
        if linear
          diff(a0, a1, b0, b1, @open - @ext, @open - @ext, ops)
        else
          full(a0, a1, b0, b1, ops)
        end
      end

      # Full-memory Gotoh over rows `a0...a1` and columns `b0...b1`. Three
      # states: 0 paired, 1 gap in the second (first advances), 2 gap in the
      # first. `ptr` keeps the predecessor state of each state of each cell
      # in two bits each. Ties go to the lowest state number.
      private def full(a0 : Int32, a1 : Int32, b0 : Int32, b1 : Int32, ops : Array(UInt8)) : Nil
        n = a1 - a0
        m = b1 - b0
        if m == 0
          n.times { ops << Op::GapB.value }
          return
        elsif n == 0
          m.times { ops << Op::GapA.value }
          return
        end
        width = m + 1
        ptr = Bytes.new((n + 1) * width)
        pm = Array(Float64).new(width, NEG)
        px = Array(Float64).new(width, NEG)
        py = Array(Float64).new(width, NEG)
        cm = Array(Float64).new(width, NEG)
        cx = Array(Float64).new(width, NEG)
        cy = Array(Float64).new(width, NEG)
        pm[0] = 0.0
        (1..m).each do |j|
          py[j] = -(@open + (j - 1) * @ext)
          ptr[j] = ((j == 1 ? 0 : 2) << 4).to_u8
        end
        (1..n).each do |i|
          cm[0] = NEG
          cy[0] = NEG
          cx[0] = -(@open + (i - 1) * @ext)
          ptr[i * width] = ((i == 1 ? 0 : 1) << 2).to_u8
          (1..m).each do |j|
            # Paired: from the diagonal.
            best, from = best_of(pm[j - 1], px[j - 1], py[j - 1])
            cm[j] = best + score(a0 + i - 1, b0 + j - 1)
            bits = from

            # Gap in the second sequence: from the row above.
            best, from = best_of(pm[j] - @open, px[j] - @ext, py[j] - @open)
            cx[j] = best
            bits |= from << 2

            # Gap in the first sequence: from the cell to the left.
            best, from = best_of(cm[j - 1] - @open, cx[j - 1] - @open, cy[j - 1] - @ext)
            cy[j] = best
            bits |= from << 4
            ptr[i * width + j] = bits.to_u8
          end
          pm, cm = cm, pm
          px, cx = cx, px
          py, cy = cy, py
        end
        # After the last swap the final row is in pm/px/py.
        _, state = best_of(pm[m], px[m], py[m])
        trace(ptr, width, n, m, state, ops)
      end

      # The largest of three scores and its position; the first of equals.
      @[AlwaysInline]
      private def best_of(first : Float64, second : Float64, third : Float64) : {Float64, Int32}
        if second > first
          third > second ? {third, 2} : {second, 1}
        else
          third > first ? {third, 2} : {first, 0}
        end
      end

      # Walks the predecessor bits of *ptr* back from cell (*n*, *m*) in
      # *state* and appends the steps, first to last, to *ops*.
      private def trace(ptr : Bytes, width : Int32, n : Int32, m : Int32, state : Int32, ops : Array(UInt8)) : Nil
        reversed = [] of UInt8
        i = n
        j = m
        while i > 0 || j > 0
          before = (ptr[i * width + j] >> (state * 2)) & 3
          case state
          when 0
            reversed << Op::Pair.value
            i -= 1
            j -= 1
          when 1
            reversed << Op::GapB.value
            i -= 1
          else
            reversed << Op::GapA.value
            j -= 1
          end
          state = before.to_i
        end
        reversed.reverse_each { |op| ops << op }
      end

      # Hirschberg's method with the affine-gap corrections of Myers and
      # Miller. `tb` and `te` are the extra cost of opening a gap that
      # starts at the top / ends at the bottom of the rectangle: `g = open -
      # extend` normally, `0` when the neighboring rectangle's gap continues.
      private def diff(a0 : Int32, a1 : Int32, b0 : Int32, b1 : Int32, tb : Float64, te : Float64,
                       ops : Array(UInt8)) : Nil
        m = a1 - a0
        n = b1 - b0
        g = @open - @ext
        if n == 0
          m.times { ops << Op::GapB.value }
          return
        elsif m == 0
          n.times { ops << Op::GapA.value }
          return
        elsif m == 1
          one_row(a0, b0, b1, tb, te, ops)
          return
        end

        mid = a0 + m // 2
        sweep(a0, mid, b0, b1, tb, false, @cc, @dd)
        sweep(mid, a1, b0, b1, te, true, @rr, @ss)
        best = NEG
        split = 0
        spanning = false
        (0..n).each do |j|
          through = @cc[j] + @rr[n - j]
          if through > best
            best = through
            split = j
            spanning = false
          end
          across = @dd[j] + @ss[n - j] + g
          if across > best
            best = across
            split = j
            spanning = true
          end
        end

        if spanning
          diff(a0, mid - 1, b0, b0 + split, tb, 0.0, ops)
          2.times { ops << Op::GapB.value }
          diff(mid + 1, a1, b0 + split, b1, 0.0, te, ops)
        else
          diff(a0, mid, b0, b0 + split, tb, g, ops)
          diff(mid, a1, b0 + split, b1, g, te, ops)
        end
      end

      # One row against `b0...b1` (at least one column).
      private def one_row(a0 : Int32, b0 : Int32, b1 : Int32, tb : Float64, te : Float64, ops : Array(UInt8)) : Nil
        n = b1 - b0
        g = @open - @ext
        best = NEG
        at = 0
        (1..n).each do |j|
          value = -gap(j - 1, g) - gap(n - j, g) + score(a0, b0 + j - 1)
          if value > best
            best = value
            at = j
          end
        end
        # The row against a gap, with the insertions beside it; its opening
        # is free where the neighboring rectangle already has a gap.
        if -(Math.min(tb, te) + @ext) - gap(n, g) > best
          if tb <= te
            ops << Op::GapB.value
            n.times { ops << Op::GapA.value }
          else
            n.times { ops << Op::GapA.value }
            ops << Op::GapB.value
          end
        else
          (at - 1).times { ops << Op::GapA.value }
          ops << Op::Pair.value
          (n - at).times { ops << Op::GapA.value }
        end
      end

      private def gap(length : Int32, g : Float64) : Float64
        length == 0 ? 0.0 : g + @ext * length
      end

      # Scores of the best alignments of rows `a0...a1` with each prefix of
      # `b0...b1` (suffix, if *reversed*, reading both backwards): `cc[j]`
      # ends anywhere, `dd[j]` ends in a gap in the second sequence.
      private def sweep(a0 : Int32, a1 : Int32, b0 : Int32, b1 : Int32, tb : Float64, reversed : Bool,
                        cc : Array(Float64), dd : Array(Float64)) : Nil
        g = @open - @ext
        h = @ext
        n = b1 - b0
        rows = a1 - a0
        cc[0] = 0.0
        t = -g
        (1..n).each do |j|
          t -= h
          cc[j] = t
          dd[j] = t - g
        end
        t = -tb
        (1..rows).each do |i|
          ai = reversed ? a1 - i : a0 + i - 1
          s = cc[0]
          t -= h
          c = t
          cc[0] = c
          e = t - g
          (1..n).each do |j|
            bj = reversed ? b1 - j : b0 + j - 1
            e = Math.max(e, c - g) - h
            d = Math.max(dd[j], cc[j] - g) - h
            c = Math.max(Math.max(d, e), s + score(ai, bj))
            s = cc[j]
            cc[j] = c
            dd[j] = d
          end
        end
        dd[0] = cc[0]
      end
    end

    # Finding anchors for `Aligner#anchored`.
    module Anchors
      # Matches of *k* residues that occur exactly once in each of *a* and *b*
      # (compared in upper case), kept if they can be put in increasing order
      # on both (the longest such chain), with matches on the same diagonal
      # that touch or overlap merged. The anchors do not overlap and are in
      # order. Empty if either text is shorter than *k*. The same texts always
      # give the same anchors.
      def self.find(a : String, b : String, k : Int32 = 8) : Array(Anchor)
        raise ArgumentError.new("k must be positive") unless k > 0
        a = a.upcase
        b = b.upcase
        return [] of Anchor if a.size < k || b.size < k
        in_a = unique_kmers(a, k)
        in_b = unique_kmers(b, k)
        hits = [] of {Int32, Int32}
        in_a.each { |kmer, start| (other = in_b[kmer]?) && hits << {start, other} }
        hits.sort_by!(&.[0])
        chain(hits).try { |picked| merge(picked, k) } || [] of Anchor
      end

      # K-mers that occur once, mapped to their start; repeated ones are
      # marked by `-1` and dropped.
      private def self.unique_kmers(text : String, k : Int32) : Hash(String, Int32)
        seen = {} of String => Int32
        (0..text.size - k).each do |start|
          kmer = text[start, k]
          seen[kmer] = seen.has_key?(kmer) ? -1 : start
        end
        seen.reject! { |_, start| start < 0 }
      end

      # The longest strictly increasing run of the second coordinate (the
      # first coordinates are already distinct and increasing).
      private def self.chain(hits : Array({Int32, Int32})) : Array({Int32, Int32})?
        return if hits.empty?
        tails = [] of Int32
        previous = Array(Int32).new(hits.size, -1)
        hits.each_with_index do |hit, index|
          slot = tails.bsearch_index { |tail| hits[tail][1] >= hit[1] } || tails.size
          previous[index] = tails[slot - 1] if slot > 0
          slot == tails.size ? tails << index : (tails[slot] = index)
        end
        picked = [] of {Int32, Int32}
        at = tails.last
        while at >= 0
          picked << hits[at]
          at = previous[at]
        end
        picked.reverse!
      end

      private def self.merge(picked : Array({Int32, Int32}), k : Int32) : Array(Anchor)
        anchors = [] of Anchor
        picked.each do |(a, b)|
          if last = anchors.last?
            if a - last.a == b - last.b && a <= last.a + last.length
              anchors[-1] = Anchor.new(last.a, last.b, a + k - last.a)
              next
            elsif a < last.a + last.length || b < last.b + last.length
              next
            end
          end
          anchors << Anchor.new(a, b, k)
        end
        anchors
      end
    end
  end
end
