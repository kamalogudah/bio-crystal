require "./entities"
require "./superposition"
require "./alignment"

module Bio::Structure
  # Pairwise structure alignment by Combinatorial Extension (Shindyalov &
  # Bourne, 1998) and its circular-permutation extension CE-CP (Bliven et al.,
  # 2015), on CA atoms.
  #
  # ```
  # r = Bio::Structure::CEAlign.align(chain_a_cas, chain_b_cas)
  # r.pairs                       # => [{i, j}, …] indices into the two arrays
  # r.rmsd                        # after superposing the aligned CAs (Å)
  # r.z_score                     # CE statistical Z-score
  # r.tm_score                    # Zhang–Skolnick TM-score
  # r.transform.apply(point_of_b) # moves b onto a
  #
  # # Circular permutation detection (CE-CP)
  # cp = Bio::Structure::CEAlign.align_cp(chain_a_cas, chain_b_cas)
  # cp.circular_permutation? # => true when blocks wrap across termini
  # cp.blocks.size           # => 2 for a circular permutation
  # ```
  #
  # ## Algorithm
  #
  # 1. Intra-chain CA distance matrices.
  # 2. Aligned fragment pairs (AFPs): every pair of *window*-residue
  #    fragments whose internal distances differ by less than `d0` (3 Å) on
  #    average.
  # 3. Paths: from each AFP, extend with the AFP (gap up to *max_gap* in one
  #    chain) whose distances to the last three AFPs of the path differ least,
  #    as long as that mean stays under `d1` (4 Å). Ties are broken
  #    deterministically by lower mean distance difference, then earlier
  #    fragment indices `(i0, j0)`.
  # 4. Refinement: alternate Kabsch superposition and semi-global dynamic
  #    programming on superposed CA distances (score `1/(1+(d/d_scale)²)`,
  #    dropping pairs beyond 5 Å) while alignment quality improves.
  # 5. For CE-CP (`align_cp` or `circular_permutation: true`), the second chain
  #    is duplicated (`B + B`), AFPs straddling the artificial junction are
  #    disallowed, paths are constrained to span at most `b.size` residues in
  #    `B + B` so no residue of `B` is used twice, and the resulting pairs are
  #    unwrapped into one sequential block or two circularly permuted blocks
  #    sharing one rigid-body superposition.
  #
  # Raises `ArgumentError` if either chain has fewer than *window* CA atoms or
  # if *window* < 3. Returns an empty alignment (rmsd 0) when no AFP is found.
  module CEAlign
    struct Result
      getter pairs : Array({Int32, Int32})
      getter rmsd : Float64
      getter transform : Transform
      getter blocks : Array(AlignmentBlock)
      getter z_score : Float64
      getter tm_score : Float64
      getter identity : Float64
      getter similarity : Float64
      getter? circular_permutation : Bool

      def initialize(@pairs : Array({Int32, Int32}), @rmsd : Float64, @transform : Transform,
                     @blocks : Array(AlignmentBlock) = [] of AlignmentBlock,
                     @z_score : Float64 = 0.0, @tm_score : Float64 = 0.0,
                     @identity : Float64 = 0.0, @similarity : Float64 = 0.0,
                     @circular_permutation : Bool = false)
      end

      def size : Int32
        @pairs.size
      end

      def empty? : Bool
        @pairs.empty?
      end

      # Wraps this CE / CE-CP result as an `AFPChain` for XML or text export.
      def to_afp_chain(name1 : String, name2 : String, a : Array(Atom), b : Array(Atom)) : AFPChain
        method = @circular_permutation ? "CE-CP" : "CE"
        AFPChain.new(
          algorithm: method,
          name1: name1,
          name2: name2,
          atoms1: a,
          atoms2: b,
          blocks: @blocks,
          opt_rmsd: @rmsd,
          chain_rmsd: @rmsd,
          align_score: @z_score,
          probability: @z_score > 0.0 ? Math.erfc(@z_score / Math.sqrt(2.0)) : 1.0,
          z_score: @z_score,
          twists: 0,
          circular_permutation: @circular_permutation,
        )
      end
    end

    def self.align(a : Array(Atom), b : Array(Atom), *, window : Int32 = 8, max_gap : Int32 = 30,
                   d0 : Float64 = 3.0, d1 : Float64 = 4.0, refine : Bool = true,
                   circular_permutation : Bool = false, min_cp_length : Int32 = 5) : Result
      raise ArgumentError.new("window must be at least 3") if window < 3
      raise ArgumentError.new("max_gap must not be negative") if max_gap < 0
      raise ArgumentError.new("min_cp_length must be at least 1") if min_cp_length < 1
      if a.size < window || b.size < window
        raise ArgumentError.new("Both chains need at least #{window} CA atoms (got #{a.size} and #{b.size})")
      end
      pa = a.map(&.coord)
      pb = b.map(&.coord)

      if circular_permutation
        align_cp_internal(a, b, pa, pb, window, max_gap, d0, d1, refine, min_cp_length)
      else
        align_sequential(a, b, pa, pb, window, max_gap, d0, d1, refine)
      end
    end

    # Convenience entry point for CE-CP (circular permutation detection).
    def self.align_cp(a : Array(Atom), b : Array(Atom), *, window : Int32 = 8, max_gap : Int32 = 30,
                      d0 : Float64 = 3.0, d1 : Float64 = 4.0, refine : Bool = true,
                      min_cp_length : Int32 = 5) : Result
      align(a, b, window: window, max_gap: max_gap, d0: d0, d1: d1, refine: refine,
        circular_permutation: true, min_cp_length: min_cp_length)
    end

    private def self.align_sequential(a : Array(Atom), b : Array(Atom), pa : Array(Vec3), pb : Array(Vec3),
                                      window : Int32, max_gap : Int32, d0 : Float64, d1 : Float64,
                                      refine : Bool) : Result
      path = best_path(pa, pb, window, max_gap, d0, d1, seam: nil, max_b_span: nil)
      return Result.new([] of {Int32, Int32}, 0.0, Transform.identity) if path.empty?
      pairs = refine ? refine_pairs(pa, pb, path) : path
      build_result(a, b, pa, pb, [pairs], cp: false)
    end

    private def self.align_cp_internal(a : Array(Atom), b : Array(Atom), pa : Array(Vec3), pb : Array(Vec3),
                                       window : Int32, max_gap : Int32, d0 : Float64, d1 : Float64,
                                       refine : Bool, min_cp_length : Int32) : Result
      nb = pb.size
      pb2 = Array(Vec3).new(nb * 2)
      pb2.concat(pb)
      pb2.concat(pb)

      seq_res = align_sequential(a, b, pa, pb, window, max_gap, d0, d1, refine)

      cp_path = best_path(pa, pb2, window, max_gap, d0, d1, seam: nb, max_b_span: nb)
      return seq_res if cp_path.empty?

      cp_raw = refine ? refine_cp_pairs(pa, pb, pb2, cp_path) : cp_path
      cp_raw = enforce_b_span(pa, pb, cp_raw, nb)

      b0 = [] of {Int32, Int32}
      b1 = [] of {Int32, Int32}
      cp_raw.each do |(i, j_ext)|
        if j_ext < nb
          b0 << {i, j_ext}
        else
          b1 << {i, j_ext - nb}
        end
      end

      cp_res = if b0.size >= min_cp_length && b1.size >= min_cp_length
                 build_result(a, b, pa, pb, [b0, b1], cp: true)
               else
                 single = b0.size >= b1.size ? b0 : b1
                 build_result(a, b, pa, pb, [single], cp: false)
               end

      # Prefer CP result only if it improves structural alignment quality
      # (higher TM-score, or same TM-score with more aligned pairs).
      if cp_res.tm_score > seq_res.tm_score + 0.02 ||
         (cp_res.tm_score >= seq_res.tm_score - 0.005 && cp_res.size > seq_res.size + 2)
        cp_res
      else
        seq_res
      end
    end

    private def self.build_result(a : Array(Atom), b : Array(Atom), pa : Array(Vec3), pb : Array(Vec3),
                                  block_pairs : Array(Array({Int32, Int32})), *, cp : Bool) : Result
      non_empty = block_pairs.reject(&.empty?)
      all_pairs = [] of {Int32, Int32}
      non_empty.each { |bp| all_pairs.concat(bp) }
      return Result.new([] of {Int32, Int32}, 0.0, Transform.identity) if all_pairs.empty?

      rmsd = 0.0
      transform = Transform.identity
      if all_pairs.size >= 3
        sup = Superposition.kabsch(all_pairs.map { |(i, _)| pa[i] }, all_pairs.map { |(_, j)| pb[j] })
        rmsd = sup.rmsd
        transform = sup.transform
      end

      blocks = non_empty.map do |bp|
        b_rmsd = if bp.size >= 1
                   sum2 = bp.sum { |(i, j)| pa[i].distance2(transform.apply(pb[j])) }
                   Math.sqrt(sum2 / bp.size)
                 else
                   0.0
                 end
        AlignmentBlock.new(bp, b_rmsd, transform, bp.size.to_f64)
      end

      gaps = blocks.sum(&.gaps)
      z = AlignmentMetrics.ce_z_score(all_pairs.size, rmsd, gaps)
      tm = AlignmentMetrics.tm_score(pa, pb, all_pairs, transform, {pa.size, pb.size}.min)
      ident, sim = AlignmentMetrics.sequence_stats(a, b, all_pairs)
      Result.new(all_pairs, rmsd, transform, blocks, z, tm, ident, sim, cp && blocks.size > 1)
    end

    # Fragment-pair search state: flat distance matrices and the dissimilarity
    # of every aligned fragment pair, computed once.
    private class Search
      getter m : Int32
      getter na : Int32
      getter nb : Int32
      getter afp : Array(Float64)
      getter wb : Int32

      def initialize(pa : Array(Vec3), pb : Array(Vec3), @m : Int32, seam : Int32? = nil)
        @na = pa.size
        @nb = pb.size
        @da = Search.distances(pa)
        @db = Search.distances(pb)
        @wb = @nb - @m + 1
        @afp = Array(Float64).new((@na - @m + 1) * @wb, Float64::INFINITY)
        (0..@na - @m).each do |i|
          (0..@nb - @m).each do |j|
            if s = seam
              next if j < s && j + @m > s
            end
            @afp[i * @wb + j] = compute_afp(i, j)
          end
        end
      end

      def self.distances(p : Array(Vec3)) : Array(Float64)
        n = p.size
        d = Array(Float64).new(n * n, 0.0)
        n.times do |i|
          pi = p.unsafe_fetch(i)
          row = i * n
          (i + 1...n).each do |j|
            dist = pi.distance(p.unsafe_fetch(j))
            d[row + j] = dist
            d[j * n + i] = dist
          end
        end
        d
      end

      private def compute_afp(i : Int32, j : Int32) : Float64
        sum = 0.0
        count = 0
        @m.times do |s|
          ra = (i + s) * @na + i
          rb = (j + s) * @nb + j
          (s + 1...@m).each do |t|
            sum += (@da.unsafe_fetch(ra + t) - @db.unsafe_fetch(rb + t)).abs
            count += 1
          end
        end
        sum / count
      end

      # Mean |dA - dB| between the residues of fragment pairs (i1,j1) and (i2,j2).
      def cross(i1 : Int32, j1 : Int32, i2 : Int32, j2 : Int32) : Float64
        sum = 0.0
        @m.times do |s|
          ra = (i1 + s) * @na + i2
          rb = (j1 + s) * @nb + j2
          @m.times do |t|
            sum += (@da.unsafe_fetch(ra + t) - @db.unsafe_fetch(rb + t)).abs
          end
        end
        sum / (@m * @m)
      end

      # The score of extending *path* by fragment pair (ni, nj): the mean
      # dissimilarity to the path's last three fragments, or `nil` if the pair
      # is out of range, exceeds *max_j*, not itself similar (< d0), or not
      # close enough (< d1).
      def extension(path : Array({Int32, Int32}), ni : Int32, nj : Int32, d0 : Float64, d1 : Float64,
                    max_j : Int32) : Float64?
        return if ni + @m > @na || nj + @m > max_j
        return unless @afp.unsafe_fetch(ni * @wb + nj) < d0
        first = {path.size - 3, 0}.max
        sum = 0.0
        (first...path.size).each { |k| sum += cross(path[k][0], path[k][1], ni, nj) }
        score = sum / (path.size - first)
        score < d1 ? score : nil
      end
    end

    private def self.best_path(pa : Array(Vec3), pb : Array(Vec3), m : Int32, max_gap : Int32,
                               d0 : Float64, d1 : Float64, *, seam : Int32?, max_b_span : Int32?) : Array({Int32, Int32})
      search = Search.new(pa, pb, m, seam)
      best = [] of {Int32, Int32}
      best_len = 0
      best_score = Float64::INFINITY
      j_start_limit = seam ? seam - m : pb.size - m
      (0..pa.size - m).each do |i0|
        (0..j_start_limit).each do |j0|
          next unless search.afp.unsafe_fetch(i0 * search.wb + j0) < d0
          # Prune starts that cannot possibly beat best_len even with zero gaps.
          max_possible_a = pa.size - i0
          max_j = max_b_span ? {j0 + max_b_span, pb.size}.min : pb.size
          max_possible_b = max_j - j0
          next if {max_possible_a, max_possible_b}.min < best_len

          path = [{i0, j0}]
          total = 0.0
          loop do
            li, lj = path.last
            cand = nil
            cand_score = Float64::INFINITY
            (0..max_gap).each do |g|
              if (score = search.extension(path, li + m + g, lj + m, d0, d1, max_j)) && score < cand_score
                cand_score = score
                cand = {li + m + g, lj + m}
              end
              next if g == 0
              if (score = search.extension(path, li + m, lj + m + g, d0, d1, max_j)) && score < cand_score
                cand_score = score
                cand = {li + m, lj + m + g}
              end
            end
            # In CP mode, if we are near the seam (lj + m <= seam) and haven't
            # found an extension, also check starting at the beginning of copy 2
            # (nj = seam + g) to handle C-terminal/N-terminal overhang gaps.
            if cand.nil? && (s = seam) && lj + m <= s
              (0..max_gap).each do |g|
                nj = s + g
                break if nj + m > max_j
                if (score = search.extension(path, li + m, nj, d0, d1, max_j)) && score < cand_score
                  cand_score = score
                  cand = {li + m, nj}
                end
              end
            end
            break unless cand
            path << cand
            total += cand_score
          end
          length = path.size * m
          mean = total / {path.size - 1, 1}.max
          if length > best_len || (length == best_len && mean < best_score)
            best_len = length
            best_score = mean
            best = path.flat_map { |(i, j)| Array.new(m) { |k| {i + k, j + k} } }
          end
        end
      end
      best
    end

    # Alternates Kabsch superposition and semi-global dynamic programming on
    # superposed distances until the alignment stops improving.
    private def self.refine_pairs(pa : Array(Vec3), pb : Array(Vec3), pairs : Array({Int32, Int32})) : Array({Int32, Int32})
      current = pairs
      best = pairs
      best_tm = score_tm(pa, pb, pairs)
      6.times do
        break if current.size < 3
        t = Superposition.kabsch(current.map { |(i, _)| pa[i] }, current.map { |(_, j)| pb[j] }).transform
        moved = pb.map { |p| t.apply(p) }
        updated = semi_global_dp(pa, moved)
        break if updated.size < 3
        tm = score_tm(pa, pb, updated)
        if tm > best_tm + 1e-6 || (tm >= best_tm - 1e-6 && updated.size > best.size)
          best = updated
          best_tm = tm
        end
        break if updated == current
        current = updated
      end
      best
    end

    # Refinement for CE-CP on duplicated coordinates `pb2 = pb + pb`.
    private def self.refine_cp_pairs(pa : Array(Vec3), pb : Array(Vec3), pb2 : Array(Vec3),
                                     pairs : Array({Int32, Int32})) : Array({Int32, Int32})
      nb = pb.size
      current = pairs
      best = pairs
      best_tm = score_tm_ext(pa, pb, pairs, nb)
      6.times do
        break if current.size < 3
        t = Superposition.kabsch(
          current.map { |(i, _)| pa[i] },
          current.map { |(_, j)| pb[j % nb] }
        ).transform
        moved2 = pb2.map { |p| t.apply(p) }
        updated = semi_global_dp(pa, moved2)
        updated = enforce_b_span(pa, pb, updated, nb, t)
        break if updated.size < 3
        tm = score_tm_ext(pa, pb, updated, nb)
        if tm > best_tm + 1e-6 || (tm >= best_tm - 1e-6 && updated.size > best.size)
          best = updated
          best_tm = tm
        end
        break if updated == current
        current = updated
      end
      best
    end

    private def self.score_tm(pa : Array(Vec3), pb : Array(Vec3), pairs : Array({Int32, Int32})) : Float64
      return 0.0 if pairs.size < 3
      sup = Superposition.kabsch(pairs.map { |(i, _)| pa[i] }, pairs.map { |(_, j)| pb[j] })
      AlignmentMetrics.tm_score(pa, pb, pairs, sup.transform, {pa.size, pb.size}.min)
    end

    private def self.score_tm_ext(pa : Array(Vec3), pb : Array(Vec3), pairs : Array({Int32, Int32}), nb : Int32) : Float64
      return 0.0 if pairs.size < 3
      unwrapped = pairs.map { |(i, j)| {i, j % nb} }
      sup = Superposition.kabsch(unwrapped.map { |(i, _)| pa[i] }, unwrapped.map { |(_, j)| pb[j] })
      AlignmentMetrics.tm_score(pa, pb, unwrapped, sup.transform, {pa.size, nb}.min)
    end

    # Ensures that pairs `(i, j_ext)` in `0...(2 * nb)` never use any residue
    # `j_ext % nb` twice by selecting the highest-scoring contiguous subsequence
    # whose `j_ext` span is strictly less than `nb`.
    private def self.enforce_b_span(pa : Array(Vec3), pb : Array(Vec3), pairs : Array({Int32, Int32}),
                                    nb : Int32, transform : Transform? = nil) : Array({Int32, Int32})
      return pairs if pairs.empty?
      return pairs if pairs.last[1] - pairs.first[1] < nb

      d0 = AlignmentMetrics.tm_d0({pa.size, nb}.min)
      inv_d02 = 1.0 / (d0 * d0)
      t = transform || begin
        if pairs.size >= 3
          Superposition.kabsch(pairs.map { |(i, _)| pa[i] }, pairs.map { |(_, j)| pb[j % nb] }).transform
        else
          Transform.identity
        end
      end
      weights = pairs.map do |(i, j)|
        d2 = pa[i].distance2(t.apply(pb[j % nb]))
        1.0 / (1.0 + d2 * inv_d02)
      end

      best_l = 0
      best_r = 0
      best_w = -1.0
      left = 0
      cur_w = 0.0
      pairs.each_with_index do |(_, jr), right|
        cur_w += weights[right]
        while jr - pairs[left][1] >= nb
          cur_w -= weights[left]
          left += 1
        end
        if cur_w > best_w
          best_w = cur_w
          best_l = left
          best_r = right
        end
      end
      pairs[best_l..best_r]
    end

    # Semi-global (free terminal gap) dynamic programming on superposed CA
    # coordinates, maximizing TM-like score with affine-free linear gap cost
    # and dropping pairs farther than *max_dist* Å.
    private def self.semi_global_dp(pa : Array(Vec3), pb : Array(Vec3), *,
                                    d_scale : Float64 = 3.0, gap : Float64 = 0.25,
                                    max_dist : Float64 = 5.0) : Array({Int32, Int32})
      n = pa.size
      m = pb.size
      stride = m + 1
      score = Array(Float64).new((n + 1) * stride, 0.0)
      trace = Array(UInt8).new((n + 1) * stride, 0_u8) # 0 stop, 1 diag, 2 up, 3 left
      inv_d2 = 1.0 / (d_scale * d_scale)
      best_score = 0.0
      best_i = 0
      best_j = 0

      (1..n).each do |i|
        pi = pa.unsafe_fetch(i - 1)
        row = i * stride
        prev = (i - 1) * stride
        (1..m).each do |j|
          d2 = pi.distance2(pb.unsafe_fetch(j - 1))
          s = 1.0 / (1.0 + d2 * inv_d2)
          diag = score.unsafe_fetch(prev + j - 1) + s
          up = score.unsafe_fetch(prev + j) - gap
          left = score.unsafe_fetch(row + j - 1) - gap
          if diag >= up && diag >= left && diag > 0.0
            score[row + j] = diag
            trace[row + j] = 1_u8
          elsif up >= left && up > 0.0
            score[row + j] = up
            trace[row + j] = 2_u8
          elsif left > 0.0
            score[row + j] = left
            trace[row + j] = 3_u8
          end
          val = score.unsafe_fetch(row + j)
          if val > best_score
            best_score = val
            best_i = i
            best_j = j
          end
        end
      end

      pairs = [] of {Int32, Int32}
      i = best_i
      j = best_j
      while i > 0 && j > 0
        case trace.unsafe_fetch(i * stride + j)
        when 1
          pairs << {i - 1, j - 1}
          i -= 1
          j -= 1
        when 2
          i -= 1
        when 3
          j -= 1
        else
          break
        end
      end
      pairs.reverse!
      max_d2 = max_dist * max_dist
      pairs.select { |(x, y)| pa.unsafe_fetch(x).distance2(pb.unsafe_fetch(y)) < max_d2 }
    end
  end
end
