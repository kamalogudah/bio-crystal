require "./entities"
require "./superposition"
require "./alignment"

module Bio::Structure
  # Rigid and flexible pairwise protein structure alignment by FATCAT
  # (Flexible structure AlignmenT by Chaining Aligned fragment pairs allowing
  # Twists; Ye & Godzik, 2003, *Bioinformatics* 19(Suppl 2):ii246–ii255).
  #
  # ```
  # # Flexible alignment (detects hinges/twists between rigid domains)
  # flex = Bio::Structure::FATCAT.align(ca1, ca2, flexible: true)
  # flex.twists   # => 1 (e.g., extended vs compact calmodulin)
  # flex.opt_rmsd # => ~2.1 Å across all blocks
  # flex.blocks   # => one AlignmentBlock per rigid domain, each with its Transform
  #
  # # Rigid alignment (0 twists)
  # rigid = Bio::Structure::FATCAT.align_rigid(ca1, ca2)
  # ```
  #
  # ## Algorithm
  #
  # 1. **Aligned Fragment Pairs (AFPs)**: enumerate all fragment pairs of
  #    length `fragment_length` (default 8) whose Cα superposition RMSD is at
  #    most `rmsd_cut` (default 3.0 Å), using an intra-fragment distance
  #    pre-filter before Kabsch superposition. Each AFP stores its rigid
  #    transform `T_k` and score `M * (1 - (rmsd / rmsd_cut)²)`.
  # 2. **AFP Chaining DP**: chain non-overlapping monotonic AFPs allowing up
  #    to `max_twists` twists (0 in rigid mode). Two AFPs connect rigidly
  #    when both cross-transform RMSDs (and compatibility with the current
  #    block anchor) stay within `bad_rmsd` (default 4.5 Å) and the gap
  #    does not exceed `max_gap`; otherwise, in flexible mode, they may
  #    connect by paying `twist_penalty` and incrementing the twist count.
  #    Ties are broken deterministically by lower twist count, then earlier
  #    AFP index `(i, j)`.
  # 3. **Block Refinement & Twist Pruning**: each chained block is fitted by
  #    Kabsch superposition, hinge boundaries between consecutive blocks are
  #    optimized, residue-level pairs are refined by semi-global DP inside
  #    each block's domain range, and adjacent blocks whose combined rigid
  #    RMSD stays within `merge_rmsd` are merged so rigid homologs do not
  #    acquire spurious twists.
  #
  # Raises `ArgumentError` for invalid parameters or chains shorter than
  # `fragment_length`. Returns an empty alignment when no AFP exists.
  module FATCAT
    struct Result
      getter blocks : Array(AlignmentBlock)
      getter twists : Int32
      getter score : Float64
      getter ini_length : Int32
      getter ini_rmsd : Float64
      getter opt_rmsd : Float64
      getter chain_rmsd : Float64
      getter p_value : Float64
      getter tm_score : Float64
      getter identity : Float64
      getter similarity : Float64

      def initialize(@blocks : Array(AlignmentBlock), @twists : Int32, @score : Float64,
                     @ini_length : Int32, @ini_rmsd : Float64, @opt_rmsd : Float64,
                     @chain_rmsd : Float64, @p_value : Float64, @tm_score : Float64,
                     @identity : Float64, @similarity : Float64)
      end

      def pairs : Array({Int32, Int32})
        out = [] of {Int32, Int32}
        @blocks.each { |b| out.concat(b.pairs) }
        out
      end

      def size : Int32
        @blocks.sum(&.size)
      end

      def empty? : Bool
        size == 0
      end

      # First block's rigid transform (the global transform for rigid FATCAT).
      def transform : Transform
        @blocks.first?.try(&.transform) || Transform.identity
      end

      # Wraps this FATCAT result as an `AFPChain` for XML or text export.
      def to_afp_chain(name1 : String, name2 : String, a : Array(Atom), b : Array(Atom), *,
                       flexible : Bool = @twists > 0) : AFPChain
        method = flexible ? "FATCAT-flexible" : "FATCAT-rigid"
        AFPChain.new(
          algorithm: method,
          name1: name1,
          name2: name2,
          atoms1: a,
          atoms2: b,
          blocks: @blocks,
          ini_length: @ini_length,
          ini_rmsd: @ini_rmsd,
          opt_rmsd: @opt_rmsd,
          chain_rmsd: @chain_rmsd,
          align_score: @score,
          probability: @p_value,
          twists: @twists,
          circular_permutation: false,
        )
      end
    end

    private struct AFP
      getter i : Int32
      getter j : Int32
      getter rmsd : Float64
      getter score : Float64
      getter transform : Transform

      def initialize(@i : Int32, @j : Int32, @rmsd : Float64, @score : Float64, @transform : Transform)
      end
    end

    def self.align(a : Array(Atom), b : Array(Atom), *,
                   flexible : Bool = true,
                   fragment_length : Int32 = 8,
                   rmsd_cut : Float64 = 3.0,
                   bad_rmsd : Float64 = 4.5,
                   max_twists : Int32 = 5,
                   twist_penalty : Float64 = 32.0,
                   gap_open : Float64 = 4.0,
                   gap_extend : Float64 = 0.4,
                   max_gap : Int32 = 40,
                   merge_rmsd : Float64 = 3.2) : Result
      raise ArgumentError.new("fragment_length must be at least 3") if fragment_length < 3
      raise ArgumentError.new("rmsd_cut must be positive") unless rmsd_cut > 0.0
      raise ArgumentError.new("max_twists must not be negative") if max_twists < 0
      raise ArgumentError.new("max_gap must not be negative") if max_gap < 0
      if a.size < fragment_length || b.size < fragment_length
        raise ArgumentError.new("Both chains need at least #{fragment_length} CA atoms (got #{a.size} and #{b.size})")
      end

      pa = a.map(&.coord)
      pb = b.map(&.coord)
      allowed_twists = flexible ? max_twists : 0

      afps = extract_afps(pa, pb, fragment_length, rmsd_cut)
      if afps.empty?
        return Result.new([] of AlignmentBlock, 0, 0.0, 0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0)
      end

      raw_blocks, chain_score = chain_afps(
        pa, pb, afps, fragment_length, bad_rmsd, allowed_twists,
        twist_penalty, gap_open, gap_extend, max_gap
      )

      ini_pairs = raw_blocks.flat_map { |blk| expand_block_afps(blk, afps, fragment_length) }
      ini_len = ini_pairs.size
      ini_rmsd = block_set_rmsd(pa, pb, raw_blocks.map { |blk| expand_block_afps(blk, afps, fragment_length) })

      # Refine each block at residue level and optimize hinge boundaries.
      refined_blocks = refine_blocks(pa, pb, raw_blocks, afps, fragment_length)
      refined_blocks = merge_compatible_blocks(pa, pb, refined_blocks, merge_rmsd)

      # Ensure rigid mode stays strictly single-block.
      if !flexible && refined_blocks.size > 1
        merged = refined_blocks.flat_map(&.pairs)
        refined_blocks = [fit_block(pa, pb, merged, chain_score)]
      end

      all_pairs = refined_blocks.flat_map(&.pairs)
      twists = {refined_blocks.size - 1, 0}.max
      opt_rmsd = if all_pairs.empty?
                   0.0
                 else
                   sum2 = 0.0
                   refined_blocks.each do |blk|
                     t = blk.transform
                     blk.pairs.each { |(i, j)| sum2 += pa[i].distance2(t.apply(pb[j])) }
                   end
                   Math.sqrt(sum2 / all_pairs.size)
                 end
      chain_rmsd = if refined_blocks.size <= 1
                     opt_rmsd
                   elsif all_pairs.size >= 3
                     Superposition.kabsch(all_pairs.map { |(i, _)| pa[i] }, all_pairs.map { |(_, j)| pb[j] }).rmsd
                   else
                     0.0
                   end

      tm = AlignmentMetrics.tm_score_blocks(pa, pb, refined_blocks, {pa.size, pb.size}.min)
      ident, sim = AlignmentMetrics.sequence_stats(a, b, all_pairs)
      eff_len = Math.sqrt(pa.size.to_f64 * pb.size.to_f64)
      pval = AlignmentMetrics.fatcat_p_value(chain_score, all_pairs.size, opt_rmsd, twists, eff_len)

      Result.new(refined_blocks, twists, chain_score, ini_len, ini_rmsd, opt_rmsd, chain_rmsd, pval, tm, ident, sim)
    end

    # Convenience entry point for rigid FATCAT (`flexible: false`).
    def self.align_rigid(a : Array(Atom), b : Array(Atom), **options) : Result
      align(a, b, **options, flexible: false)
    end

    # Convenience entry point for flexible FATCAT (`flexible: true`).
    def self.align_flexible(a : Array(Atom), b : Array(Atom), **options) : Result
      align(a, b, **options, flexible: true)
    end

    # Extracts all aligned fragment pairs of length *m* with Kabsch RMSD <= *rmsd_cut*.
    private def self.extract_afps(pa : Array(Vec3), pb : Array(Vec3), m : Int32, rmsd_cut : Float64) : Array(AFP)
      na = pa.size
      nb = pb.size
      da = flat_distances(pa)
      db = flat_distances(pb)
      pre_cut = rmsd_cut * 1.25
      base_score = 2.5 * m
      inv_cut2 = 1.0 / (rmsd_cut * rmsd_cut)
      pair_count = m * (m - 1) // 2

      afps = [] of AFP
      fa = Array(Vec3).new(m, Vec3::ZERO)
      fb = Array(Vec3).new(m, Vec3::ZERO)

      (0..na - m).each do |i|
        (0..nb - m).each do |j|
          # Fast intra-fragment distance pre-filter.
          diff_sum = 0.0
          m.times do |s|
            ra = (i + s) * na + i
            rb = (j + s) * nb + j
            (s + 1...m).each do |t|
              diff_sum += (da.unsafe_fetch(ra + t) - db.unsafe_fetch(rb + t)).abs
            end
          end
          next if diff_sum / pair_count > pre_cut

          m.times do |k|
            fa[k] = pa.unsafe_fetch(i + k)
            fb[k] = pb.unsafe_fetch(j + k)
          end
          sup = Superposition.kabsch(fa, fb)
          next if sup.rmsd > rmsd_cut
          sc = base_score * (1.0 - (sup.rmsd * sup.rmsd) * inv_cut2)
          afps << AFP.new(i, j, sup.rmsd, sc, sup.transform)
        end
      end

      # If very many AFPs exist (e.g., long all-helical proteins), keep the
      # highest-scoring non-dominated AFPs so DP stays fast and deterministic.
      if afps.size > 3500
        afps = prune_afps(afps, 3500)
      end
      afps
    end

    private def self.prune_afps(afps : Array(AFP), limit : Int32) : Array(AFP)
      # Keep best AFPs per diagonal band, then top *limit* by score, restored
      # to canonical (i, j) order.
      ranked = afps.each_with_index.to_a.sort_by! { |(afp, idx)| {-afp.score, afp.i, afp.j, idx} }
      kept = ranked.first(limit).map(&.[0])
      kept.sort_by! { |afp| {afp.i, afp.j} }
      kept
    end

    private def self.flat_distances(p : Array(Vec3)) : Array(Float64)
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

    # RMSD of applying transform *t* (from one AFP) to fragment *other*'s CA atoms.
    private def self.cross_rmsd(pa : Array(Vec3), pb : Array(Vec3), t : Transform,
                                i : Int32, j : Int32, m : Int32) : Float64
      sum2 = 0.0
      m.times do |k|
        sum2 += pa.unsafe_fetch(i + k).distance2(t.apply(pb.unsafe_fetch(j + k)))
      end
      Math.sqrt(sum2 / m)
    end

    # Chains AFPs by dynamic programming allowing up to *max_twists* twists.
    # Returns `{blocks_of_afp_indices, best_score}`.
    private def self.chain_afps(pa : Array(Vec3), pb : Array(Vec3), afps : Array(AFP),
                                m : Int32, bad_rmsd : Float64, max_twists : Int32,
                                twist_penalty : Float64, gap_open : Float64, gap_extend : Float64,
                                max_gap : Int32) : {Array(Array(Int32)), Float64}
      k_count = afps.size
      t_states = max_twists + 1

      # dp[k * t_states + t] = best score ending at AFP k with t twists
      dp = Array(Float64).new(k_count * t_states, -Float64::INFINITY)
      prev_k = Array(Int32).new(k_count * t_states, -1)
      prev_t = Array(Int32).new(k_count * t_states, -1)
      # Track the first AFP index (anchor) of the current rigid block so rigid
      # extensions remain compatible with the start of the block as well as
      # the immediate predecessor (prevents gradual rigid-body drift).
      block_anchor = Array(Int32).new(k_count * t_states, -1)

      k_count.times do |k|
        base = k * t_states
        dp[base] = afps[k].score
        block_anchor[base] = k
      end

      k_count.times do |k2|
        a2 = afps.unsafe_fetch(k2)
        i2 = a2.i
        j2 = a2.j
        s2 = a2.score
        base2 = k2 * t_states

        k2.times do |k1|
          a1 = afps.unsafe_fetch(k1)
          di = i2 - (a1.i + m)
          next if di < 0
          dj = j2 - (a1.j + m)
          next if dj < 0

          gap_diff = (di - dj).abs
          gap_max = di > dj ? di : dj
          gap_cost = if gap_diff == 0 && di == 0
                       0.0
                     else
                       gap_open + gap_extend * (gap_diff + 0.5 * (di < dj ? di : dj))
                     end

          base1 = k1 * t_states

          # 1) Rigid connection (no twist): requires gap <= max_gap and
          #    bidirectional cross-transform RMSD <= bad_rmsd.
          rigid_ok = false
          rigid_pen = 0.0
          if gap_max <= max_gap
            r12 = cross_rmsd(pa, pb, a1.transform, i2, j2, m)
            if r12 <= bad_rmsd
              r21 = cross_rmsd(pa, pb, a2.transform, a1.i, a1.j, m)
              if r21 <= bad_rmsd
                rigid_ok = true
                r_mean = 0.5 * (r12 + r21)
                rigid_pen = 1.5 * r_mean
              end
            end
          end

          if rigid_ok
            t_states.times do |t|
              prev_score = dp.unsafe_fetch(base1 + t)
              next if prev_score == -Float64::INFINITY
              anc_idx = block_anchor.unsafe_fetch(base1 + t)
              if anc_idx >= 0 && anc_idx != k1
                anc = afps.unsafe_fetch(anc_idx)
                next if cross_rmsd(pa, pb, anc.transform, i2, j2, m) > bad_rmsd * 1.15
                next if cross_rmsd(pa, pb, a2.transform, anc.i, anc.j, m) > bad_rmsd * 1.15
              end
              cand = prev_score + s2 - gap_cost - rigid_pen
              if cand > dp.unsafe_fetch(base2 + t)
                dp[base2 + t] = cand
                prev_k[base2 + t] = k1
                prev_t[base2 + t] = t
                block_anchor[base2 + t] = anc_idx
              end
            end
          end

          # 2) Flexible twist connection (t -> t + 1): allowed when flexible.
          if max_twists > 0 && gap_max <= max_gap * 2
            twist_gap_cost = gap_open + gap_extend * gap_diff
            (0...max_twists).each do |t|
              prev_score = dp.unsafe_fetch(base1 + t)
              next if prev_score == -Float64::INFINITY
              cand = prev_score + s2 - twist_penalty - twist_gap_cost
              if cand > dp.unsafe_fetch(base2 + t + 1)
                dp[base2 + t + 1] = cand
                prev_k[base2 + t + 1] = k1
                prev_t[base2 + t + 1] = t
                block_anchor[base2 + t + 1] = k2
              end
            end
          end
        end
      end

      # Pick the best ending (k, t); deterministic tie-break: fewer twists, earlier k.
      best_score = -Float64::INFINITY
      best_k = 0
      best_t = 0
      k_count.times do |k|
        t_states.times do |t|
          sc = dp.unsafe_fetch(k * t_states + t)
          if sc > best_score + 1e-9 || ((sc - best_score).abs <= 1e-9 && t < best_t)
            best_score = sc
            best_k = k
            best_t = t
          end
        end
      end

      # Backtrack into blocks split at twist transitions.
      blocks = [] of Array(Int32)
      current = [] of Int32
      ck = best_k
      ct = best_t
      while ck >= 0
        current << ck
        pk = prev_k.unsafe_fetch(ck * t_states + ct)
        pt = prev_t.unsafe_fetch(ck * t_states + ct)
        if pk >= 0 && pt < ct
          blocks << current.reverse!
          current = [] of Int32
        end
        ck = pk
        ct = pt
      end
      blocks << current.reverse! unless current.empty?
      blocks.reverse!
      {blocks, {best_score, 0.0}.max}
    end

    private def self.expand_block_afps(afp_indices : Array(Int32), afps : Array(AFP), m : Int32) : Array({Int32, Int32})
      pairs = [] of {Int32, Int32}
      afp_indices.each do |idx|
        a = afps[idx]
        m.times { |k| pairs << {a.i + k, a.j + k} }
      end
      pairs
    end

    private def self.block_set_rmsd(pa : Array(Vec3), pb : Array(Vec3), blocks : Array(Array({Int32, Int32}))) : Float64
      total = 0
      sum2 = 0.0
      blocks.each do |pairs|
        next if pairs.size < 3
        sup = Superposition.kabsch(pairs.map { |(i, _)| pa[i] }, pairs.map { |(_, j)| pb[j] })
        sum2 += sup.rmsd * sup.rmsd * pairs.size
        total += pairs.size
      end
      total > 0 ? Math.sqrt(sum2 / total) : 0.0
    end

    private def self.fit_block(pa : Array(Vec3), pb : Array(Vec3), pairs : Array({Int32, Int32}), score : Float64 = 0.0) : AlignmentBlock
      return AlignmentBlock.new(pairs, 0.0, Transform.identity, score) if pairs.size < 3
      sup = Superposition.kabsch(pairs.map { |(i, _)| pa[i] }, pairs.map { |(_, j)| pb[j] })
      AlignmentBlock.new(pairs, sup.rmsd, sup.transform, score)
    end

    # Refines each block's residue-level alignment within disjoint, optimized
    # domain boundaries using iterative Kabsch superposition + semi-global DP.
    private def self.refine_blocks(pa : Array(Vec3), pb : Array(Vec3),
                                   raw_blocks : Array(Array(Int32)), afps : Array(AFP),
                                   m : Int32) : Array(AlignmentBlock)
      nb_blocks = raw_blocks.size
      block_pairs = raw_blocks.map { |blk| expand_block_afps(blk, afps, m) }
      block_transforms = block_pairs.map do |bp|
        bp.size >= 3 ? Superposition.kabsch(bp.map { |(i, _)| pa[i] }, bp.map { |(_, j)| pb[j] }).transform : Transform.identity
      end

      # Compute domain bounds [i_lo..i_hi), [j_lo..j_hi) for each block,
      # placing hinge cuts cleanly between consecutive blocks.
      i_bounds = Array(Int32).new(nb_blocks + 1, 0)
      j_bounds = Array(Int32).new(nb_blocks + 1, 0)
      i_bounds[0] = 0
      j_bounds[0] = 0
      i_bounds[nb_blocks] = pa.size
      j_bounds[nb_blocks] = pb.size

      (0...nb_blocks - 1).each do |b|
        left_end_i = block_pairs[b].last[0] + 1
        right_start_i = block_pairs[b + 1].first[0]
        left_end_j = block_pairs[b].last[1] + 1
        right_start_j = block_pairs[b + 1].first[1]

        # Optimize cut position in the linker between block b and block b+1.
        i_cut, j_cut = optimize_hinge(
          pa, pb, block_transforms[b], block_transforms[b + 1],
          left_end_i, right_start_i, left_end_j, right_start_j
        )
        i_bounds[b + 1] = i_cut
        j_bounds[b + 1] = j_cut
      end

      refined = [] of AlignmentBlock
      nb_blocks.times do |b|
        i_lo = i_bounds[b]
        i_hi = i_bounds[b + 1]
        j_lo = j_bounds[b]
        j_hi = j_bounds[b + 1]
        cur = block_pairs[b]
        t = block_transforms[b]

        if i_hi > i_lo && j_hi > j_lo
          sub_a = pa[i_lo...i_hi]
          sub_b = pb[j_lo...j_hi]
          5.times do
            break if cur.size < 3
            t = Superposition.kabsch(cur.map { |(i, _)| pa[i] }, cur.map { |(_, j)| pb[j] }).transform
            moved = sub_b.map { |p| t.apply(p) }
            updated = local_dp_offset(sub_a, moved, i_lo, j_lo)
            break if updated.size < 3
            break if updated == cur
            # Accept if coverage grows or RMSD improves without losing > 10% length.
            old_tm = AlignmentMetrics.tm_score(pa, pb, cur, t, {pa.size, pb.size}.min)
            new_sup = Superposition.kabsch(updated.map { |(i, _)| pa[i] }, updated.map { |(_, j)| pb[j] })
            new_tm = AlignmentMetrics.tm_score(pa, pb, updated, new_sup.transform, {pa.size, pb.size}.min)
            break if new_tm < old_tm - 1e-6 && updated.size <= cur.size
            cur = updated
          end
        end

        sc = raw_blocks[b].sum { |idx| afps[idx].score }
        refined << fit_block(pa, pb, cur, sc) unless cur.empty?
      end
      refined
    end

    # Chooses a hinge split `(i_cut, j_cut)` in the transition region between
    # two consecutive rigid blocks by minimizing transformed CA distances.
    private def self.optimize_hinge(pa : Array(Vec3), pb : Array(Vec3),
                                    t_left : Transform, t_right : Transform,
                                    l_i : Int32, r_i : Int32, l_j : Int32, r_j : Int32) : {Int32, Int32}
      mid_i = (l_i + r_i) // 2
      mid_j = (l_j + r_j) // 2
      return {mid_i, mid_j} if l_i >= r_i || l_j >= r_j

      # If the linker lengths are similar, find the residue where t_right
      # becomes closer than t_left.
      di = r_i - l_i
      dj = r_j - l_j
      if (di - dj).abs <= 4
        steps = {di, dj}.min
        best_s = steps // 2
        best_cost = Float64::INFINITY
        (0..steps).each do |s|
          cost = 0.0
          s.times do |k|
            cost += pa[l_i + k].distance(t_left.apply(pb[l_j + k]))
          end
          (s...steps).each do |k|
            cost += pa[l_i + k].distance(t_right.apply(pb[l_j + k]))
          end
          if cost < best_cost
            best_cost = cost
            best_s = s
          end
        end
        return {l_i + best_s, l_j + best_s}
      end
      {mid_i, mid_j}
    end

    # Merges adjacent blocks when a single rigid superposition over their union
    # keeps RMSD <= *merge_rmsd* and within 1.0 Å of their separate RMSDs.
    private def self.merge_compatible_blocks(pa : Array(Vec3), pb : Array(Vec3),
                                             blocks : Array(AlignmentBlock),
                                             merge_rmsd : Float64) : Array(AlignmentBlock)
      return blocks if blocks.size <= 1
      merged_blocks = blocks.dup
      merged = true
      while merged && merged_blocks.size > 1
        merged = false
        (0...merged_blocks.size - 1).each do |b|
          combined_pairs = merged_blocks[b].pairs + merged_blocks[b + 1].pairs
          next if combined_pairs.size < 3
          sup = Superposition.kabsch(
            combined_pairs.map { |(i, _)| pa[i] },
            combined_pairs.map { |(_, j)| pb[j] }
          )
          sep_rmsd = Math.sqrt(
            (merged_blocks[b].rmsd * merged_blocks[b].rmsd * merged_blocks[b].size +
             merged_blocks[b + 1].rmsd * merged_blocks[b + 1].rmsd * merged_blocks[b + 1].size) /
            combined_pairs.size
          )
          if sup.rmsd <= merge_rmsd && sup.rmsd <= sep_rmsd + 1.0
            merged_blocks[b] = AlignmentBlock.new(
              combined_pairs, sup.rmsd, sup.transform,
              merged_blocks[b].score + merged_blocks[b + 1].score
            )
            merged_blocks.delete_at(b + 1)
            merged = true
            break
          end
        end
      end
      merged_blocks
    end

    # Semi-global DP inside a block slice returning global indices `(i + i_off, j + j_off)`.
    private def self.local_dp_offset(pa : Array(Vec3), pb : Array(Vec3),
                                     i_off : Int32, j_off : Int32, *,
                                     d_scale : Float64 = 3.0, gap : Float64 = 0.25,
                                     max_dist : Float64 = 5.0) : Array({Int32, Int32})
      n = pa.size
      m = pb.size
      stride = m + 1
      score = Array(Float64).new((n + 1) * stride, 0.0)
      trace = Array(UInt8).new((n + 1) * stride, 0_u8)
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
      out = [] of {Int32, Int32}
      pairs.each do |(x, y)|
        if pa.unsafe_fetch(x).distance2(pb.unsafe_fetch(y)) < max_d2
          out << {x + i_off, y + j_off}
        end
      end
      out
    end
  end
end
