require "./entities"
require "./superposition"

module Bio::Structure
  # Pairwise structure alignment by Combinatorial Extension (Shindyalov &
  # Bourne, 1998), on CA atoms.
  #
  # ```
  # r = Bio::Structure::CEAlign.align(chain_a_cas, chain_b_cas)
  # r.pairs                       # => [{i, j}, …] indices into the two arrays, increasing
  # r.rmsd                        # after superposing the aligned CAs
  # r.transform.apply(point_of_b) # moves b onto a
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
  #    as long as that mean stays under `d1` (4 Å). The path covering the most
  #    residues wins (ties: lower mean difference).
  # 4. Because paths are made of whole fragments, the result is refined: the
  #    chains are superposed on the aligned CAs, and the alignment recomputed
  #    by dynamic programming on the superposed distances (score `1/(1+(d/2.5)²)`,
  #    gap cost 0.2, pairs beyond 5 Å dropped), up to 5 times while the
  #    number of pairs grows.
  #
  # Not done: the CE Z-score and the circular-permutation variant.
  #
  # Raises `ArgumentError` if either chain has fewer than *window* CA atoms.
  # Returns an empty alignment (rmsd 0) when no AFP is found.
  module CEAlign
    struct Result
      getter pairs : Array({Int32, Int32})
      getter rmsd : Float64
      getter transform : Transform

      def initialize(@pairs : Array({Int32, Int32}), @rmsd : Float64, @transform : Transform)
      end

      def size : Int32
        @pairs.size
      end
    end

    def self.align(a : Array(Atom), b : Array(Atom), *, window : Int32 = 8, max_gap : Int32 = 30,
                   d0 : Float64 = 3.0, d1 : Float64 = 4.0, refine : Bool = true) : Result
      raise ArgumentError.new("window must be at least 3") if window < 3
      if a.size < window || b.size < window
        raise ArgumentError.new("Both chains need at least #{window} CA atoms (got #{a.size} and #{b.size})")
      end
      pa = a.map(&.coord)
      pb = b.map(&.coord)
      path = best_path(pa, pb, window, max_gap, d0, d1)
      return Result.new([] of {Int32, Int32}, 0.0, Transform.identity) if path.empty?
      pairs = path
      if refine
        pairs = refine_pairs(pa, pb, pairs)
      end
      fit(pa, pb, pairs)
    end

    private def self.fit(pa : Array(Vec3), pb : Array(Vec3), pairs : Array({Int32, Int32})) : Result
      if pairs.size >= 3
        r = Superposition.kabsch(pairs.map { |(i, _)| pa[i] }, pairs.map { |(_, j)| pb[j] })
        Result.new(pairs, r.rmsd, r.transform)
      else
        Result.new(pairs, 0.0, Transform.identity)
      end
    end

    # Fragment-pair search state: flat distance matrices and the dissimilarity
    # of every aligned fragment pair, computed once.
    private class Search
      getter m : Int32
      getter na : Int32
      getter nb : Int32
      getter afp : Array(Float64)
      getter wb : Int32

      def initialize(pa : Array(Vec3), pb : Array(Vec3), @m : Int32)
        @na = pa.size
        @nb = pb.size
        @da = Search.distances(pa)
        @db = Search.distances(pb)
        @wb = @nb - @m + 1
        @afp = Array(Float64).new((@na - @m + 1) * @wb, Float64::INFINITY)
        (0..@na - @m).each do |i|
          (0..@nb - @m).each do |j|
            @afp[i * @wb + j] = compute_afp(i, j)
          end
        end
      end

      def self.distances(p : Array(Vec3)) : Array(Float64)
        n = p.size
        d = Array(Float64).new(n * n, 0.0)
        n.times { |i| n.times { |j| d[i * n + j] = p[i].distance(p[j]) } }
        d
      end

      private def compute_afp(i : Int32, j : Int32) : Float64
        sum = 0.0
        count = 0
        @m.times do |s|
          (s + 1...@m).each do |t|
            sum += (@da.unsafe_fetch((i + s) * @na + i + t) - @db.unsafe_fetch((j + s) * @nb + j + t)).abs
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
      # is out of range, not itself similar (< d0), or not close enough (< d1).
      def extension(path : Array({Int32, Int32}), ni : Int32, nj : Int32, d0 : Float64, d1 : Float64) : Float64?
        return if ni + @m > @na || nj + @m > @nb
        return unless @afp.unsafe_fetch(ni * @wb + nj) < d0
        first = {path.size - 3, 0}.max
        sum = 0.0
        (first...path.size).each { |k| sum += cross(path[k][0], path[k][1], ni, nj) }
        score = sum / (path.size - first)
        score < d1 ? score : nil
      end
    end

    private def self.best_path(pa, pb, m, max_gap, d0, d1) : Array({Int32, Int32})
      search = Search.new(pa, pb, m)
      best = [] of {Int32, Int32}
      best_len = 0
      best_score = Float64::INFINITY
      (0..pa.size - m).each do |i0|
        (0..pb.size - m).each do |j0|
          next unless search.afp[i0 * search.wb + j0] < d0
          path = [{i0, j0}]
          total = 0.0
          loop do
            li, lj = path.last
            cand = nil
            cand_score = Float64::INFINITY
            (0..max_gap).each do |g|
              if (score = search.extension(path, li + m + g, lj + m, d0, d1)) && score < cand_score
                cand_score = score
                cand = {li + m + g, lj + m}
              end
              next if g == 0
              if (score = search.extension(path, li + m, lj + m + g, d0, d1)) && score < cand_score
                cand_score = score
                cand = {li + m, lj + m + g}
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

    # Alternates superposition and dynamic programming on the superposed
    # distances until the pair count stops growing.
    private def self.refine_pairs(pa : Array(Vec3), pb : Array(Vec3), pairs : Array({Int32, Int32})) : Array({Int32, Int32})
      current = pairs
      5.times do
        break if current.size < 3
        t = Superposition.kabsch(current.map { |(i, _)| pa[i] }, current.map { |(_, j)| pb[j] }).transform
        moved = pb.map { |p| t.apply(p) }
        updated = dp(pa, moved)
        break if updated.size < current.size || updated.size < 3
        grew = updated.size > current.size
        current = updated
        break unless grew
      end
      current
    end

    private def self.dp(pa : Array(Vec3), pb : Array(Vec3)) : Array({Int32, Int32})
      n = pa.size
      m = pb.size
      gap = 0.2
      score = Array.new(n + 1) { Array.new(m + 1, 0.0) }
      trace = Array.new(n + 1) { Array.new(m + 1, 0_u8) } # 0 stop/diag-none, 1 diag, 2 up, 3 left
      (1..n).each { |i| score[i][0] = -gap * i; trace[i][0] = 2_u8 }
      (1..m).each { |j| score[0][j] = -gap * j; trace[0][j] = 3_u8 }
      (1..n).each do |i|
        (1..m).each do |j|
          d = pa[i - 1].distance(pb[j - 1])
          s = 1.0 / (1.0 + (d / 2.5) ** 2)
          diag = score[i - 1][j - 1] + s
          up = score[i - 1][j] - gap
          left = score[i][j - 1] - gap
          if diag >= up && diag >= left
            score[i][j] = diag
            trace[i][j] = 1_u8
          elsif up >= left
            score[i][j] = up
            trace[i][j] = 2_u8
          else
            score[i][j] = left
            trace[i][j] = 3_u8
          end
        end
      end
      pairs = [] of {Int32, Int32}
      i = n
      j = m
      while i > 0 || j > 0
        case trace[i][j]
        when 1 then pairs << {i - 1, j - 1}; i -= 1; j -= 1
        when 2 then i -= 1
        when 3 then j -= 1
        else        break
        end
      end
      pairs.reverse!
      pairs.select { |(x, y)| pa[x].distance(pb[y]) < 5.0 }
    end
  end
end
