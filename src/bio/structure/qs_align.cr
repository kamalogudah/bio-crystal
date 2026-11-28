require "./entities"
require "./superposition"
require "./alignment"
require "./ce_align"
require "./fatcat"

module Bio::Structure
  # Assembly-level quaternary structure alignment (`QsAlign`), inspired by the
  # published scalable quaternary alignment approach (Lafita et al., 2018) and
  # Bertoni et al. (2017) QS-score interface conservation metric.
  #
  # ```
  # asm1 = s1.assemblies.first.build(s1)
  # asm2 = s2.assemblies.first.build(s2)
  # r = Bio::Structure::QsAlign.align(asm1, asm2)
  # r.relation      # => Bio::Structure::QsAlign::Relation::Equivalent
  # r.chain_matches # => matched chain pairs with residue equivalences & RMSDs
  # r.rmsd          # => global quaternary Cα RMSD (Å)
  # r.tm_score      # => global quaternary TM-score
  # r.qs_score      # => interface contact conservation score (0.0..1.0)
  # r.transform     # => single rigid Transform mapping assembly 2 onto assembly 1
  # ```
  #
  # ## Algorithm and Determinism
  #
  # 1. **Chain extraction**: collects protein chains with at least
  #    `min_chain_length` Cα atoms (default 8) from each assembly (model 0 for
  #    a `Structure`).
  # 2. **Subunit clustering**: groups equivalent chains within each assembly
  #    by sequence identity (>= `cluster_identity`, default 0.90) so pairwise
  #    3D alignment (`CEAlign`) runs once per subunit-cluster pair rather than
  #    once per chain pair.
  # 3. **Seeded quaternary superposition & optimal assignment**: for each
  #    compatible chain pair `(i, j)` across the two assemblies, seeds a global
  #    rigid transform from `(i, j)`'s subunit alignment and iterates:
  #    (a) exact deterministic Hungarian (Kuhn–Munkres) 1-to-1 chain assignment
  #        under the global transform (rejecting pairs whose global Cα RMSD
  #        exceeds `max_chain_rmsd` or centroid distance exceeds
  #        `max_centroid_distance`),
  #    (b) global Kabsch superposition over all aligned Cα pairs of all matched
  #        chains until convergence.
  # 4. **Deterministic selection**: ranks converged candidates by (1) number of
  #    matched chains, (2) combined quaternary score
  #    `tm_score + 0.25 * qs_score + 0.15 * mean_identity`, (3) lower global
  #    RMSD, and (4) lexicographic `(chain1_index, chain2_index)` mapping.
  # 5. **QS-score**: computes Bertoni et al. (2017) weighted inter-chain Cβ
  #    (Cα for Gly) contact conservation across all matched chain pairs with a
  #    12 Å cutoff.
  module QsAlign
    enum Relation
      # Every protein chain of both assemblies is matched 1-to-1.
      Equivalent
      # Every protein chain of the smaller assembly matches a subset of the larger.
      PartialComplete
      # A proper subset of chains in both assemblies matches.
      PartialIncomplete
      # No compatible chains could be aligned.
      Different
    end

    struct ChainMatch
      getter chain1_id : String
      getter chain2_id : String
      getter chain1_index : Int32
      getter chain2_index : Int32
      getter pairs : Array({Int32, Int32})
      # Local RMSD under the chain pair's own rigid superposition (Å).
      getter local_rmsd : Float64
      # Global RMSD under the assembly's single rigid transform (Å).
      getter global_rmsd : Float64
      getter sequence_identity : Float64

      def initialize(@chain1_id : String, @chain2_id : String,
                     @chain1_index : Int32, @chain2_index : Int32,
                     @pairs : Array({Int32, Int32}),
                     @local_rmsd : Float64, @global_rmsd : Float64,
                     @sequence_identity : Float64)
      end

      def size : Int32
        @pairs.size
      end
    end

    class Result
      getter relation : Relation
      getter chain_matches : Array(ChainMatch)
      getter unmatched1 : Array(String)
      getter unmatched2 : Array(String)
      getter transform : Transform
      getter rmsd : Float64
      getter tm_score : Float64
      getter qs_score : Float64
      getter sequence_identity : Float64
      getter name1 : String
      getter name2 : String

      def initialize(@relation : Relation, @chain_matches : Array(ChainMatch),
                     @unmatched1 : Array(String), @unmatched2 : Array(String),
                     @transform : Transform, @rmsd : Float64, @tm_score : Float64,
                     @qs_score : Float64, @sequence_identity : Float64,
                     @name1 : String = "Assembly1", @name2 : String = "Assembly2")
      end

      def aligned_length : Int32
        @chain_matches.sum(&.size)
      end

      def matched_chain_count : Int32
        @chain_matches.size
      end

      # Maps assembly 1 chain ID -> assembly 2 chain ID.
      def chain_map : Hash(String, String)
        h = {} of String => String
        @chain_matches.each { |m| h[m.chain1_id] = m.chain2_id }
        h
      end

      def to_text : String
        String.build do |io|
          io << "Quaternary Structure Alignment (QsAlign)\n"
          io << "Assembly 1: " << @name1 << "\n"
          io << "Assembly 2: " << @name2 << "\n"
          io << "Relation = " << @relation << "\n"
          io << "MatchedChains = " << matched_chain_count
          io << " AlignedLength = " << aligned_length
          io << " RMSD = " << sprintf("%.2f", @rmsd) << "A"
          io << " TM-score = " << sprintf("%.4f", @tm_score)
          io << " QS-score = " << sprintf("%.4f", @qs_score)
          io << " Identity = " << sprintf("%.1f", @sequence_identity * 100.0) << "%\n"
          io << "\nChain Mapping:\n"
          @chain_matches.each do |m|
            io << "  " << m.chain1_id << " <-> " << m.chain2_id
            io << " (pairs=" << m.size
            io << ", global_rmsd=" << sprintf("%.2f", m.global_rmsd) << "A"
            io << ", local_rmsd=" << sprintf("%.2f", m.local_rmsd) << "A"
            io << ", id=" << sprintf("%.1f", m.sequence_identity * 100.0) << "%)\n"
          end
          unless @unmatched1.empty?
            io << "Unmatched Assembly 1: " << @unmatched1.join(", ") << "\n"
          end
          unless @unmatched2.empty?
            io << "Unmatched Assembly 2: " << @unmatched2.join(", ") << "\n"
          end
        end
      end

      def to_xml : String
        rot = @transform.rotation
        sh = @transform.translation
        String.build do |io|
          io << "<QsAlignment"
          io << %( name1=") << AlignmentMetrics.xml_escape(@name1) << '"'
          io << %( name2=") << AlignmentMetrics.xml_escape(@name2) << '"'
          io << %( relation=") << @relation << '"'
          io << %( matchedChains=") << matched_chain_count << '"'
          io << %( alignedLength=") << aligned_length << '"'
          io << %( rmsd=") << sprintf("%.4f", @rmsd) << '"'
          io << %( tmScore=") << sprintf("%.4f", @tm_score) << '"'
          io << %( qsScore=") << sprintf("%.4f", @qs_score) << '"'
          io << %( identity=") << sprintf("%.4f", @sequence_identity) << '"'
          io << ">\n"
          io << "  <matrix"
          3.times { |r| 3.times { |c| io << %( mat) << (r + 1) << (c + 1) << %(=") << sprintf("%.6f", rot[r, c]) << '"' } }
          io << "/>\n"
          io << %(  <shift x=") << sprintf("%.6f", sh.x)
          io << %(" y=") << sprintf("%.6f", sh.y)
          io << %(" z=") << sprintf("%.6f", sh.z) << %("/>\n)
          @chain_matches.each do |m|
            io << %(  <chainMatch chain1=") << AlignmentMetrics.xml_escape(m.chain1_id) << '"'
            io << %( chain2=") << AlignmentMetrics.xml_escape(m.chain2_id) << '"'
            io << %( pairs=") << m.size << '"'
            io << %( globalRmsd=") << sprintf("%.4f", m.global_rmsd) << '"'
            io << %( localRmsd=") << sprintf("%.4f", m.local_rmsd) << '"'
            io << %( identity=") << sprintf("%.4f", m.sequence_identity) << %("/>\n)
          end
          io << "</QsAlignment>\n"
        end
      end
    end

    private class ChainEntry
      getter id : String
      getter index : Int32
      getter ca_atoms : Array(Atom)
      getter ca_coords : Array(Vec3)
      getter cb_coords : Array(Vec3)
      getter sequence : String
      getter centroid : Vec3

      def initialize(@id : String, @index : Int32, @ca_atoms : Array(Atom), @cb_coords : Array(Vec3))
        @ca_coords = @ca_atoms.map(&.coord)
        @sequence = String.build(@ca_atoms.size) { |io| @ca_atoms.each { |a| io << AlignmentMetrics.one_letter(a) } }
        @centroid = Superposition.centroid(@ca_coords)
      end

      def size : Int32
        @ca_atoms.size
      end
    end

    private struct SubunitPair
      getter pairs : Array({Int32, Int32})
      getter tm_score : Float64
      getter local_rmsd : Float64
      getter seq_identity : Float64

      def initialize(@pairs : Array({Int32, Int32}), @tm_score : Float64,
                     @local_rmsd : Float64, @seq_identity : Float64)
      end
    end

    def self.align(assembly1 : Structure, assembly2 : Structure, **options) : Result
      m1 = assembly1.models.first? || raise ArgumentError.new("Assembly 1 has no models")
      m2 = assembly2.models.first? || raise ArgumentError.new("Assembly 2 has no models")
      align(m1, m2,
        name1: options[:name1]? || assembly1.id,
        name2: options[:name2]? || assembly2.id,
        min_chain_length: options[:min_chain_length]? || 8,
        cluster_identity: options[:cluster_identity]? || 0.90,
        min_subunit_tm: options[:min_subunit_tm]? || 0.40,
        max_chain_rmsd: options[:max_chain_rmsd]? || 15.0,
        max_centroid_distance: options[:max_centroid_distance]? || 25.0)
    end

    def self.align(model1 : Model, model2 : Model, *,
                   name1 : String = "Assembly1",
                   name2 : String = "Assembly2",
                   min_chain_length : Int32 = 8,
                   cluster_identity : Float64 = 0.90,
                   min_subunit_tm : Float64 = 0.40,
                   max_chain_rmsd : Float64 = 15.0,
                   max_centroid_distance : Float64 = 25.0) : Result
      raise ArgumentError.new("min_chain_length must be at least 3") if min_chain_length < 3
      raise ArgumentError.new("max_chain_rmsd must be positive") unless max_chain_rmsd > 0.0
      raise ArgumentError.new("max_centroid_distance must be positive") unless max_centroid_distance > 0.0

      chains1 = extract_chains(model1, min_chain_length)
      chains2 = extract_chains(model2, min_chain_length)

      if chains1.empty? || chains2.empty?
        return Result.new(Relation::Different, [] of ChainMatch,
          chains1.map(&.id), chains2.map(&.id),
          Transform.identity, 0.0, 0.0, 0.0, 0.0, name1, name2)
      end

      # 1. Cluster equivalent subunits within each assembly.
      clusters1, map_to_rep1 = cluster_chains(chains1, cluster_identity)
      clusters2, map_to_rep2 = cluster_chains(chains2, cluster_identity)

      # 2. Align cluster representatives once per cluster pair.
      rep_aligns = {} of {Int32, Int32} => SubunitPair
      clusters1.each_with_index do |rep1_idx, c1|
        clusters2.each_with_index do |rep2_idx, c2|
          ch1 = chains1[rep1_idx]
          ch2 = chains2[rep2_idx]
          ce = CEAlign.align(ch1.ca_atoms, ch2.ca_atoms, window: {8, min_chain_length}.min)
          next if ce.size < min_chain_length
          next if ce.tm_score < min_subunit_tm
          rep_aligns[{c1, c2}] = SubunitPair.new(ce.pairs, ce.tm_score, ce.rmsd, ce.identity)
        end
      end

      # 3. Project representative alignments onto individual chain pairs.
      pair_cache = {} of {Int32, Int32} => SubunitPair
      chains1.each_with_index do |ch1, i|
        c1, to_rep1 = map_to_rep1[i]
        chains2.each_with_index do |ch2, j|
          c2, to_rep2 = map_to_rep2[j]
          next unless ra = rep_aligns[{c1, c2}]?
          pairs = project_pairs(ra.pairs, to_rep1, to_rep2)
          next if pairs.size < 3
          sup = Superposition.kabsch(pairs.map { |(a, _)| ch1.ca_coords[a] }, pairs.map { |(_, b)| ch2.ca_coords[b] })
          id_frac, _ = AlignmentMetrics.sequence_stats(ch1.ca_atoms, ch2.ca_atoms, pairs)
          pair_cache[{i, j}] = SubunitPair.new(pairs, ra.tm_score, sup.rmsd, id_frac)
        end
      end

      if pair_cache.empty?
        return Result.new(Relation::Different, [] of ChainMatch,
          chains1.map(&.id), chains2.map(&.id),
          Transform.identity, 0.0, 0.0, 0.0, 0.0, name1, name2)
      end

      # Precompute inter-chain interface contacts once for each assembly.
      contacts1 = interface_contacts(chains1)
      contacts2 = interface_contacts(chains2)
      total_len = {chains1.sum(&.size), chains2.sum(&.size)}.max

      # 4. Seed from every compatible chain pair and iterate Hungarian + Kabsch.
      seen_mappings = Set(Array({Int32, Int32})).new
      best_result : Result? = nil
      best_rank = {-1, -1.0, Float64::INFINITY, [] of {Int32, Int32}}

      chains1.size.times do |i0|
        chains2.size.times do |j0|
          next unless seed_pair = pair_cache[{i0, j0}]?
          t = Superposition.kabsch(
            seed_pair.pairs.map { |(a, _)| chains1[i0].ca_coords[a] },
            seed_pair.pairs.map { |(_, b)| chains2[j0].ca_coords[b] }
          ).transform

          mapping = [{i0, j0}]
          6.times do
            next_map = assign_chains(chains1, chains2, pair_cache, t, max_chain_rmsd, max_centroid_distance)
            break if next_map.empty?
            t = global_superpose(chains1, chains2, pair_cache, next_map)
            break if next_map == mapping
            mapping = next_map
          end

          mapping.sort!
          next if mapping.empty? || seen_mappings.includes?(mapping)
          seen_mappings << mapping

          # Final global superposition on the converged mapping.
          t = global_superpose(chains1, chains2, pair_cache, mapping)
          cand, rank = build_candidate(
            chains1, chains2, pair_cache, mapping, t,
            contacts1, contacts2, total_len, name1, name2
          )
          if better_rank?(rank, best_rank)
            best_rank = rank
            best_result = cand
          end
        end
      end

      best_result || Result.new(Relation::Different, [] of ChainMatch,
        chains1.map(&.id), chains2.map(&.id),
        Transform.identity, 0.0, 0.0, 0.0, 0.0, name1, name2)
    end

    private def self.extract_chains(model : Model, min_len : Int32) : Array(ChainEntry)
      entries = [] of ChainEntry
      model.chains.each do |ch|
        cas = [] of Atom
        cbs = [] of Vec3
        ch.residues.each do |r|
          next unless r.amino_acid?
          next unless ca = r["CA"]?
          cas << ca
          cb = r["CB"]?
          cbs << (cb ? cb.coord : ca.coord)
        end
        next if cas.size < min_len
        entries << ChainEntry.new(ch.id, entries.size, cas, cbs)
      end
      entries
    end

    # Clusters chains with sequence identity >= *threshold* (and length ratio
    # >= 0.85). Returns `{representative_chain_indices, per_chain_cluster_and_map}`
    # where `map[rep_idx] = chain_idx?`.
    private def self.cluster_chains(chains : Array(ChainEntry),
                                    threshold : Float64) : {Array(Int32), Array({Int32, Hash(Int32, Int32)})}
      reps = [] of Int32
      assignments = Array({Int32, Hash(Int32, Int32)}).new(chains.size)
      chains.each_with_index do |ch, idx|
        found_c : Int32? = nil
        found_map : Hash(Int32, Int32)? = nil
        reps.each_with_index do |rep_idx, c_idx|
          rep = chains[rep_idx]
          if ch.sequence == rep.sequence
            m = {} of Int32 => Int32
            rep.size.times { |k| m[k] = k }
            found_c = c_idx
            found_map = m
            break
          end
          ratio = {ch.size, rep.size}.min.to_f64 / {ch.size, rep.size}.max
          next if ratio < 0.85
          ident, m = seq_align_map(rep.sequence, ch.sequence)
          if ident >= threshold
            found_c = c_idx
            found_map = m
            break
          end
        end
        if found_c && found_map
          assignments << {found_c, found_map}
        else
          c_idx = reps.size
          reps << idx
          m = {} of Int32 => Int32
          ch.size.times { |k| m[k] = k }
          assignments << {c_idx, m}
        end
      end
      {reps, assignments}
    end

    # Simple global Needleman-Wunsch sequence alignment returning
    # `{identity_over_max_len, map_rep_index_to_other_index}`.
    private def self.seq_align_map(s1 : String, s2 : String) : {Float64, Hash(Int32, Int32)}
      n = s1.size
      m = s2.size
      stride = m + 1
      dp = Array(Int32).new((n + 1) * stride, 0)
      tr = Array(UInt8).new((n + 1) * stride, 0_u8)
      (1..n).each { |i| dp[i * stride] = -2 * i; tr[i * stride] = 2_u8 }
      (1..m).each { |j| dp[j] = -2 * j; tr[j] = 3_u8 }
      b1 = s1.to_slice
      b2 = s2.to_slice
      (1..n).each do |i|
        row = i * stride
        prev = (i - 1) * stride
        c1 = b1[i - 1]
        (1..m).each do |j|
          sub = c1 == b2[j - 1] ? 2 : -1
          diag = dp.unsafe_fetch(prev + j - 1) + sub
          up = dp.unsafe_fetch(prev + j) - 2
          left = dp.unsafe_fetch(row + j - 1) - 2
          if diag >= up && diag >= left
            dp[row + j] = diag
            tr[row + j] = 1_u8
          elsif up >= left
            dp[row + j] = up
            tr[row + j] = 2_u8
          else
            dp[row + j] = left
            tr[row + j] = 3_u8
          end
        end
      end
      map = {} of Int32 => Int32
      matches = 0
      i = n
      j = m
      while i > 0 || j > 0
        case tr.unsafe_fetch(i * stride + j)
        when 1
          map[i - 1] = j - 1
          matches += 1 if b1[i - 1] == b2[j - 1]
          i -= 1
          j -= 1
        when 2
          i -= 1
        else
          j -= 1
        end
      end
      {matches.to_f64 / {n, m}.max, map}
    end

    private def self.project_pairs(rep_pairs : Array({Int32, Int32}),
                                   map1 : Hash(Int32, Int32),
                                   map2 : Hash(Int32, Int32)) : Array({Int32, Int32})
      out = [] of {Int32, Int32}
      rep_pairs.each do |(r1, r2)|
        if (i = map1[r1]?) && (j = map2[r2]?)
          out << {i, j}
        end
      end
      out
    end

    # Optimal 1-to-1 chain assignment under global transform *t* using the
    # deterministic Hungarian (Kuhn–Munkres) algorithm on a padded square cost
    # matrix where unmatched chains pay `unmatched_cost`.
    private def self.assign_chains(chains1 : Array(ChainEntry), chains2 : Array(ChainEntry),
                                   pair_cache : Hash({Int32, Int32}, SubunitPair),
                                   t : Transform, max_rmsd : Float64,
                                   max_centroid : Float64) : Array({Int32, Int32})
      n1 = chains1.size
      n2 = chains2.size
      dim = n1 + n2
      unmatched_cost = max_rmsd + 10.0
      forbidden_cost = max_rmsd + 1000.0

      # Square dim x dim matrix:
      # rows 0...n1 = chains1, rows n1...dim = dummy (leave chain2 unmatched)
      # cols 0...n2 = chains2, cols n2...dim = dummy (leave chain1 unmatched)
      cost = Array.new(dim) { Array.new(dim, 0.0) }
      valid = Array.new(n1) { Array.new(n2, false) }

      n1.times do |i|
        c1 = chains1[i]
        n2.times do |j|
          c2 = chains2[j]
          if sp = pair_cache[{i, j}]?
            cdist = c1.centroid.distance(t.apply(c2.centroid))
            if cdist <= max_centroid
              g_rmsd = global_pair_rmsd(c1, c2, sp.pairs, t)
              if g_rmsd <= max_rmsd
                valid[i][j] = true
                # Strongly reward matching compatible chains with low global RMSD
                # and high sequence identity (breaks heteromer pseudo-symmetry).
                cost[i][j] = g_rmsd - 2.0 * sp.seq_identity + 3.0
                next
              end
            end
          end
          cost[i][j] = forbidden_cost
        end
        (n2...dim).each { |col| cost[i][col] = unmatched_cost }
      end
      (n1...dim).each do |row|
        n2.times { |j| cost[row][j] = unmatched_cost }
        (n2...dim).each { |col| cost[row][col] = 0.0 }
      end

      assignment = hungarian(cost)
      out = [] of {Int32, Int32}
      n1.times do |i|
        j = assignment[i]
        if j < n2 && valid[i][j]
          out << {i, j}
        end
      end
      out
    end

    # Classic O(N^3) deterministic Jonker–Volgenant / Kuhn–Munkres (Hungarian)
    # algorithm for minimum-cost square assignment.
    private def self.hungarian(cost : Array(Array(Float64))) : Array(Int32)
      n = cost.size
      u = Array(Float64).new(n + 1, 0.0)
      v = Array(Float64).new(n + 1, 0.0)
      p = Array(Int32).new(n + 1, 0)
      way = Array(Int32).new(n + 1, 0)

      (1..n).each do |i|
        p[0] = i
        j0 = 0
        minv = Array(Float64).new(n + 1, Float64::INFINITY)
        used = Array(Bool).new(n + 1, false)
        loop do
          used[j0] = true
          i0 = p[j0]
          delta = Float64::INFINITY
          j1 = 0
          (1..n).each do |j|
            next if used[j]
            cur = cost[i0 - 1][j - 1] - u[i0] - v[j]
            if cur < minv[j]
              minv[j] = cur
              way[j] = j0
            end
            if minv[j] < delta
              delta = minv[j]
              j1 = j
            end
          end
          (0..n).each do |j|
            if used[j]
              u[p[j]] += delta
              v[j] -= delta
            else
              minv[j] -= delta
            end
          end
          j0 = j1
          break if p[j0] == 0
        end
        loop do
          j1 = way[j0]
          p[j0] = p[j1]
          j0 = j1
          break if j0 == 0
        end
      end

      ans = Array(Int32).new(n, 0)
      (1..n).each { |j| ans[p[j] - 1] = j - 1 if p[j] > 0 }
      ans
    end

    private def self.global_pair_rmsd(c1 : ChainEntry, c2 : ChainEntry,
                                      pairs : Array({Int32, Int32}), t : Transform) : Float64
      return Float64::INFINITY if pairs.empty?
      sum2 = 0.0
      pairs.each { |(a, b)| sum2 += c1.ca_coords[a].distance2(t.apply(c2.ca_coords[b])) }
      Math.sqrt(sum2 / pairs.size)
    end

    private def self.global_superpose(chains1 : Array(ChainEntry), chains2 : Array(ChainEntry),
                                      pair_cache : Hash({Int32, Int32}, SubunitPair),
                                      mapping : Array({Int32, Int32})) : Transform
      fixed = [] of Vec3
      moving = [] of Vec3
      mapping.each do |(i, j)|
        sp = pair_cache[{i, j}]
        c1 = chains1[i]
        c2 = chains2[j]
        sp.pairs.each do |(a, b)|
          fixed << c1.ca_coords[a]
          moving << c2.ca_coords[b]
        end
      end
      return Transform.identity if fixed.size < 3
      Superposition.kabsch(fixed, moving).transform
    end

    # Inter-chain residue-residue Cβ (or Cα for Gly) contacts <= 12.0 Å.
    # Keyed by `{chain_a, res_a, chain_b, res_b}` with `chain_a < chain_b`.
    private def self.interface_contacts(chains : Array(ChainEntry),
                                        cutoff : Float64 = 12.0) : Hash({Int32, Int32, Int32, Int32}, Float64)
      contacts = {} of {Int32, Int32, Int32, Int32} => Float64
      cut2 = cutoff * cutoff
      chains.size.times do |a|
        cba = chains[a].cb_coords
        ((a + 1)...chains.size).each do |b|
          cbb = chains[b].cb_coords
          cba.each_with_index do |pa, ra|
            cbb.each_with_index do |pb, rb|
              d2 = pa.distance2(pb)
              if d2 <= cut2
                contacts[{a, ra, b, rb}] = Math.sqrt(d2)
              end
            end
          end
        end
      end
      contacts
    end

    # Bertoni et al. (2017) contact proximity weight: 1 for d <= 5 Å,
    # exp(-2 * ((d - 5) / 4.28)²) for 5 < d <= 12 Å.
    private def self.contact_weight(d : Float64) : Float64
      return 1.0 if d <= 5.0
      return 0.0 if d > 12.0
      x = (d - 5.0) / 4.28
      Math.exp(-2.0 * x * x)
    end

    # Computes Bertoni et al. (2017) QS-score for a chain mapping.
    private def self.compute_qs_score(chains1 : Array(ChainEntry), chains2 : Array(ChainEntry),
                                      pair_cache : Hash({Int32, Int32}, SubunitPair),
                                      mapping : Array({Int32, Int32}),
                                      contacts1 : Hash({Int32, Int32, Int32, Int32}, Float64),
                                      contacts2 : Hash({Int32, Int32, Int32, Int32}, Float64)) : Float64
      if contacts1.empty? && contacts2.empty?
        return (mapping.size == 1 && chains1.size == 1 && chains2.size == 1) ? 1.0 : 0.0
      end

      chain_map12 = {} of Int32 => Int32
      res_map12 = {} of Int32 => Hash(Int32, Int32)
      mapping.each do |(i, j)|
        chain_map12[i] = j
        rm = {} of Int32 => Int32
        pair_cache[{i, j}].pairs.each { |(a, b)| rm[a] = b }
        res_map12[i] = rm
      end

      matched_c2_keys = Set({Int32, Int32, Int32, Int32}).new
      num = 0.0
      den = 0.0

      contacts1.each do |k1, d1|
        a1, ra1, b1, rb1 = k1
        a2 = chain_map12[a1]?
        b2 = chain_map12[b1]?
        ra2 = a2 ? res_map12[a1][ra1]? : nil
        rb2 = b2 ? res_map12[b1][rb1]? : nil

        if a2 && b2 && ra2 && rb2
          k2 = a2 < b2 ? {a2, ra2, b2, rb2} : {b2, rb2, a2, ra2}
          if d2 = contacts2[k2]?
            matched_c2_keys << k2
            w = contact_weight({d1, d2}.min)
            num += w * {1.0 - (d1 - d2).abs / 12.0, 0.0}.max
            den += w
            next
          end
        end
        den += contact_weight(d1)
      end

      contacts2.each do |k2, d2|
        next if matched_c2_keys.includes?(k2)
        den += contact_weight(d2)
      end

      den > 0.0 ? (num / den).clamp(0.0, 1.0) : 0.0
    end

    private def self.build_candidate(chains1 : Array(ChainEntry), chains2 : Array(ChainEntry),
                                     pair_cache : Hash({Int32, Int32}, SubunitPair),
                                     mapping : Array({Int32, Int32}), t : Transform,
                                     contacts1 : Hash({Int32, Int32, Int32, Int32}, Float64),
                                     contacts2 : Hash({Int32, Int32, Int32, Int32}, Float64),
                                     total_len : Int32,
                                     name1 : String, name2 : String) : {Result, {Int32, Float64, Float64, Array({Int32, Int32})}}
      matches = [] of ChainMatch
      sum2 = 0.0
      total_pairs = 0
      d0 = AlignmentMetrics.tm_d0(total_len)
      inv_d02 = 1.0 / (d0 * d0)
      tm_acc = 0.0
      ident_weighted = 0.0

      matched1 = Set(Int32).new
      matched2 = Set(Int32).new
      mapping.each do |(i, j)|
        matched1 << i
        matched2 << j
        sp = pair_cache[{i, j}]
        c1 = chains1[i]
        c2 = chains2[j]
        c_sum2 = 0.0
        sp.pairs.each do |(a, b)|
          d2 = c1.ca_coords[a].distance2(t.apply(c2.ca_coords[b]))
          c_sum2 += d2
          tm_acc += 1.0 / (1.0 + d2 * inv_d02)
        end
        g_rmsd = Math.sqrt(c_sum2 / sp.pairs.size)
        sum2 += c_sum2
        total_pairs += sp.pairs.size
        ident_weighted += sp.seq_identity * sp.pairs.size
        matches << ChainMatch.new(c1.id, c2.id, i, j, sp.pairs, sp.local_rmsd, g_rmsd, sp.seq_identity)
      end

      global_rmsd = total_pairs > 0 ? Math.sqrt(sum2 / total_pairs) : 0.0
      tm_score = total_len > 0 ? tm_acc / total_len : 0.0
      mean_id = total_pairs > 0 ? ident_weighted / total_pairs : 0.0
      qs_score = compute_qs_score(chains1, chains2, pair_cache, mapping, contacts1, contacts2)

      unmatched1 = chains1.reject { |c| matched1.includes?(c.index) }.map(&.id)
      unmatched2 = chains2.reject { |c| matched2.includes?(c.index) }.map(&.id)

      n1 = chains1.size
      n2 = chains2.size
      relation = if mapping.empty?
                   Relation::Different
                 elsif mapping.size == n1 && n1 == n2
                   Relation::Equivalent
                 elsif mapping.size == {n1, n2}.min
                   Relation::PartialComplete
                 else
                   Relation::PartialIncomplete
                 end

      res = Result.new(relation, matches, unmatched1, unmatched2, t, global_rmsd, tm_score, qs_score, mean_id, name1, name2)
      combined_quality = tm_score + 0.25 * qs_score + 0.15 * mean_id
      rank = {mapping.size, combined_quality, global_rmsd, mapping}
      {res, rank}
    end

    private def self.better_rank?(a : {Int32, Float64, Float64, Array({Int32, Int32})},
                                  b : {Int32, Float64, Float64, Array({Int32, Int32})}) : Bool
      return true if a[0] > b[0]
      return false if a[0] < b[0]
      return true if a[1] > b[1] + 1e-6
      return false if a[1] < b[1] - 1e-6
      return true if a[2] < b[2] - 1e-6
      return false if a[2] > b[2] + 1e-6
      a[3] < b[3]
    end
  end
end
