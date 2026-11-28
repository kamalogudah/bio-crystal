require "./entities"
require "./superposition"
require "./alignment"
require "./ce_align"
require "./fatcat"

module Bio::Structure
  # Deterministic block-based multiple structure alignment of `N >= 2` protein
  # chains on CA atoms.
  #
  # ```
  # msa = Bio::Structure::MultipleAlignment.align(
  #   [ca_ubq, ca_ndd, ca_pga],
  #   names: ["1UBQ:A", "1NDD:A", "1PGA:A"]
  # )
  # msa.core_length # => conserved core columns shared by all structures
  # msa.core_rmsd   # => mean pairwise RMSD over core columns (Å)
  # msa.tm_score    # => mean pairwise TM-score in the common frame
  # msa.blocks      # => contiguous ungapped alignment blocks
  # msa.transforms  # => rigid transform per structure into the common frame
  # msa.to_fasta    # => structure-derived multiple sequence alignment
  # ```
  #
  # ## Algorithm and Determinism
  #
  # 1. **All-vs-all pairwise alignment**: computes pairwise structural
  #    alignments (`:ce`, `:ce_cp`, or `:fatcat_rigid`) between every pair of
  #    input chains `(i, j)` with `i < j`.
  # 2. **UPGMA guide tree**: clusters structures on pairwise distance
  #    `1 - TM-score`, breaking ties deterministically by smallest
  #    `(min_member_a, min_member_b)` index pair.
  # 3. **Progressive consensus-profile alignment**: merges sub-alignments along
  #    the guide tree. At each merge, the initial relative transform is seeded
  #    from the highest-TM cross-cluster pairwise alignment (tie-break: lowest
  #    `(i, j)`), then refined by alternating Kabsch superposition and
  #    semi-global DP on the two clusters' consensus CA coordinates.
  # 4. **Iterative leave-one-out Procrustes refinement**: repeatedly superposes
  #    each structure onto the consensus coordinates of the remaining structures
  #    and re-aligns its residues by semi-global DP until convergence.
  # 5. **Optional seeded Monte Carlo refinement**: when `mc_steps > 0`,
  #    proposes subset-seeded frame perturbations using `Random.new(seed)`,
  #    accepting moves that strictly improve `(core_length, tm_score, -core_rmsd)`.
  # 6. **Block extraction**: partitions alignment columns into maximal
  #    contiguous ungapped blocks (constant structure-occupancy mask with
  #    unit index steps). Structure 0 is always fixed at `Transform.identity`.
  #
  # Under any fixed `seed` (and by default with `mc_steps: 0`), repeated runs
  # on the same input produce identical blocks, columns, RMSDs, and transforms.
  module MultipleAlignment
    enum PairwiseMethod
      CE
      CECP
      FatcatRigid
    end

    # A contiguous ungapped block of aligned columns across a subset (or all)
    # of the structures in a multiple structure alignment.
    struct Block
      # Column entries: `columns[col][struct_idx]` is the 0-based CA index or
      # `nil` when that structure does not participate in this block.
      getter columns : Array(Array(Int32?))
      # Mean pairwise Cα RMSD (Å) across all participating structure pairs in
      # this block.
      getter rmsd : Float64
      # Indices of structures participating in every column of this block.
      getter participants : Array(Int32)
      # Total number of structures in the parent multiple alignment.
      getter structure_count : Int32

      def initialize(@columns : Array(Array(Int32?)), @rmsd : Float64,
                     @participants : Array(Int32), @structure_count : Int32)
      end

      def length : Int32
        @columns.size
      end

      def size : Int32
        @columns.size
      end

      # True when every structure in the multiple alignment participates in
      # this block (a conserved core block).
      def core? : Bool
        @participants.size == @structure_count
      end
    end

    class Result
      getter names : Array(String)
      getter atoms : Array(Array(Atom))
      getter columns : Array(Array(Int32?))
      getter blocks : Array(Block)
      getter transforms : Array(Transform)
      getter core_length : Int32
      getter core_rmsd : Float64
      getter rmsd : Float64
      getter tm_score : Float64
      getter seed : Int64

      def initialize(@names : Array(String), @atoms : Array(Array(Atom)),
                     @columns : Array(Array(Int32?)), @blocks : Array(Block),
                     @transforms : Array(Transform), @core_length : Int32,
                     @core_rmsd : Float64, @rmsd : Float64, @tm_score : Float64,
                     @seed : Int64)
      end

      def structure_count : Int32
        @atoms.size
      end

      # Total number of aligned columns (core and partial).
      def length : Int32
        @columns.size
      end

      # Only the blocks in which every structure participates.
      def core_blocks : Array(Block)
        @blocks.select(&.core?)
      end

      # Exports the structural alignment as a gapped FASTA multiple sequence
      # alignment.
      def to_fasta(*, width : Int32 = 60) : String
        raise ArgumentError.new("width must be positive") if width <= 0
        String.build do |io|
          @names.each_with_index do |name, s|
            io << '>' << name << '\n'
            seq = String.build(@columns.size) do |buf|
              @columns.each do |col|
                if idx = col[s]
                  buf << AlignmentMetrics.one_letter(@atoms[s][idx])
                else
                  buf << '-'
                end
              end
            end
            pos = 0
            while pos < seq.size
              io << seq[pos, width] << '\n'
              pos += width
            end
          end
        end
      end

      # Human-readable summary with block table and wrapped multiple sequence
      # alignment.
      def to_text(*, width : Int32 = 60) : String
        raise ArgumentError.new("width must be positive") if width <= 0
        String.build do |io|
          io << "Multiple Structure Alignment (" << structure_count << " structures)\n"
          io << "Length = " << length
          io << " CoreLength = " << @core_length
          io << " CoreRMSD = " << sprintf("%.2f", @core_rmsd) << "A"
          io << " MeanRMSD = " << sprintf("%.2f", @rmsd) << "A"
          io << " MeanTM = " << sprintf("%.4f", @tm_score)
          io << " Blocks = " << @blocks.size << " (Core=" << core_blocks.size << ")\n"
          io << "\n"
          @names.each_with_index do |name, s|
            io << "  [" << s << "] " << name << " (Size=" << @atoms[s].size << ")\n"
          end
          io << "\n"
          pos = 0
          while pos < @columns.size
            slice = @columns[pos, width]
            @names.each_with_index do |name, s|
              label = name.size > 12 ? name[0, 12] : name
              io << sprintf("%-12s ", label)
              slice.each do |col|
                if idx = col[s]
                  io << AlignmentMetrics.one_letter(@atoms[s][idx])
                else
                  io << '-'
                end
              end
              io << '\n'
            end
            io << "             "
            slice.each do |col|
              io << (col.all? { |x| !x.nil? } ? '*' : ' ')
            end
            io << "\n\n"
            pos += width
          end
        end
      end

      # Exports the block-based multiple alignment in XML format.
      def to_xml : String
        String.build do |io|
          io << "<MultipleAlignment"
          io << %( structures=") << structure_count << '"'
          io << %( length=") << length << '"'
          io << %( coreLength=") << @core_length << '"'
          io << %( coreRmsd=") << sprintf("%.4f", @core_rmsd) << '"'
          io << %( rmsd=") << sprintf("%.4f", @rmsd) << '"'
          io << %( tmScore=") << sprintf("%.4f", @tm_score) << '"'
          io << %( blockNum=") << @blocks.size << '"'
          io << %( seed=") << @seed << '"'
          io << ">\n"
          @names.each_with_index do |name, s|
            rot = @transforms[s].rotation
            sh = @transforms[s].translation
            io << %(  <structure index=") << s << %(" name=") << AlignmentMetrics.xml_escape(name)
            io << %(" size=") << @atoms[s].size << %(">\n)
            io << "    <matrix"
            3.times { |r| 3.times { |c| io << %( mat) << (r + 1) << (c + 1) << %(=") << sprintf("%.6f", rot[r, c]) << '"' } }
            io << "/>\n"
            io << %(    <shift x=") << sprintf("%.6f", sh.x)
            io << %(" y=") << sprintf("%.6f", sh.y)
            io << %(" z=") << sprintf("%.6f", sh.z) << %("/>\n)
            io << "  </structure>\n"
          end
          @blocks.each_with_index do |blk, bidx|
            io << %(  <block blockNr=") << bidx << %(" length=") << blk.length
            io << %(" core=") << (blk.core? ? "true" : "false")
            io << %(" rmsd=") << sprintf("%.4f", blk.rmsd) << %(">\n)
            blk.columns.each_with_index do |col, cidx|
              io << %(    <col colNr=") << cidx << %(">)
              col.each_with_index do |ridx, s|
                if ridx
                  lbl = AlignmentMetrics.residue_label(@atoms[s][ridx], ridx)
                  io << %(<res struct=") << s << %(" index=") << ridx << %(" pdbres=") << AlignmentMetrics.xml_escape(lbl) << %("/>)
                end
              end
              io << "</col>\n"
            end
            io << "  </block>\n"
          end
          io << "</MultipleAlignment>\n"
        end
      end
    end

    private struct PairData
      getter pairs : Array({Int32, Int32})
      getter tm_score : Float64
      getter transform : Transform

      def initialize(@pairs : Array({Int32, Int32}), @tm_score : Float64, @transform : Transform)
      end
    end

    private class Cluster
      property members : Array(Int32)
      property columns : Array(Array(Int32?))
      property transforms : Array(Transform)

      def initialize(@members : Array(Int32), @columns : Array(Array(Int32?)), @transforms : Array(Transform))
      end

      def min_member : Int32
        @members.min
      end
    end

    # Aligns an array of CA atom lists (`structures.size >= 2`).
    def self.align(structures : Array(Array(Atom)), *,
                   names : Array(String)? = nil,
                   method : PairwiseMethod = PairwiseMethod::CE,
                   window : Int32 = 8,
                   max_distance : Float64 = 5.0,
                   max_iterations : Int32 = 8,
                   mc_steps : Int32 = 0,
                   seed : Int64 = 0_i64) : Result
      n = structures.size
      raise ArgumentError.new("MultipleAlignment needs at least 2 structures (got #{n})") if n < 2
      raise ArgumentError.new("window must be at least 3") if window < 3
      raise ArgumentError.new("max_distance must be positive") unless max_distance > 0.0
      raise ArgumentError.new("max_iterations must not be negative") if max_iterations < 0
      raise ArgumentError.new("mc_steps must not be negative") if mc_steps < 0
      if names && names.size != n
        raise ArgumentError.new("Expected #{n} names, got #{names.size}")
      end
      structures.each_with_index do |s, idx|
        if s.size < window
          raise ArgumentError.new("Structure #{idx} has #{s.size} CA atoms, need at least #{window}")
        end
      end

      labels = names || Array.new(n) { |i| "S#{i + 1}" }
      coords = structures.map { |s| s.map(&.coord) }

      # 1. All-vs-all pairwise alignments.
      pairwise = compute_pairwise(structures, method, window)

      # 2. Progressive consensus alignment along a deterministic UPGMA tree.
      columns, transforms = progressive_align(coords, pairwise)

      # 3. Iterative leave-one-out consensus refinement.
      columns, transforms = refine_consensus(coords, columns, transforms, max_distance, max_iterations)

      # 4. Optional deterministic seeded Monte Carlo refinement.
      if mc_steps > 0 && n >= 2
        columns, transforms = mc_refine(coords, columns, transforms, max_distance, mc_steps, seed)
      end

      # Canonical frame: fix structure 0 at Transform.identity.
      transforms = normalize_frame(transforms)

      # 5. Extract contiguous ungapped blocks and compute quality statistics.
      blocks = extract_blocks(coords, columns, transforms)
      core_len, core_rmsd, mean_rmsd, mean_tm = evaluate(coords, columns, transforms)

      Result.new(labels, structures, columns, blocks, transforms, core_len, core_rmsd, mean_rmsd, mean_tm, seed)
    end

    # Convenience overload accepting `Chain` objects (extracts amino-acid CA atoms).
    def self.align(chains : Array(Chain), **options) : Result
      atoms = chains.map do |ch|
        ch.residues.select(&.amino_acid?).compact_map { |r| r["CA"]? }
      end
      names = options[:names]? || chains.map(&.id)
      align(atoms,
        names: names,
        method: options[:method]? || PairwiseMethod::CE,
        window: options[:window]? || 8,
        max_distance: options[:max_distance]? || 5.0,
        max_iterations: options[:max_iterations]? || 8,
        mc_steps: options[:mc_steps]? || 0,
        seed: options[:seed]? || 0_i64)
    end

    private def self.compute_pairwise(structures : Array(Array(Atom)), method : PairwiseMethod,
                                      window : Int32) : Hash({Int32, Int32}, PairData)
      n = structures.size
      map = {} of {Int32, Int32} => PairData
      n.times do |i|
        ((i + 1)...n).each do |j|
          data = case method
                 in .ce?
                   r = CEAlign.align(structures[i], structures[j], window: window)
                   PairData.new(r.pairs, r.tm_score, r.transform)
                 in .cecp?
                   r = CEAlign.align_cp(structures[i], structures[j], window: window)
                   PairData.new(r.pairs, r.tm_score, r.transform)
                 in .fatcat_rigid?
                   r = FATCAT.align_rigid(structures[i], structures[j], fragment_length: window)
                   PairData.new(r.pairs, r.tm_score, r.transform)
                 end
          map[{i, j}] = data
        end
      end
      map
    end

    private def self.pair_transform(pairwise : Hash({Int32, Int32}, PairData), a : Int32, b : Int32) : {Transform, Float64}
      if a < b
        pd = pairwise[{a, b}]
        {pd.transform, pd.tm_score}
      else
        pd = pairwise[{b, a}]
        {pd.transform.inverse, pd.tm_score}
      end
    end

    private def self.progressive_align(coords : Array(Array(Vec3)),
                                       pairwise : Hash({Int32, Int32}, PairData)) : {Array(Array(Int32?)), Array(Transform)}
      n = coords.size
      clusters = Array.new(n) do |i|
        cols = Array.new(coords[i].size) { |r| [r.as(Int32?)] }
        Cluster.new([i], cols, [Transform.identity])
      end

      while clusters.size > 1
        # UPGMA distance between clusters: average (1 - TM-score).
        # Deterministic tie-break: smallest (min_member_a, min_member_b).
        best_a = 0
        best_b = 1
        best_dist = Float64::INFINITY
        best_key = {Int32::MAX, Int32::MAX}

        clusters.size.times do |a|
          ((a + 1)...clusters.size).each do |b|
            dist_sum = 0.0
            count = 0
            clusters[a].members.each do |mi|
              clusters[b].members.each do |mj|
                _, tm = pair_transform(pairwise, mi, mj)
                dist_sum += 1.0 - tm
                count += 1
              end
            end
            d = dist_sum / count
            ma = clusters[a].min_member
            mb = clusters[b].min_member
            key = ma < mb ? {ma, mb} : {mb, ma}
            if d < best_dist - 1e-12 || ((d - best_dist).abs <= 1e-12 && key < best_key)
              best_dist = d
              best_key = key
              best_a = a
              best_b = b
            end
          end
        end

        merged = merge_clusters(coords, clusters[best_a], clusters[best_b], pairwise)
        clusters[best_a] = merged
        clusters.delete_at(best_b)
      end

      root = clusters[0]
      # Reorder columns/transforms back to structure indices 0...n.
      order = Array(Int32).new(n, 0)
      root.members.each_with_index { |m, pos| order[m] = pos }
      final_transforms = Array.new(n) { |i| root.transforms[order[i]] }
      final_columns = root.columns.map do |col|
        Array.new(n) { |i| col[order[i]] }
      end
      {final_columns, final_transforms}
    end

    private def self.merge_clusters(coords : Array(Array(Vec3)), c1 : Cluster, c2 : Cluster,
                                    pairwise : Hash({Int32, Int32}, PairData)) : Cluster
      # Seed relative transform from the highest-TM cross-cluster pair.
      best_tm = -1.0
      best_seed = Transform.identity
      best_pair = {Int32::MAX, Int32::MAX}
      c1.members.each_with_index do |m1, idx1|
        c2.members.each_with_index do |m2, idx2|
          t12, tm = pair_transform(pairwise, m1, m2)
          key = {m1, m2}
          if tm > best_tm + 1e-12 || ((tm - best_tm).abs <= 1e-12 && key < best_pair)
            best_tm = tm
            best_pair = key
            best_seed = c1.transforms[idx1].compose(t12).compose(c2.transforms[idx2].inverse)
          end
        end
      end

      p1 = consensus_coords(coords, c1)
      p2 = consensus_coords(coords, c2)

      # Iteratively align consensus coordinates of c2 onto c1.
      t_rel = best_seed
      matched = [] of {Int32, Int32}
      4.times do
        moved2 = p2.map { |p| t_rel.apply(p) }
        matched = dp_coords(p1, moved2, d_scale: 3.0, gap: 0.25, max_dist: 5.5)
        break if matched.size < 3
        sup = Superposition.kabsch(matched.map { |(i, _)| p1[i] }, matched.map { |(_, j)| p2[j] })
        t_rel = sup.transform
      end

      # Merge columns preserving sequential order of both clusters.
      n1 = c1.members.size
      n2 = c2.members.size
      nil1 = Array(Int32?).new(n1, nil)
      nil2 = Array(Int32?).new(n2, nil)
      merged_cols = [] of Array(Int32?)
      i_cur = 0
      j_cur = 0
      matched.each do |(i, j)|
        while i_cur < i
          merged_cols << (c1.columns[i_cur] + nil2)
          i_cur += 1
        end
        while j_cur < j
          merged_cols << (nil1 + c2.columns[j_cur])
          j_cur += 1
        end
        merged_cols << (c1.columns[i] + c2.columns[j])
        i_cur = i + 1
        j_cur = j + 1
      end
      while i_cur < c1.columns.size
        merged_cols << (c1.columns[i_cur] + nil2)
        i_cur += 1
      end
      while j_cur < c2.columns.size
        merged_cols << (nil1 + c2.columns[j_cur])
        j_cur += 1
      end

      new_members = c1.members + c2.members
      new_transforms = c1.transforms + c2.transforms.map { |t| t_rel.compose(t) }
      Cluster.new(new_members, merged_cols, new_transforms)
    end

    private def self.consensus_coords(coords : Array(Array(Vec3)), cluster : Cluster) : Array(Vec3)
      cluster.columns.map do |col|
        sum = Vec3::ZERO
        cnt = 0
        col.each_with_index do |ridx, mpos|
          next unless ridx
          m = cluster.members[mpos]
          sum += cluster.transforms[mpos].apply(coords[m][ridx])
          cnt += 1
        end
        cnt > 0 ? sum / cnt : Vec3::ZERO
      end
    end

    # Iterative leave-one-out consensus superposition and DP re-alignment.
    private def self.refine_consensus(coords : Array(Array(Vec3)), columns : Array(Array(Int32?)),
                                      transforms : Array(Transform), max_distance : Float64,
                                      max_iterations : Int32) : {Array(Array(Int32?)), Array(Transform)}
      n = coords.size
      cur_cols = columns.map(&.dup)
      cur_trans = transforms.dup

      max_iterations.times do
        changed = false
        n.times do |s|
          # Build leave-one-out consensus columns (columns with >= 1 other structure).
          loo_col_indices = [] of Int32
          loo_points = [] of Vec3
          cur_cols.each_with_index do |col, cidx|
            sum = Vec3::ZERO
            cnt = 0
            n.times do |other|
              next if other == s
              if ridx = col[other]
                sum += cur_trans[other].apply(coords[other][ridx])
                cnt += 1
              end
            end
            if cnt > 0
              loo_col_indices << cidx
              loo_points << (sum / cnt)
            end
          end
          next if loo_points.size < 3

          # Recompute transform for structure s on shared columns with LOO consensus.
          fixed_pts = [] of Vec3
          moving_pts = [] of Vec3
          loo_col_indices.each_with_index do |cidx, k|
            if ridx = cur_cols[cidx][s]
              fixed_pts << loo_points[k]
              moving_pts << coords[s][ridx]
            end
          end
          if fixed_pts.size >= 3
            cur_trans[s] = Superposition.kabsch(fixed_pts, moving_pts).transform
          end

          # Re-align structure s to LOO consensus columns.
          moved_s = coords[s].map { |p| cur_trans[s].apply(p) }
          aligned = dp_coords(loo_points, moved_s, d_scale: 3.0, gap: 0.25, max_dist: max_distance)
          next if aligned.size < 3

          # Update transform from the newly aligned pairs.
          new_t = Superposition.kabsch(
            aligned.map { |(k, _)| loo_points[k] },
            aligned.map { |(_, r)| coords[s][r] }
          ).transform

          # Rebuild columns incorporating structure s's updated residue assignments.
          new_cols = rebuild_columns_for(cur_cols, loo_col_indices, aligned, s, n)
          if new_cols != cur_cols
            cur_cols = new_cols
            cur_trans[s] = new_t
            changed = true
          else
            cur_trans[s] = new_t
          end
        end
        break unless changed
      end

      # Compact out any columns that have only 0 entries.
      cur_cols.reject! { |col| col.all?(&.nil?) }
      {cur_cols, cur_trans}
    end

    private def self.rebuild_columns_for(cols : Array(Array(Int32?)), loo_indices : Array(Int32),
                                         aligned : Array({Int32, Int32}), s : Int32, n : Int32) : Array(Array(Int32?))
      # Map from original column index -> new residue index for structure s.
      assigned = {} of Int32 => Int32
      aligned.each { |(k, r)| assigned[loo_indices[k]] = r }

      out = [] of Array(Int32?)
      cols.each_with_index do |col, cidx|
        has_other = false
        n.times do |other|
          if other != s && !col[other].nil?
            has_other = true
            break
          end
        end
        next unless has_other
        row = col.dup
        row[s] = assigned[cidx]?
        out << row
      end
      out
    end

    # Deterministic seeded Monte Carlo refinement: tries random seed-structure
    # reference frames and keeps any solution that improves (core_length, tm_score, -core_rmsd).
    private def self.mc_refine(coords : Array(Array(Vec3)), columns : Array(Array(Int32?)),
                               transforms : Array(Transform), max_distance : Float64,
                               mc_steps : Int32, seed : Int64) : {Array(Array(Int32?)), Array(Transform)}
      rng = Random.new(seed)
      n = coords.size
      best_cols = columns
      best_trans = transforms
      best_core_len, best_core_rmsd, _, best_tm = evaluate(coords, best_cols, best_trans)

      mc_steps.times do
        # Pick a random reference structure and perturb the consensus ordering.
        ref = rng.rand(n)
        cand_cols = best_cols.map(&.dup)
        cand_trans = best_trans.dup
        # Randomly shift a subset of columns out of ref to test alternative local optimum.
        if cand_cols.size > 6
          drop_idx = rng.rand(cand_cols.size)
          cand_cols[drop_idx][ref] = nil
        end
        cand_cols, cand_trans = refine_consensus(coords, cand_cols, cand_trans, max_distance, 3)
        c_len, c_rmsd, _, c_tm = evaluate(coords, cand_cols, cand_trans)
        better = c_len > best_core_len ||
                 (c_len == best_core_len && c_tm > best_tm + 1e-6) ||
                 (c_len == best_core_len && (c_tm - best_tm).abs <= 1e-6 && c_rmsd < best_core_rmsd - 1e-6)
        if better
          best_cols = cand_cols
          best_trans = cand_trans
          best_core_len = c_len
          best_core_rmsd = c_rmsd
          best_tm = c_tm
        end
      end
      {best_cols, best_trans}
    end

    private def self.normalize_frame(transforms : Array(Transform)) : Array(Transform)
      return transforms if transforms.empty?
      inv0 = transforms[0].inverse
      transforms.map { |t| inv0.compose(t) }
    end

    # Partitions alignment columns into maximal contiguous ungapped blocks.
    private def self.extract_blocks(coords : Array(Array(Vec3)), columns : Array(Array(Int32?)),
                                    transforms : Array(Transform)) : Array(Block)
      n = coords.size
      blocks = [] of Block
      current = [] of Array(Int32?)
      cur_participants = [] of Int32

      flush = -> {
        unless current.empty? || cur_participants.size < 2
          b_rmsd = block_mean_pairwise_rmsd(coords, current, transforms, cur_participants)
          blocks << Block.new(current, b_rmsd, cur_participants, n)
        end
        current = [] of Array(Int32?)
        cur_participants = [] of Int32
      }

      columns.each do |col|
        parts = [] of Int32
        col.each_with_index { |r, s| parts << s if r }
        if parts.size < 2
          flush.call
          next
        end
        if current.empty?
          current << col
          cur_participants = parts
        elsif parts == cur_participants && contiguous_step?(current.last, col, parts)
          current << col
        else
          flush.call
          current << col
          cur_participants = parts
        end
      end
      flush.call
      blocks
    end

    private def self.contiguous_step?(prev_col : Array(Int32?), next_col : Array(Int32?),
                                      parts : Array(Int32)) : Bool
      parts.all? do |s|
        a = prev_col[s]
        b = next_col[s]
        !a.nil? && !b.nil? && b == a + 1
      end
    end

    private def self.block_mean_pairwise_rmsd(coords : Array(Array(Vec3)), cols : Array(Array(Int32?)),
                                              transforms : Array(Transform), parts : Array(Int32)) : Float64
      return 0.0 if cols.empty? || parts.size < 2
      rmsd_sum = 0.0
      pair_cnt = 0
      parts.size.times do |a|
        sa = parts[a]
        ta = transforms[sa]
        ((a + 1)...parts.size).each do |b|
          sb = parts[b]
          tb = transforms[sb]
          sum2 = 0.0
          cols.each do |col|
            pa = ta.apply(coords[sa][col[sa].not_nil!])
            pb = tb.apply(coords[sb][col[sb].not_nil!])
            sum2 += pa.distance2(pb)
          end
          rmsd_sum += Math.sqrt(sum2 / cols.size)
          pair_cnt += 1
        end
      end
      pair_cnt > 0 ? rmsd_sum / pair_cnt : 0.0
    end

    private def self.evaluate(coords : Array(Array(Vec3)), columns : Array(Array(Int32?)),
                              transforms : Array(Transform)) : {Int32, Float64, Float64, Float64}
      n = coords.size
      core_cols = columns.select { |col| col.all? { |x| !x.nil? } }
      core_len = core_cols.size
      all_parts = (0...n).to_a
      core_rmsd = block_mean_pairwise_rmsd(coords, core_cols, transforms, all_parts)

      rmsd_sum = 0.0
      tm_sum = 0.0
      pair_cnt = 0
      n.times do |a|
        ta = transforms[a]
        ((a + 1)...n).each do |b|
          tb = transforms[b]
          d0 = AlignmentMetrics.tm_d0({coords[a].size, coords[b].size}.min)
          inv_d02 = 1.0 / (d0 * d0)
          sum2 = 0.0
          tm_acc = 0.0
          shared = 0
          columns.each do |col|
            ra = col[a]
            rb = col[b]
            next unless ra && rb
            d2 = ta.apply(coords[a][ra]).distance2(tb.apply(coords[b][rb]))
            sum2 += d2
            tm_acc += 1.0 / (1.0 + d2 * inv_d02)
            shared += 1
          end
          if shared > 0
            rmsd_sum += Math.sqrt(sum2 / shared)
            tm_sum += tm_acc / {coords[a].size, coords[b].size}.min
          end
          pair_cnt += 1
        end
      end
      mean_rmsd = pair_cnt > 0 ? rmsd_sum / pair_cnt : 0.0
      mean_tm = pair_cnt > 0 ? tm_sum / pair_cnt : 0.0
      {core_len, core_rmsd, mean_rmsd, mean_tm}
    end

    private def self.dp_coords(pa : Array(Vec3), pb : Array(Vec3), *,
                               d_scale : Float64 = 3.0, gap : Float64 = 0.25,
                               max_dist : Float64 = 5.0) : Array({Int32, Int32})
      n = pa.size
      m = pb.size
      return [] of {Int32, Int32} if n == 0 || m == 0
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
      pairs.select { |(x, y)| pa.unsafe_fetch(x).distance2(pb.unsafe_fetch(y)) < max_d2 }
    end
  end
end
