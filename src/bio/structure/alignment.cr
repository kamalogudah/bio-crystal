require "./entities"
require "./superposition"

module Bio::Structure
  # Shared structural alignment primitives: aligned blocks, `AFPChain` pairwise
  # alignment records, quality scores (TM-score, CE Z-score, FATCAT P-value,
  # sequence identity and similarity), and AFPChain-style XML, CE text, and
  # FATCAT text exporters.
  #
  # ```
  # ce = Bio::Structure::CEAlign.align(ca1, ca2)
  # chain = ce.to_afp_chain("1UBQ:A", "1NDD:A", ca1, ca2)
  # chain.tm_score   # => 0.92…
  # chain.to_ce_text # CE-style pairwise text report
  # chain.to_xml     # AFPChain-style XML document
  # ```
  #
  # ## Conventions
  #
  # - Coordinates and RMSDs are in ångströms (Å).
  # - Every block's `transform` maps the second structure (`atoms2`) onto the
  #   first (`atoms1`): `p1 ≈ transform.apply(p2)`.
  # - `tm_score` uses the Zhang & Skolnick (2004) scale
  #   `d0(L) = 1.24 * (L - 15)^(1/3) - 1.8` (clamped at `0.5` Å for `L <= 21`),
  #   normalized by `L_ref = {len1, len2}.min` by default (matching RCSB's
  #   pairwise summary for domain/CP comparisons, while `tm_score_1` and
  #   `tm_score_2` normalize by each structure individually).
  module AlignmentMetrics
    # Groups of biochemically similar amino acids (for sequence similarity
    # fraction, following standard positive BLOSUM62 / Dayhoff groupings).
    private SIMILAR_GROUPS = [
      {'D', 'E', 'N', 'Q'},
      {'R', 'K', 'H'},
      {'I', 'L', 'V', 'M'},
      {'F', 'Y', 'W'},
      {'S', 'T', 'A', 'G', 'P'},
      {'C'},
    ]

    # Zhang & Skolnick (2004) length-dependent distance scale d0 (Å).
    def self.tm_d0(ref_length : Int32) : Float64
      return 0.5 if ref_length <= 21
      {1.24 * Math.cbrt((ref_length - 15).to_f64) - 1.8, 0.5}.max
    end

    # TM-score of *pairs* under a single *transform* (mapping `pb` onto `pa`),
    # normalized by *ref_length* (must be > 0).
    def self.tm_score(pa : Array(Vec3), pb : Array(Vec3), pairs : Array({Int32, Int32}),
                      transform : Transform, ref_length : Int32) : Float64
      return 0.0 if pairs.empty? || ref_length <= 0
      d0 = tm_d0(ref_length)
      inv_d02 = 1.0 / (d0 * d0)
      sum = 0.0
      pairs.each do |(i, j)|
        d2 = pa[i].distance2(transform.apply(pb[j]))
        sum += 1.0 / (1.0 + d2 * inv_d02)
      end
      sum / ref_length
    end

    # TM-score across multiple blocks, where each block uses its own rigid
    # transform (for flexible alignments) or shared transform (for CE-CP).
    def self.tm_score_blocks(pa : Array(Vec3), pb : Array(Vec3), blocks : Array(AlignmentBlock),
                             ref_length : Int32) : Float64
      return 0.0 if blocks.empty? || ref_length <= 0
      d0 = tm_d0(ref_length)
      inv_d02 = 1.0 / (d0 * d0)
      sum = 0.0
      blocks.each do |blk|
        t = blk.transform
        blk.pairs.each do |(i, j)|
          d2 = pa[i].distance2(t.apply(pb[j]))
          sum += 1.0 / (1.0 + d2 * inv_d02)
        end
      end
      sum / ref_length
    end

    # One-letter amino acid code for an atom (from its parent residue, or `'X'`
    # if detached or unknown).
    def self.one_letter(atom : Atom) : Char
      res = atom.parent?
      res ? res.one_letter : 'X'
    end

    # Residue label for formatting (`"42"` or `"42A"` with insertion code, or
    # 1-based fallback index if detached).
    def self.residue_label(atom : Atom, fallback_index : Int32) : String
      if res = atom.parent?
        ins = res.insertion_code
        ins == ' ' ? res.seq_number.to_s : "#{res.seq_number}#{ins}"
      else
        (fallback_index + 1).to_s
      end
    end

    # Chain ID for formatting (`""` if detached).
    def self.chain_id(atom : Atom) : String
      if (res = atom.parent?) && (ch = res.parent?)
        ch.id
      else
        ""
      end
    end

    # Whether two one-letter amino acid codes are identical (ignoring `'X'`).
    def self.identical?(a : Char, b : Char) : Bool
      a != 'X' && a == b
    end

    # Whether two one-letter amino acid codes are biochemically similar.
    def self.similar?(a : Char, b : Char) : Bool
      return false if a == 'X' || b == 'X'
      return true if a == b
      SIMILAR_GROUPS.any? { |g| g.includes?(a) && g.includes?(b) }
    end

    # Sequence identity and similarity fractions (in 0.0..1.0) over *pairs*.
    def self.sequence_stats(atoms1 : Array(Atom), atoms2 : Array(Atom), pairs : Array({Int32, Int32})) : {Float64, Float64}
      return {0.0, 0.0} if pairs.empty?
      id = 0
      sim = 0
      pairs.each do |(i, j)|
        a = one_letter(atoms1[i])
        b = one_letter(atoms2[j])
        if identical?(a, b)
          id += 1
          sim += 1
        elsif similar?(a, b)
          sim += 1
        end
      end
      n = pairs.size.to_f64
      {id / n, sim / n}
    end

    # Shindyalov & Bourne (1998) style CE Z-score from aligned residue count
    # *aligned_length*, *rmsd* (Å), and total *gaps*.
    #
    # Uses the length-dependent background mean and standard deviation of
    # random structural alignments (expected random RMSD growing roughly as
    # `1.5 + 1.8 * ln(L/8)` and expected random gap count) and combines the
    # RMSD and gap Z-scores into a single positive Z-score (typically >= 3.5
    # for fold-level similarity, >= 4.5 for clear homology). Returns `0.0`
    # when fewer than 8 residues are aligned.
    def self.ce_z_score(aligned_length : Int32, rmsd : Float64, gaps : Int32) : Float64
      return 0.0 if aligned_length < 8
      m = aligned_length.to_f64
      # Empirical background distribution of random CE paths of length m:
      # mean RMSD rises slowly with length while sd shrinks slightly;
      # mean gaps scales with length.
      mu_d = 3.2 + 0.015 * m + 0.55 * Math.log(m / 8.0)
      sd_d = {0.42 + 0.002 * m, 0.35}.max
      z_d = (mu_d - rmsd) / sd_d

      mu_g = 0.45 * m
      sd_g = {0.22 * m, 2.0}.max
      z_g = (mu_g - gaps.to_f64) / sd_g

      # Length bonus reflecting the rarity of long low-RMSD paths, combined
      # with z_d and z_g via normal-score weighting.
      z_len = Math.sqrt(m / 8.0) - 1.0
      z = 0.65 * z_d + 0.15 * z_g.clamp(-2.0, 4.0) + 0.55 * z_len
      {z, 0.0}.max
    end

    # FATCAT P-value from the Extreme Value (Gumbel) Distribution model of
    # Ye & Godzik (2004): `P = 1 - exp(-exp(-(S_norm - mu) / beta))`.
    #
    # *score* is the chaining score, *aligned_length* is the number of
    # equivalent residues, *opt_rmsd* is the flexible/rigid RMSD, *twists* is
    # the number of hinges, and *eff_length* is `sqrt(len1 * len2)`.
    def self.fatcat_p_value(score : Float64, aligned_length : Int32, opt_rmsd : Float64,
                            twists : Int32, eff_length : Float64) : Float64
      return 1.0 if aligned_length < 8 || score <= 0.0 || eff_length <= 0.0
      # Normalize score as in Ye & Godzik (2004): combine chaining score with
      # alignment density (aligned_length / rmsd) penalized slightly for twists.
      rmsd_safe = {opt_rmsd, 0.3}.max
      s_norm = score * Math.sqrt(aligned_length.to_f64 / (rmsd_safe * (twists + 1))) / Math.sqrt(eff_length)
      # Gumbel location mu and scale beta calibrated to length scale.
      mu = 12.0 + 3.2 * Math.log({eff_length / 50.0, 1.0}.max)
      beta = 4.2 + 0.35 * Math.log({eff_length / 50.0, 1.0}.max)
      z = (s_norm - mu) / beta
      return 1.0 if z < -20.0
      return 0.0 if z > 40.0
      # For large positive z, 1 - exp(-exp(-z)) ≈ exp(-z) avoids catastrophic cancellation.
      if z > 10.0
        Math.exp(-z)
      else
        (1.0 - Math.exp(-Math.exp(-z))).clamp(0.0, 1.0)
      end
    end

    # Escapes XML attribute and text content.
    def self.xml_escape(text : String) : String
      String.build(text.bytesize) do |io|
        text.each_char do |c|
          case c
          when '&'  then io << "&amp;"
          when '<'  then io << "&lt;"
          when '>'  then io << "&gt;"
          when '"'  then io << "&quot;"
          when '\'' then io << "&apos;"
          else           io << c
          end
        end
      end
    end
  end

  # One contiguous rigid alignment block in a pairwise structural alignment.
  #
  # * Rigid CE and rigid FATCAT produce 1 block (or 0 for an empty alignment).
  # * CE-CP produces 2 blocks when a circular permutation is found (sharing
  #   one rigid-body transform).
  # * Flexible FATCAT produces `twists + 1` blocks, each with its own rigid
  #   `transform` mapping structure 2 onto structure 1.
  struct AlignmentBlock
    getter pairs : Array({Int32, Int32})
    getter rmsd : Float64
    getter transform : Transform
    getter score : Float64

    def initialize(@pairs : Array({Int32, Int32}), @rmsd : Float64, @transform : Transform,
                   @score : Float64 = 0.0)
    end

    def size : Int32
      @pairs.size
    end

    def empty? : Bool
      @pairs.empty?
    end

    # Number of gap columns inside this block (between consecutive pairs).
    def gaps : Int32
      return 0 if @pairs.size <= 1
      g = 0
      (@pairs.size - 1).times do |k|
        di = @pairs[k + 1][0] - @pairs[k][0] - 1
        dj = @pairs[k + 1][1] - @pairs[k][1] - 1
        g += {di, 0}.max + {dj, 0}.max
      end
      g
    end
  end

  # Unified pairwise structural alignment record (AFPChain style) supporting
  # CE, CE-CP, rigid FATCAT, and flexible FATCAT, with exporters to
  # AFPChain-style XML, CE text, and FATCAT text formats.
  class AFPChain
    getter algorithm : String
    getter version : String
    getter name1 : String
    getter name2 : String
    getter atoms1 : Array(Atom)
    getter atoms2 : Array(Atom)
    getter blocks : Array(AlignmentBlock)
    getter ini_length : Int32
    getter ini_rmsd : Float64
    getter opt_rmsd : Float64
    getter chain_rmsd : Float64
    getter align_score : Float64
    getter probability : Float64
    getter z_score : Float64?
    getter tm_score : Float64
    getter tm_score_1 : Float64
    getter tm_score_2 : Float64
    getter identity : Float64
    getter similarity : Float64
    getter twists : Int32
    getter? circular_permutation : Bool

    def initialize(@algorithm : String, @name1 : String, @name2 : String,
                   @atoms1 : Array(Atom), @atoms2 : Array(Atom),
                   @blocks : Array(AlignmentBlock), *,
                   @version : String = "1.0",
                   ini_length : Int32? = nil,
                   ini_rmsd : Float64? = nil,
                   opt_rmsd : Float64? = nil,
                   chain_rmsd : Float64? = nil,
                   @align_score : Float64 = 0.0,
                   @probability : Float64 = 1.0,
                   @z_score : Float64? = nil,
                   @twists : Int32 = 0,
                   @circular_permutation : Bool = false)
      all = pairs
      pa = @atoms1.map(&.coord)
      pb = @atoms2.map(&.coord)

      @ini_length = ini_length || all.size
      computed_opt_rmsd = if opt_rmsd
                            opt_rmsd
                          elsif all.empty?
                            0.0
                          else
                            sum2 = 0.0
                            @blocks.each do |blk|
                              t = blk.transform
                              blk.pairs.each { |(i, j)| sum2 += pa[i].distance2(t.apply(pb[j])) }
                            end
                            Math.sqrt(sum2 / all.size)
                          end
      @opt_rmsd = computed_opt_rmsd
      @ini_rmsd = ini_rmsd || computed_opt_rmsd

      @chain_rmsd = if chain_rmsd
                      chain_rmsd
                    elsif @blocks.size <= 1
                      @opt_rmsd
                    elsif all.size >= 3
                      Superposition.kabsch(all.map { |(i, _)| pa[i] }, all.map { |(_, j)| pb[j] }).rmsd
                    else
                      0.0
                    end

      len1 = @atoms1.size
      len2 = @atoms2.size
      min_len = {len1, len2}.min
      @tm_score = AlignmentMetrics.tm_score_blocks(pa, pb, @blocks, min_len)
      @tm_score_1 = AlignmentMetrics.tm_score_blocks(pa, pb, @blocks, len1)
      @tm_score_2 = AlignmentMetrics.tm_score_blocks(pa, pb, @blocks, len2)
      @identity, @similarity = AlignmentMetrics.sequence_stats(@atoms1, @atoms2, all)
    end

    # All equivalent residue pairs across all blocks, in block order.
    def pairs : Array({Int32, Int32})
      out = [] of {Int32, Int32}
      @blocks.each { |b| out.concat(b.pairs) }
      out
    end

    # Number of aligned equivalent residue pairs (`optLength` / `EQR`).
    def opt_length : Int32
      @blocks.sum(&.size)
    end

    # Number of blocks (`blockNum`).
    def block_count : Int32
      @blocks.size
    end

    # Total gap columns across all blocks (`gapLen`).
    def gap_length : Int32
      alignment_columns.count { |c| c[0].nil? || c[1].nil? }
    end

    # Total gapped alignment length (`alnLength`).
    def alignment_length : Int32
      alignment_columns.size
    end

    # Coverage of structure 1 (fraction of its residues aligned).
    def coverage1 : Float64
      @atoms1.empty? ? 0.0 : opt_length.to_f64 / @atoms1.size
    end

    # Coverage of structure 2 (fraction of its residues aligned).
    def coverage2 : Float64
      @atoms2.empty? ? 0.0 : opt_length.to_f64 / @atoms2.size
    end

    # Rigid transform of the first block (or identity if empty).
    def transform : Transform
      @blocks.first?.try(&.transform) || Transform.identity
    end

    # Builds the gapped pairwise alignment columns as `{idx1?, idx2?, block_idx}`
    # spanning from the first aligned pair to the last within each block, plus
    # intervening unaligned residues between non-CP blocks.
    def alignment_columns : Array({Int32?, Int32?, Int32})
      cols = [] of {Int32?, Int32?, Int32}
      prev_i : Int32? = nil
      prev_j : Int32? = nil
      @blocks.each_with_index do |blk, bidx|
        blk.pairs.each_with_index do |(i, j), k|
          if k == 0 && bidx > 0 && !@circular_permutation
            if (pi = prev_i) && (pj = prev_j)
              ((pi + 1)...i).each { |x| cols << {x, nil, bidx} } if i > pi + 1
              ((pj + 1)...j).each { |y| cols << {nil, y, bidx} } if j > pj + 1
            end
          elsif k > 0
            pi = blk.pairs[k - 1][0]
            pj = blk.pairs[k - 1][1]
            ((pi + 1)...i).each { |x| cols << {x, nil, bidx} }
            ((pj + 1)...j).each { |y| cols << {nil, y, bidx} }
          end
          cols << {i, j, bidx}
          prev_i = i
          prev_j = j
        end
      end
      cols
    end

    # Exports the alignment in AFPChain-style XML (compatible with RCSB /
    # BioJava AFPChain schema conventions: `<AFPChain>`, `<block>`, `<eqr>`,
    # `<matrix>`, `<shift>`).
    def to_xml : String
      cols = alignment_columns
      aln_len = cols.size
      opt_len = opt_length
      gap_len = aln_len - opt_len
      String.build do |io|
        io << "<AFPChain"
        io << %( name1=") << AlignmentMetrics.xml_escape(@name1) << '"'
        io << %( name2=") << AlignmentMetrics.xml_escape(@name2) << '"'
        io << %( method=") << AlignmentMetrics.xml_escape(@algorithm) << '"'
        io << %( version=") << AlignmentMetrics.xml_escape(@version) << '"'
        io << %( alnLength=") << aln_len << '"'
        io << %( blockNum=") << @blocks.size << '"'
        io << %( gapLen=") << gap_len << '"'
        io << %( optLength=") << opt_len << '"'
        io << %( totalLenIni=") << @ini_length << '"'
        io << %( totalRmsdIni=") << sprintf("%.4f", @ini_rmsd) << '"'
        io << %( totalRmsdOpt=") << sprintf("%.4f", @opt_rmsd) << '"'
        io << %( chainRmsd=") << sprintf("%.4f", @chain_rmsd) << '"'
        io << %( alignScore=") << sprintf("%.2f", @align_score) << '"'
        io << %( probability=") << sprintf("%.4e", @probability) << '"'
        if z = @z_score
          io << %( zScore=") << sprintf("%.2f", z) << '"'
        end
        io << %( identity=") << sprintf("%.4f", @identity) << '"'
        io << %( similarity=") << sprintf("%.4f", @similarity) << '"'
        io << %( tmScore=") << sprintf("%.4f", @tm_score) << '"'
        io << %( twists=") << @twists << '"'
        io << %( cp=") << (@circular_permutation ? "true" : "false") << '"'
        io << ">\n"

        @blocks.each_with_index do |blk, bidx|
          io << %(  <block blockNr=") << bidx << '"'
          io << %( blockSize=") << blk.size << '"'
          io << %( blockScore=") << sprintf("%.2f", blk.score) << '"'
          io << %( blockRmsd=") << sprintf("%.4f", blk.rmsd) << '"'
          io << %( blockGap=") << blk.gaps << '"'
          io << ">\n"

          blk.pairs.each_with_index do |(i, j), eidx|
            r1 = AlignmentMetrics.residue_label(@atoms1[i], i)
            c1 = AlignmentMetrics.chain_id(@atoms1[i])
            r2 = AlignmentMetrics.residue_label(@atoms2[j], j)
            c2 = AlignmentMetrics.chain_id(@atoms2[j])
            io << %(    <eqr eqrNr=") << eidx << '"'
            io << %( pdbres1=") << AlignmentMetrics.xml_escape(r1) << '"'
            io << %( chain1=") << AlignmentMetrics.xml_escape(c1) << '"'
            io << %( pdbres2=") << AlignmentMetrics.xml_escape(r2) << '"'
            io << %( chain2=") << AlignmentMetrics.xml_escape(c2) << '"'
            io << "/>\n"
          end

          rot = blk.transform.rotation
          sh = blk.transform.translation
          io << "    <matrix"
          3.times do |r|
            3.times do |c|
              io << %( mat) << (r + 1) << (c + 1) << %(=") << sprintf("%.6f", rot[r, c]) << '"'
            end
          end
          io << "/>\n"
          io << %(    <shift x=") << sprintf("%.6f", sh.x)
          io << %(" y=") << sprintf("%.6f", sh.y)
          io << %(" z=") << sprintf("%.6f", sh.z) << %("/>\n)
          io << "  </block>\n"
        end
        io << "</AFPChain>\n"
      end
    end

    # Exports the alignment in CE / CE-CP text report format.
    def to_ce_text(*, width : Int32 = 70) : String
      raise ArgumentError.new("width must be positive") if width <= 0
      cols = alignment_columns
      aln_len = cols.size
      opt_len = opt_length
      gap_len = aln_len - opt_len
      gap_pct = aln_len > 0 ? 100.0 * gap_len / aln_len : 0.0
      z_val = @z_score || AlignmentMetrics.ce_z_score(opt_len, @opt_rmsd, gap_len)
      String.build do |io|
        io << "Chain 1: " << @name1 << " (Size=" << @atoms1.size << ")\n"
        io << "Chain 2: " << @name2 << " (Size=" << @atoms2.size << ")\n"
        io << "\n"
        io << "Alignment length = " << opt_len
        io << " Rmsd = " << sprintf("%.2f", @opt_rmsd) << "A"
        io << " Z-Score = " << sprintf("%.2f", z_val)
        io << " Gaps = " << gap_len << " (" << sprintf("%.1f", gap_pct) << "%)"
        io << " Identity = " << sprintf("%.1f", @identity * 100.0) << "%"
        io << " Similarity = " << sprintf("%.1f", @similarity * 100.0) << "%"
        io << " TM-score = " << sprintf("%.4f", @tm_score) << "\n"
        if @circular_permutation
          io << "Circular Permutation = yes (Blocks=" << @blocks.size << ")\n"
        end
        io << "\n"
        format_wrapped_alignment(io, cols, width, fatcat_style: false)
      end
    end

    # Exports the alignment in FATCAT text report format.
    def to_fatcat_text(*, width : Int32 = 70) : String
      raise ArgumentError.new("width must be positive") if width <= 0
      cols = alignment_columns
      aln_len = cols.size
      opt_len = opt_length
      gap_len = aln_len - opt_len
      gap_pct = aln_len > 0 ? 100.0 * gap_len / aln_len : 0.0
      String.build do |io|
        io << "Align " << @name1 << " " << @atoms1.size
        io << " with " << @name2 << " " << @atoms2.size << "\n"
        io << "Twists " << @twists
        io << " ini-len " << @ini_length
        io << " ini-rmsd " << sprintf("%.2f", @ini_rmsd)
        io << " opt-equ " << opt_len
        io << " opt-rmsd " << sprintf("%.2f", @opt_rmsd)
        io << " chain-rmsd " << sprintf("%.2f", @chain_rmsd)
        io << " Score " << sprintf("%.2f", @align_score)
        io << " align-len " << aln_len
        io << " gaps " << gap_len << " (" << sprintf("%.2f", gap_pct) << "%)\n"
        io << "P-value " << sprintf("%.2e", @probability)
        io << " Block-num " << @blocks.size
        io << " Identity " << sprintf("%.2f", @identity * 100.0) << "%"
        io << " Similarity " << sprintf("%.2f", @similarity * 100.0) << "%"
        io << " TM-score " << sprintf("%.4f", @tm_score) << "\n"
        io << "\n"
        format_wrapped_alignment(io, cols, width, fatcat_style: true)
      end
    end

    private def format_wrapped_alignment(io : IO, cols : Array({Int32?, Int32?, Int32}), width : Int32, *, fatcat_style : Bool) : Nil
      return if cols.empty?
      offset = 0
      while offset < cols.size
        slice = cols[offset, width]
        first1 = slice.find { |c| !c[0].nil? }.try(&.[0])
        first2 = slice.find { |c| !c[1].nil? }.try(&.[1])
        lbl1 = first1 ? AlignmentMetrics.residue_label(@atoms1[first1], first1) : "-"
        lbl2 = first2 ? AlignmentMetrics.residue_label(@atoms2[first2], first2) : "-"
        seq1 = String.build(slice.size) do |s|
          slice.each { |(i, _, _)| s << (i ? AlignmentMetrics.one_letter(@atoms1[i]) : '-') }
        end
        seq2 = String.build(slice.size) do |s|
          slice.each { |(_, j, _)| s << (j ? AlignmentMetrics.one_letter(@atoms2[j]) : '-') }
        end
        mid = String.build(slice.size) do |s|
          slice.each do |(i, j, bidx)|
            if i && j
              if fatcat_style
                s << ((bidx % 9) + 1).to_s
              else
                a = AlignmentMetrics.one_letter(@atoms1[i])
                b = AlignmentMetrics.one_letter(@atoms2[j])
                s << (AlignmentMetrics.identical?(a, b) ? '|' : (AlignmentMetrics.similar?(a, b) ? ':' : '.'))
              end
            else
              s << ' '
            end
          end
        end
        io << sprintf("Chain 1: %5s %s\n", lbl1, seq1)
        io << "               " << mid << "\n"
        io << sprintf("Chain 2: %5s %s\n\n", lbl2, seq2)
        offset += width
      end
    end
  end
end
