require "./alignment"
require "./msa/substitution_matrix"
require "./msa/aligner"
require "./msa/guide_tree"

module Bio
  # Multiple sequence alignment by guide tree and profile alignment, with
  # refinement, and the pairwise engine it is built on.
  #
  # ```
  # scoring = Bio::MSA::Scoring.nucleotide
  # result = Bio::MSA.align({
  #   "a" => "GATTACAGATTACA",
  #   "b" => "GATACAGATTACA",
  #   "c" => "GATTACAGATACA",
  # }, scoring: scoring)
  # result.alignment.sequences # => aligned rows, in input order
  # result.score               # => the sum-of-pairs score (see below)
  # result.identity("a", "b")  # => identical aligned residues / aligned residue pairs
  # result.guide_tree.to_newick
  #
  # # Two sequences, linear memory, or pinned by exact 8-mers:
  # pair = Bio::MSA.align_pair("GATTACA", "GCATGCU", scoring, mode: :linear)
  # pair.score
  # ```
  #
  # ## Steps
  #
  # 1. **Distances** between every pair of sequences (`Distance::Alignment`,
  #    the default, aligns each pair; `Distance::Kmer` does not).
  # 2. **Guide tree** by UPGMA (`GuideTree.upgma`), or a `Bio::Tree` you give.
  # 3. **Progressive alignment**: following the tree from the leaves, the
  #    two profiles under each join are aligned (`Aligner`) and merged. A
  #    column once made is never changed in this step.
  # 4. **Refinement** (`refine:` rounds, default 1): for each join of the
  #    tree, the rows below it and the rest are taken apart, each with its
  #    internal alignment kept and its empty columns dropped, realigned, and
  #    the new alignment is kept only if its sum-of-pairs score is higher.
  #    Rounds stop early when none improves.
  #
  # ## Score
  #
  # The score of an alignment (`Result#score`, `MSA.sp_score`) is the
  # **sum-of-pairs** with affine gaps: for each pair of rows, drop the columns
  # where both have a gap, then add `matrix[a, b]` for each column of two
  # residues and subtract `gap_open + (k - 1) * gap_extend` for each run of
  # *k* columns where only one of the pair has a residue. End gaps count. This
  # is the quantity refinement maximizes; the profile alignments of step 3
  # maximize the average pair score, which agrees for two sequences and
  # approximates it for groups.
  #
  # ## Identity
  #
  # `MSA.identity(row_a, row_b, base)` counts columns where both rows hold the
  # same residue (compared in upper case; `-` and `.` are gaps) and divides by:
  #
  # * `IdentityBase::Aligned` (default): columns where both rows have a residue;
  # * `IdentityBase::Columns`: columns where at least one has a residue;
  # * `IdentityBase::Shorter`: the length of the shorter ungapped row.
  #
  # It is `nil` when the divisor is zero.
  #
  # ## Determinism
  #
  # Nothing is random or depends on hash order: the same input and options give
  # the same alignment. Ties go to the lowest index (UPGMA), to a pairing
  # before a gap and to a gap in the second profile before one in the first
  # (`Aligner`), to the earlier sequence first (rows). The result may differ
  # between `mode:`s where several alignments score equally.
  #
  # ## Limits
  #
  # Global alignment only; sequences are weighted equally; gap penalties do not
  # vary by position; no protein matrix is bundled (see
  # `SubstitutionMatrix`), so protein input needs `scoring:`. The guide tree
  # and distances take time `O(n³)` and `O(n²)` alignments in the number of
  # sequences `n`.
  module MSA
    # How profiles are aligned. `Auto` is `Full` up to `linear_cells` cells
    # of dynamic-programming table and `Linear` beyond.
    enum Mode
      Auto
      Full
      Linear
      # Pin exact *k*-mers shared by the two profiles' consensus sequences
      # (see `Anchors.find`) and align between them; `Auto` if there are none.
      Anchored
    end

    # The divisor of `MSA.identity`.
    enum IdentityBase
      Aligned
      Columns
      Shorter
    end

    # The outcome of `MSA.align`.
    class Result
      # The aligned rows, in the order of the input.
      getter alignment : Bio::Alignment
      # The sum-of-pairs score (see `Bio::MSA`).
      getter score : Float64
      # The sum-of-pairs score before refinement.
      getter initial_score : Float64
      # The number of refinement rounds that ran.
      getter rounds : Int32
      getter guide_tree : Bio::Tree
      getter scoring : Scoring

      def initialize(@alignment, @score, @initial_score, @rounds, @guide_tree, @scoring)
      end

      # `MSA.identity` of the rows named *a* and *b*.
      def identity(a : String, b : String, base : IdentityBase = IdentityBase::Aligned) : Float64?
        MSA.identity(@alignment[a].seq, @alignment[b].seq, base)
      end

      # The mean identity over all pairs of rows that have one, or `nil`.
      def mean_identity(base : IdentityBase = IdentityBase::Aligned) : Float64?
        rows = @alignment.sequences
        values = [] of Float64
        rows.each_with_index do |row, i|
          rows[(i + 1)..].each { |other| MSA.identity(row, other, base).try { |value| values << value } }
        end
        values.empty? ? nil : values.sum / values.size
      end
    end

    # The result of `MSA.align_pair`.
    record PairResult, first : String, second : String, score : Float64 do
      def identity(base : IdentityBase = IdentityBase::Aligned) : Float64?
        MSA.identity(first, second, base)
      end
    end

    # Aligns *sequences* (names to residues, or `{name, residues}` pairs).
    #
    # *scoring* defaults to `Scoring.nucleotide` for sequences made only of
    # IUPAC nucleotide codes and must be given otherwise. *guide_tree* replaces
    # steps 1 and 2. *refine* is the number of refinement rounds (`0` for none).
    # *anchor_k* is the *k* of `Mode::Anchored`; *kmer* the *k* of
    # `Distance::Kmer`.
    #
    # Raises `ArgumentError` for no sequences, repeated names, a residue that
    # is a gap (`-`, `.`), whitespace, or not printable ASCII, a guide tree that
    # does not match the names, or protein input without *scoring*.
    def self.align(sequences : Hash(String, String) | Array({String, String}), *, scoring : Scoring? = nil,
                   guide_tree : Bio::Tree? = nil, distance : Distance = Distance::Alignment,
                   mode : Mode = Mode::Auto, refine : Int32 = 1, anchor_k : Int32 = 8, kmer : Int32 = 4,
                   linear_cells : Int64 = 25_000_000_i64) : Result
      pairs = sequences.is_a?(Hash) ? sequences.to_a : sequences
      raise ArgumentError.new("No sequences to align") if pairs.empty?
      raise ArgumentError.new("Repeated sequence name") unless pairs.map(&.[0]).uniq!.size == pairs.size
      raise ArgumentError.new("refine must not be negative") if refine < 0
      names = pairs.map(&.[0])
      texts = pairs.map(&.[1])
      texts.each_with_index { |text, i| check_residues(names[i], text) }
      scoring ||= default_scoring(texts)
      session = Session.new(scoring, mode, anchor_k, linear_cells)

      root = if guide_tree
               GuideTree.from_tree(guide_tree, names)
             elsif texts.size == 1
               GuideTree::Node.new(0)
             else
               matrix = distance.kmer? ? GuideTree.kmer_distances(texts, kmer) : session.alignment_distances(texts)
               GuideTree.upgma(matrix)
             end

      rows = session.progressive(root, texts)
      initial = MSA.sp_score(rows, scoring)
      score = initial
      rounds = 0
      refine.times do
        rounds += 1
        improved, score = session.refine_round(root, rows, score)
        break unless improved
      end

      aligned = pairs.map_with_index { |(name, _), i| {name, String.new(rows[i])} }
      Result.new(Bio::Alignment.new(aligned), score, initial, rounds, GuideTree.to_tree(root, names), scoring)
    end

    # Aligns two sequences globally.
    def self.align_pair(first : String, second : String, scoring : Scoring, *, mode : Mode = Mode::Auto,
                        anchor_k : Int32 = 8, linear_cells : Int64 = 25_000_000_i64) : PairResult
      check_residues("first", first)
      check_residues("second", second)
      session = Session.new(scoring, mode, anchor_k, linear_cells)
      merged = session.join(Profile.single(0, first), Profile.single(1, second))
      PairResult.new(String.new(merged.rows[0]), String.new(merged.rows[1]),
        MSA.sp_score(merged.rows, scoring))
    end

    # The sum-of-pairs score of aligned *rows* (see `Bio::MSA`). All rows must
    # have the same length.
    def self.sp_score(rows : Array(String), scoring : Scoring) : Float64
      sp_score(rows.map(&.to_slice), scoring)
    end

    # :ditto:
    def self.sp_score(rows : Array(Bytes), scoring : Scoring) : Float64
      length = rows.first?.try(&.size) || 0
      raise ArgumentError.new("Rows must have the same length") unless rows.all?(&.size.==(length))
      matrix = scoring.matrix
      codes = rows.map { |row| row.map { |byte| gap_byte?(byte) ? -1 : matrix.code(byte.unsafe_chr) } }
      total = 0.0
      rows.size.times do |first|
        ((first + 1)...rows.size).each do |second|
          previous = 0
          length.times do |column|
            left = codes[first][column]
            right = codes[second][column]
            if left >= 0 && right >= 0
              total += matrix.score(left, right)
              previous = 0
            elsif left >= 0 || right >= 0
              kind = left >= 0 ? 1 : 2
              total -= previous == kind ? scoring.gap_extend : scoring.gap_open
              previous = kind
            end
          end
        end
      end
      total
    end

    # The identity of two aligned rows (see `Bio::MSA`).
    def self.identity(a : String, b : String, base : IdentityBase = IdentityBase::Aligned) : Float64?
      raise ArgumentError.new("Rows must have the same length") unless a.size == b.size
      same = 0
      both = 0
      either = 0
      a.each_char_with_index do |x, i|
        y = b[i]
        x_gap = gap_byte?(x.ord)
        y_gap = gap_byte?(y.ord)
        either += 1 unless x_gap && y_gap
        next if x_gap || y_gap
        both += 1
        same += 1 if x.upcase == y.upcase
      end
      divisor = case base
                in .aligned? then both
                in .columns? then either
                in .shorter? then Math.min(a.count { |char| !gap_byte?(char.ord) }, b.count { |char| !gap_byte?(char.ord) })
                end
      divisor == 0 ? nil : same / divisor
    end

    private def self.gap_byte?(byte : UInt8 | Int32) : Bool
      byte == '-'.ord || byte == '.'.ord
    end

    private def self.check_residues(name : String, text : String) : Nil
      text.each_char do |char|
        unless char.ascii? && char.ord > 32 && char.ord < 127 && char != '-' && char != '.'
          raise ArgumentError.new("Sequence #{name.inspect} has #{char.inspect}: expected unaligned residues " \
                                  "(printable ASCII without gaps or spaces)")
        end
      end
    end

    private NUCLEOTIDE = "ACGTUNRYSWKMBDHV"

    private def self.default_scoring(texts : Array(String)) : Scoring
      unless texts.all?(&.each_char.all? { |char| NUCLEOTIDE.includes?(char.upcase) })
        raise ArgumentError.new("These are not nucleotide sequences: pass scoring: with a substitution matrix " \
                                "(for example from SubstitutionMatrix.from_aaindex2)")
      end
      Scoring.nucleotide
    end

    # :nodoc:
    #
    # The state shared by the steps of one alignment run.
    class Session
      def initialize(@scoring : Scoring, @mode : Mode, @anchor_k : Int32, @linear_cells : Int64)
      end

      # Aligns two profiles and merges them.
      def join(first : Profile, second : Profile) : Profile
        aligner = Aligner.new(first, second, @scoring)
        ops = ops_for(aligner, first, second)
        first.merge(second, ops)
      end

      private def ops_for(aligner : Aligner, first : Profile, second : Profile) : Array(UInt8)
        cells = (first.length.to_i64 + 1) * (second.length.to_i64 + 1)
        linear = cells > @linear_cells
        case @mode
        in .full?   then return aligner.full[0]
        in .linear? then return aligner.linear[0]
        in .anchored?
          anchors = Anchors.find(first.consensus, second.consensus, @anchor_k)
          return aligner.anchored(anchors, linear: linear)[0] unless anchors.empty?
        in .auto?
        end
        linear ? aligner.linear[0] : aligner.full[0]
      end

      # `1 - identity` of the optimal alignment of each pair.
      def alignment_distances(texts : Array(String)) : Array(Array(Float64))
        matrix = Array.new(texts.size) { Array.new(texts.size, 0.0) }
        texts.each_index do |i|
          ((i + 1)...texts.size).each do |j|
            joined = join(Profile.single(0, texts[i]), Profile.single(1, texts[j]))
            identity = MSA.identity(String.new(joined.rows[0]), String.new(joined.rows[1]))
            matrix[i][j] = matrix[j][i] = identity ? 1.0 - identity : 1.0
          end
        end
        matrix
      end

      # The rows, by input position, of the progressive alignment along *root*.
      def progressive(root : GuideTree::Node, texts : Array(String)) : Array(Bytes)
        profiles = {} of GuideTree::Node => Profile
        root.postorder.each do |node|
          if leaf = node.leaf
            profiles[node] = Profile.single(leaf, texts[leaf])
          else
            kids = node.children.map { |child| profiles.delete(child).as(Profile) }
            profiles[node] = kids[1..].reduce(kids.first) { |left, right| join(left, right) }
          end
        end
        final = profiles[root]
        rows = Array(Bytes).new(texts.size) { Bytes.empty }
        final.rows.each_with_index { |row, k| rows[final.ids[k]] = row }
        rows
      end

      # One pass of refinement over the joins of the tree. Updates *rows*
      # and returns whether anything improved and the new score.
      def refine_round(root : GuideTree::Node, rows : Array(Bytes), score : Float64) : {Bool, Float64}
        improved = false
        root.postorder.each do |node|
          next if node.leaf? || node.leaves.size == rows.size
          inside = node.leaves
          outside = (0...rows.size).reject { |i| inside.includes?(i) }
          first = Profile.new(inside.map { |i| rows[i] }, inside).without_empty_columns
          second = Profile.new(outside.map { |i| rows[i] }, outside).without_empty_columns
          merged = join(first, second)
          candidate = Array(Bytes).new(rows.size) { Bytes.empty }
          merged.rows.each_with_index { |row, k| candidate[merged.ids[k]] = row }
          value = MSA.sp_score(candidate, @scoring)
          next unless value > score + 1e-9
          candidate.each_with_index { |row, i| rows[i] = row }
          score = value
          improved = true
        end
        {improved, score}
      end
    end
  end
end
