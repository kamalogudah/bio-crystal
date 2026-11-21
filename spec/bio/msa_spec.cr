require "../spec_helper"

private def random_text(rng : Random, alphabet : String, size : Int32) : String
  String.build { |io| size.times { io << alphabet[rng.rand(alphabet.size)] } }
end

# A copy of *text* with some substitutions, deletions, and insertions.
private def mutate(rng : Random, text : String, alphabet : String, rate : Float64) : String
  String.build do |io|
    text.each_char do |char|
      roll = rng.rand
      if roll < rate / 3
        io << alphabet[rng.rand(alphabet.size)]
      elsif roll < 2 * rate / 3
        next
      elsif roll < rate
        io << char << alphabet[rng.rand(alphabet.size)]
      else
        io << char
      end
    end
  end
end

private def ungapped(row : String) : String
  row.delete('-')
end

describe Bio::MSA do
  dna = Bio::MSA::Scoring.nucleotide

  describe ".align" do
    # Hand-checked: every pair of rows has 12 or 13 residue pairs, all
    # identical (5 each), and each of the two gaps costs the opening penalty
    # 8: a/b 13*5-8 = 57, a/c 57, b/c 12*5-2*8 = 44; 158 in all.
    sequences = {"a" => "GATTACAGATTACA", "b" => "GATACAGATTACA", "c" => "GATTACAGATACA"}

    it "aligns three similar sequences to a hand-computed score" do
      result = Bio::MSA.align(sequences, scoring: dna)
      result.alignment.names.should eq(["a", "b", "c"])
      result.alignment.sequences.should eq(["GATTACAGATTACA", "GA-TACAGATTACA", "GATTACAGA-TACA"])
      result.score.should eq(158.0)
      result.initial_score.should eq(158.0)
      result.scoring.should eq(dna)
      Bio::MSA.sp_score(result.alignment.sequences, dna).should eq(158.0)
    end

    it "gives the same alignment every time and for every memory mode here" do
      first = Bio::MSA.align(sequences, scoring: dna).alignment.sequences
      Bio::MSA.align(sequences, scoring: dna).alignment.sequences.should eq(first)
      [Bio::MSA::Mode::Full, Bio::MSA::Mode::Linear, Bio::MSA::Mode::Anchored].each do |mode|
        result = Bio::MSA.align(sequences, scoring: dna, mode: mode, anchor_k: 4)
        result.score.should eq(158.0)
        result.alignment.sequences.map { |row| ungapped(row) }.should eq(sequences.values)
      end
    end

    it "accepts pairs, keeps names and case, and returns rows in input order" do
      result = Bio::MSA.align([{"z", "acgtacgt"}, {"y", "ACGTCGT"}, {"x", "acgtacgtt"}], scoring: dna)
      result.alignment.names.should eq(["z", "y", "x"])
      result.alignment.sequences.map { |row| ungapped(row) }.should eq(["acgtacgt", "ACGTCGT", "acgtacgtt"])
      result.alignment.sequences.map(&.size).uniq!.size.should eq(1)
    end

    it "defaults to the nucleotide scoring for IUPAC codes" do
      result = Bio::MSA.align({"a" => "ACGTNNAC", "b" => "ACGTRYAC"})
      result.scoring.matrix['A', 'A'].should eq(5.0)
      result.alignment.sequences.should eq(["ACGTNNAC", "ACGTRYAC"])
    end

    it "handles one sequence, two sequences, and empty sequences" do
      one = Bio::MSA.align({"only" => "ACGT"}, scoring: dna)
      one.alignment.sequences.should eq(["ACGT"])
      one.score.should eq(0.0)
      one.guide_tree.leaves.map(&.name).should eq(["only"])
      Bio::MSA.align({"a" => "ACGT", "b" => "ACGT"}, scoring: dna).score.should eq(20.0)
      result = Bio::MSA.align({"a" => "", "b" => "ACG", "c" => ""}, scoring: dna)
      result.alignment.sequences.should eq(["---", "ACG", "---"])
      Bio::MSA.align({"a" => "", "b" => ""}, scoring: dna).alignment.sequences.should eq(["", ""])
    end

    it "rejects bad input" do
      expect_raises(ArgumentError, /No sequences/) { Bio::MSA.align({} of String => String, scoring: dna) }
      expect_raises(ArgumentError, /Repeated/) { Bio::MSA.align([{"a", "AC"}, {"a", "AG"}], scoring: dna) }
      expect_raises(ArgumentError, /expected unaligned residues/) { Bio::MSA.align({"a" => "AC-G"}, scoring: dna) }
      expect_raises(ArgumentError, /expected unaligned residues/) { Bio::MSA.align({"a" => "AC G"}, scoring: dna) }
      expect_raises(ArgumentError, /expected unaligned residues/) { Bio::MSA.align({"a" => "AC.G"}, scoring: dna) }
      expect_raises(ArgumentError, /expected unaligned residues/) { Bio::MSA.align({"a" => "ACé"}, scoring: dna) }
      expect_raises(ArgumentError, /negative/) { Bio::MSA.align({"a" => "AC"}, scoring: dna, refine: -1) }
      expect_raises(ArgumentError, /not nucleotide/) { Bio::MSA.align({"a" => "MKVLA", "b" => "MKVIA"}) }
    end

    it "aligns protein with a matrix from AAindex2" do
      entry = Bio::FlatFile.open(Bio::AAindex2, fixture_path("aaindex", "aaindex2"), &.to_a).first
      matrix = Bio::MSA::SubstitutionMatrix.from_aaindex2(entry)
      scoring = Bio::MSA::Scoring.new(matrix.scaled_to(5.0), 8.0, 1.0)
      result = Bio::MSA.align({"p" => "MKVLAGR", "q" => "MKVAGR", "r" => "MKVLAGR"}, scoring: scoring)
      result.alignment.sequences.map { |row| ungapped(row) }.should eq(["MKVLAGR", "MKVAGR", "MKVLAGR"])
      result.alignment.sequences.map(&.size).uniq!.size.should eq(1)
      result.score.should eq(Bio::MSA.sp_score(result.alignment.sequences, scoring))
    end
  end

  describe "refinement" do
    it "never lowers the score and reports what ran" do
      rng = Random.new(11)
      root = random_text(rng, "ACGT", 50)
      family = Hash(String, String).new
      8.times { |i| family["s#{i}"] = mutate(rng, root, "ACGT", 0.25) }
      none = Bio::MSA.align(family, scoring: dna, refine: 0)
      none.rounds.should eq(0)
      none.score.should eq(none.initial_score)
      refined = Bio::MSA.align(family, scoring: dna, refine: 3)
      refined.initial_score.should eq(none.score)
      refined.score.should be >= refined.initial_score
      refined.rounds.should be <= 3
      refined.score.should eq(Bio::MSA.sp_score(refined.alignment.sequences, dna))
      refined.alignment.sequences.map { |row| ungapped(row) }.should eq(family.values)
    end

    it "strictly improves families whose progressive alignment is not optimal" do
      # Eight copies of a 60-base root with 10% substitutions, deletions, and
      # insertions each. Chosen by running seeds 0 to 39: refinement raised the
      # sum-of-pairs score for 29 of them, including these.
      [1, 2, 4].each do |seed|
        rng = Random.new(seed)
        root = random_text(rng, "ACGT", 60)
        family = Hash(String, String).new
        8.times { |i| family["s#{i}"] = mutate(rng, root, "ACGT", 0.3) }
        result = Bio::MSA.align(family, scoring: dna, refine: 3)
        result.score.should be > result.initial_score
        result.score.should eq(Bio::MSA.sp_score(result.alignment.sequences, dna))
      end
    end
  end

  describe "guide trees" do
    family = {"a" => "ACGTACGTAC", "b" => "ACGTACGTAC", "c" => "ACGAACGTAC", "d" => "TTTTGGGGCC"}

    it "builds a rooted tree with the sequences as leaves" do
      tree = Bio::MSA.align(family, scoring: dna).guide_tree
      tree.leaves.map(&.name).to_set.should eq(Set{"a", "b", "c", "d"})
      tree.rooted.should be_true
      # a and b are identical, so they are joined at height 0.
      a = tree.node_named("a") || raise "no a"
      b = tree.node_named("b") || raise "no b"
      tree.parent(a).should be(tree.parent(b))
      tree.parent_edge(a).try(&.distance).should eq(0.0)
    end

    it "uses the tree it is given and rejects one that does not match" do
      tree = Bio::Newick.parse("((a,d),(b,c));")
      result = Bio::MSA.align(family, scoring: dna, guide_tree: tree)
      result.guide_tree.leaves.map(&.name).should eq(["a", "d", "b", "c"])
      expect_raises(ArgumentError, /not a sequence/) { Bio::MSA.align(family, scoring: dna, guide_tree: Bio::Newick.parse("((a,b),(c,x));")) }
      expect_raises(ArgumentError, /missing/) { Bio::MSA.align(family, scoring: dna, guide_tree: Bio::Newick.parse("((a,b),c);")) }
      expect_raises(ArgumentError, /twice/) { Bio::MSA.align(family, scoring: dna, guide_tree: Bio::Newick.parse("((a,a),(b,c));")) }
    end

    it "joins a polytomy from the left" do
      result = Bio::MSA.align(family, scoring: dna, guide_tree: Bio::Newick.parse("(a,b,c,d);"))
      result.alignment.sequences.map { |row| ungapped(row) }.should eq(family.values)
    end

    it "builds UPGMA from a distance matrix, breaking ties by index" do
      matrix = [[0.0, 2.0, 4.0, 4.0], [2.0, 0.0, 4.0, 4.0], [4.0, 4.0, 0.0, 2.0], [4.0, 4.0, 2.0, 0.0]]
      root = Bio::MSA::GuideTree.upgma(matrix)
      root.children.map(&.leaves).should eq([[0, 1], [2, 3]])
      root.height.should eq(2.0)
      root.children.map(&.height).should eq([1.0, 1.0])
      root.postorder.map(&.leaves.size).should eq([1, 1, 2, 1, 1, 2, 4])
      # Averaging: d(AB, C) = 3 and d(AB, D) = 5, so C joins AB first.
      unequal = Bio::MSA::GuideTree.upgma([[0.0, 1.0, 3.0, 5.0], [1.0, 0.0, 3.0, 5.0], [3.0, 3.0, 0.0, 6.0], [5.0, 5.0, 6.0, 0.0]])
      unequal.children.map(&.leaves).should eq([[0, 1, 2], [3]])
      expect_raises(ArgumentError) { Bio::MSA::GuideTree.upgma([] of Array(Float64)) }
    end

    it "measures k-mer distance without aligning" do
      d = Bio::MSA::GuideTree.kmer_distances(["ACGTACGT", "ACGTACGT", "TTTTTTTT", "AC"], 3)
      d[0][1].should eq(0.0)
      d[0][2].should eq(1.0)
      d[0][3].should eq(1.0)
      d[0][0].should eq(0.0)
      expect_raises(ArgumentError) { Bio::MSA::GuideTree.kmer_distances(["A"], 0) }
      result = Bio::MSA.align(family, scoring: dna, distance: Bio::MSA::Distance::Kmer, kmer: 3)
      result.alignment.sequences.map { |row| ungapped(row) }.should eq(family.values)
    end
  end

  describe ".align_pair" do
    it "aligns two sequences in any mode with the same score" do
      scoring = Bio::MSA::Scoring.new(Bio::MSA::SubstitutionMatrix.identity("ACGTU", 1.0, -1.0), 1.0, 1.0)
      modes = [Bio::MSA::Mode::Auto, Bio::MSA::Mode::Full, Bio::MSA::Mode::Linear, Bio::MSA::Mode::Anchored]
      modes.each do |mode|
        pair = Bio::MSA.align_pair("GCATGCU", "GATTACA", scoring, mode: mode, anchor_k: 2)
        pair.score.should eq(0.0)
        ungapped(pair.first).should eq("GCATGCU")
        ungapped(pair.second).should eq("GATTACA")
      end
    end

    it "switches to linear memory above the cell limit" do
      a = "ACGT" * 30
      b = "ACGT" * 29 + "ACG"
      small = Bio::MSA.align_pair(a, b, dna, linear_cells: 10_i64)
      large = Bio::MSA.align_pair(a, b, dna, mode: Bio::MSA::Mode::Full)
      small.score.should eq(large.score)
    end

    it "rejects gaps in the input" do
      expect_raises(ArgumentError) { Bio::MSA.align_pair("AC-G", "ACG", dna) }
    end
  end

  describe ".sp_score" do
    scoring = Bio::MSA::Scoring.new(Bio::MSA::SubstitutionMatrix.identity("AC", 2.0, -1.0), 4.0, 1.0)

    it "adds pair scores and charges gap runs once per pair" do
      # Pair (1,2): A/A 2, C/- gap 4, C/- extension 1, A/A 2 => -1.
      # Pair (1,3): A/A 2, C/C 2, C/C 2, A/A 2 => 8.
      # Pair (2,3): row 2 has the gap in columns 2 and 3: the same => -1.
      Bio::MSA.sp_score(["ACCA", "A--A", "ACCA"], scoring).should eq(6.0)
    end

    it "skips columns where both rows have a gap and joins the runs across them" do
      # Rows 1 and 2 projected: A/A, C/-, (both gap skipped), C/-, A/A: one run of 2.
      Bio::MSA.sp_score(["AC-CA", "A---A"], scoring).should eq(2.0 - 4.0 - 1.0 + 2.0)
    end

    it "charges two runs on opposite sides separately and counts end gaps" do
      Bio::MSA.sp_score(["AC-", "-CA"], scoring).should eq(-4.0 + 2.0 - 4.0)
      Bio::MSA.sp_score(["A", "-"], scoring).should eq(-4.0)
    end

    it "is zero for no rows or one row, and rejects ragged rows" do
      Bio::MSA.sp_score([] of String, scoring).should eq(0.0)
      Bio::MSA.sp_score(["ACA"], scoring).should eq(0.0)
      expect_raises(ArgumentError) { Bio::MSA.sp_score(["AC", "A"], scoring) }
    end
  end

  describe ".identity" do
    it "counts identical residues over the chosen base" do
      a = "AC-GTA--"
      b = "ACTGCA-A"
      # Columns: A/A same, C/C same, -/T, G/G same, T/C differ, A/A same, -/-, -/A.
      Bio::MSA.identity(a, b).should eq(4 / 5)
      Bio::MSA.identity(a, b, Bio::MSA::IdentityBase::Columns).should eq(4 / 7)
      Bio::MSA.identity(a, b, Bio::MSA::IdentityBase::Shorter).should eq(4 / 5)
      Bio::MSA.identity("A---", "ACGT", Bio::MSA::IdentityBase::Shorter).should eq(1.0)
    end

    it "ignores case, treats '.' as a gap, and is nil without a divisor" do
      Bio::MSA.identity("acg", "ACG").should eq(1.0)
      Bio::MSA.identity("A.G", "A-G").should eq(1.0)
      Bio::MSA.identity("A-", "-A").should be_nil
      Bio::MSA.identity("A-", "-A", Bio::MSA::IdentityBase::Columns).should eq(0.0)
      Bio::MSA.identity("--", "--", Bio::MSA::IdentityBase::Shorter).should be_nil
      Bio::MSA.identity("", "").should be_nil
      expect_raises(ArgumentError) { Bio::MSA.identity("A", "AC") }
    end

    it "reports identity between rows of a result by name, and the mean" do
      result = Bio::MSA.align({"a" => "ACGTACGT", "b" => "ACGTACGT", "c" => "ACGTTCGT"}, scoring: dna)
      result.identity("a", "b").should eq(1.0)
      result.identity("a", "c").should eq(7 / 8)
      (result.mean_identity || 0.0).should be_close((1.0 + 7 / 8 + 7 / 8) / 3, 1e-12)
      Bio::MSA.align({"a" => "ACGT"}, scoring: dna).mean_identity.should be_nil
      expect_raises(KeyError) { result.identity("a", "nope") }
    end
  end

  describe "families" do
    it "aligns random families validly and deterministically in every mode" do
      rng = Random.new(2026)
      3.times do
        root = random_text(rng, "ACGT", 40)
        family = Hash(String, String).new
        6.times { |i| family["s#{i}"] = mutate(rng, root, "ACGT", 0.2) }
        results = [Bio::MSA::Mode::Auto, Bio::MSA::Mode::Linear, Bio::MSA::Mode::Anchored].map do |mode|
          Bio::MSA.align(family, scoring: dna, mode: mode, anchor_k: 5)
        end
        results.each do |result|
          rows = result.alignment.sequences
          rows.map { |row| ungapped(row) }.should eq(family.values)
          rows.map(&.size).uniq!.size.should eq(1)
          rows.first.size.times { |column| rows.any? { |row| row[column] != '-' }.should be_true }
          result.score.should eq(Bio::MSA.sp_score(rows, dna))
        end
        again = Bio::MSA.align(family, scoring: dna, mode: Bio::MSA::Mode::Linear)
        again.alignment.sequences.should eq(results[1].alignment.sequences)
      end
    end

    it "stays valid on a longer family" do
      rng = Random.new(1)
      root = random_text(rng, "ACGT", 400)
      family = Hash(String, String).new
      5.times { |i| family["s#{i}"] = mutate(rng, root, "ACGT", 0.1) }
      result = Bio::MSA.align(family, scoring: dna, mode: Bio::MSA::Mode::Linear, refine: 1)
      result.alignment.sequences.map { |row| ungapped(row) }.should eq(family.values)
      result.mean_identity.try(&.>(0.7)).should be_true
    end
  end
end
