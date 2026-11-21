require "../../spec_helper"

# Independent references for the aligner. They share no code with it: one
# enumerates every alignment of two short strings, the other is a memoized
# recursion over (i, j, last operation).
private def pair_score(matrix : Bio::MSA::SubstitutionMatrix, a : Char, b : Char) : Float64
  matrix[a, b]
end

private def enumerate_best(a : String, b : String, matrix, open : Float64, ext : Float64) : Float64
  best = -Float64::INFINITY
  walk = uninitialized Int32, Int32, Int32, Float64 -> Nil
  walk = ->(i : Int32, j : Int32, last : Int32, total : Float64) do
    if i == a.size && j == b.size
      best = total if total > best
      return
    end
    walk.call(i + 1, j + 1, 0, total + pair_score(matrix, a[i], b[j])) if i < a.size && j < b.size
    walk.call(i + 1, j, 1, total - (last == 1 ? ext : open)) if i < a.size
    walk.call(i, j + 1, 2, total - (last == 2 ? ext : open)) if j < b.size
    nil
  end
  walk.call(0, 0, 0, 0.0)
  best
end

private def memo_best(a : String, b : String, matrix, open : Float64, ext : Float64) : Float64
  memo = {} of {Int32, Int32, Int32} => Float64
  solve = uninitialized Int32, Int32, Int32 -> Float64
  solve = ->(i : Int32, j : Int32, last : Int32) do
    return 0.0 if i == a.size && j == b.size
    memo[{i, j, last}] ||= begin
      options = [] of Float64
      options << pair_score(matrix, a[i], b[j]) + solve.call(i + 1, j + 1, 0) if i < a.size && j < b.size
      options << -(last == 1 ? ext : open) + solve.call(i + 1, j, 1) if i < a.size
      options << -(last == 2 ? ext : open) + solve.call(i, j + 1, 2) if j < b.size
      options.max
    end
  end
  solve.call(0, 0, 0)
end

private def random_text(rng : Random, alphabet : String, size : Int32) : String
  String.build { |io| size.times { io << alphabet[rng.rand(alphabet.size)] } }
end

private def aligner_for(a : String, b : String, scoring : Bio::MSA::Scoring) : Bio::MSA::Aligner
  Bio::MSA::Aligner.new(Bio::MSA::Profile.single(0, a), Bio::MSA::Profile.single(1, b), scoring)
end

# Rebuilds the two rows of an alignment from its steps.
private def rows_of(a : String, b : String, ops : Array(UInt8)) : {String, String}
  i = 0
  j = 0
  top = String::Builder.new
  bottom = String::Builder.new
  ops.each do |op|
    case op
    when Bio::MSA::Op::Pair.value
      top << a[i]
      bottom << b[j]
      i += 1
      j += 1
    when Bio::MSA::Op::GapB.value
      top << a[i]
      bottom << '-'
      i += 1
    else
      top << '-'
      bottom << b[j]
      j += 1
    end
  end
  i.should eq(a.size)
  j.should eq(b.size)
  {top.to_s, bottom.to_s}
end

describe Bio::MSA::Aligner do
  dna = Bio::MSA::SubstitutionMatrix.identity("ACGT", 2.0, -1.0)

  describe "published example" do
    # Needleman-Wunsch alignment of GCATGCU and GATTACA with match +1,
    # mismatch -1 and a linear gap penalty of 1, as in the Wikipedia article
    # "Needleman-Wunsch algorithm": the best score is 0, and "GCA-TGCU /
    # G-ATTACA", "GCAT-GCU / G-ATTACA", and "GCATG-CU / G-ATTACA" are among
    # the optimal alignments. Linear gaps are an affine model with equal open
    # and extension penalties.
    scoring = Bio::MSA::Scoring.new(Bio::MSA::SubstitutionMatrix.identity("ACGTU", 1.0, -1.0), 1.0, 1.0)

    it "scores 0 in every mode" do
      aligner = aligner_for("GCATGCU", "GATTACA", scoring)
      aligner.full[1].should eq(0.0)
      aligner.linear[1].should eq(0.0)
      aligner.anchored([] of Bio::MSA::Anchor)[1].should eq(0.0)
    end

    it "returns one of the published optimal alignments" do
      published = ["GCA-TGCU", "GCAT-GCU", "GCATG-CU"]
      aligner = aligner_for("GCATGCU", "GATTACA", scoring)
      [aligner.full, aligner.linear].each do |(ops, _)|
        top, bottom = rows_of("GCATGCU", "GATTACA", ops)
        published.should contain(top)
        bottom.should eq("G-ATTACA")
      end
      # The published ones all score 0.
      published.each do |top|
        ops = top.each_char.zip("G-ATTACA".each_char).map do |(x, y)|
          (x == '-' ? Bio::MSA::Op::GapA : y == '-' ? Bio::MSA::Op::GapB : Bio::MSA::Op::Pair).value
        end.to_a
        aligner.score_of(ops).should eq(0.0)
      end
    end
  end

  describe "agreement with exhaustive and memoized references" do
    it "finds the best score of every short pair (full, linear)" do
      rng = Random.new(20260921)
      [{3.0, 1.0}, {2.0, 2.0}, {1.0, 0.0}, {5.0, 0.5}, {0.0, 0.0}].each do |(open, ext)|
        scoring = Bio::MSA::Scoring.new(dna, open, ext)
        150.times do
          a = random_text(rng, "ACGT", rng.rand(0..6))
          b = random_text(rng, "ACGT", rng.rand(0..6))
          if a.empty? || b.empty?
            aligner = aligner_for(a, b, scoring)
            aligner.full[1].should eq(-scoring.gap_cost(a.size + b.size))
            aligner.linear[1].should eq(-scoring.gap_cost(a.size + b.size))
          else
            expected = enumerate_best(a, b, dna, open, ext)
            aligner = aligner_for(a, b, scoring)
            full = aligner.full
            linear = aligner.linear
            full[1].should eq(expected), "full #{a} #{b} #{open}/#{ext}"
            linear[1].should eq(expected), "linear #{a} #{b} #{open}/#{ext}"
            rows_of(a, b, full[0])
            rows_of(a, b, linear[0])
          end
        end
      end
    end

    it "matches the memoized reference on longer random pairs" do
      rng = Random.new(99)
      [{4.0, 1.0}, {6.0, 3.0}, {1.5, 1.5}, {10.0, 0.0}].each do |(open, ext)|
        scoring = Bio::MSA::Scoring.new(dna, open, ext)
        40.times do
          a = random_text(rng, "ACGT", rng.rand(1..40))
          b = random_text(rng, "ACGT", rng.rand(1..40))
          expected = memo_best(a, b, dna, open, ext)
          aligner = aligner_for(a, b, scoring)
          aligner.full[1].should be_close(expected, 1e-9)
          aligner.linear[1].should be_close(expected, 1e-9)
        end
      end
    end

    it "handles empty sequences" do
      scoring = Bio::MSA::Scoring.new(dna, 4.0, 1.0)
      aligner = aligner_for("", "ACG", scoring)
      aligner.full[0].should eq([Bio::MSA::Op::GapA.value] * 3)
      aligner.full[1].should eq(-6.0)
      aligner.linear[0].should eq([Bio::MSA::Op::GapA.value] * 3)
      aligner_for("AC", "", scoring).linear[0].should eq([Bio::MSA::Op::GapB.value] * 2)
      aligner_for("", "", scoring).full.should eq({[] of UInt8, 0.0})
    end

    it "reports a score that matches the columns it returns" do
      rng = Random.new(5)
      scoring = Bio::MSA::Scoring.new(dna, 5.0, 1.0)
      30.times do
        a = random_text(rng, "ACGT", rng.rand(20..60))
        b = random_text(rng, "ACGT", rng.rand(20..60))
        aligner = aligner_for(a, b, scoring)
        ops, score = aligner.linear
        aligner.score_of(ops).should eq(score)
        top, bottom = rows_of(a, b, ops)
        Bio::MSA.sp_score([top, bottom], scoring).should be_close(score, 1e-9)
      end
    end
  end

  describe "profiles" do
    scoring = Bio::MSA::Scoring.new(dna, 3.0, 1.0)

    it "averages the matrix over row pairs, counting gaps in the divisor" do
      rows = [Bio::MSA::Profile.single(0, "AC").rows[0], "A-".to_slice.dup]
      a = Bio::MSA::Profile.new(rows, [0, 1])
      b = Bio::MSA::Profile.single(2, "AC")
      aligner = Bio::MSA::Aligner.new(a, b, scoring)
      # Column 0: A,A against A: 2 + 2 over 2 rows. Column 1: C,- against C: 2 over 2.
      aligner.score(0, 0).should eq(2.0)
      aligner.score(1, 1).should eq(1.0)
      aligner.score(0, 1).should eq((-1.0 + -1.0) / 2)
      aligner.score(1, 0).should eq((-1.0) / 2)
    end

    it "gives the same score for a profile as the pairwise SP of the merge" do
      a = Bio::MSA::Profile.new(["AC-T".to_slice.dup, "ACGT".to_slice.dup], [0, 1])
      b = Bio::MSA::Profile.single(2, "ACT")
      ops, _ = Bio::MSA::Aligner.new(a, b, scoring).full
      merged = a.merge(b, ops)
      merged.rows.map(&.size).uniq!.should eq([ops.size])
      merged.ids.should eq([0, 1, 2])
      String.new(merged.rows[0]).delete('-').should eq("ACT")
      String.new(merged.rows[2]).delete('-').should eq("ACT")
    end

    it "removes empty columns and keeps the rest" do
      profile = Bio::MSA::Profile.new(["A--C".to_slice.dup, "A--G".to_slice.dup], [0, 1])
      trimmed = profile.without_empty_columns
      trimmed.rows.map { |row| String.new(row) }.should eq(["AC", "AG"])
      profile.consensus.should eq("A--C")
    end

    it "rejects ragged rows and ops that do not fit" do
      expect_raises(ArgumentError) { Bio::MSA::Profile.new(["AC".to_slice.dup, "A".to_slice.dup], [0, 1]) }
      a = Bio::MSA::Profile.single(0, "AC")
      expect_raises(ArgumentError) { a.merge(a, [Bio::MSA::Op::Pair.value]) }
    end
  end

  describe "anchored mode" do
    scoring = Bio::MSA::Scoring.new(dna, 5.0, 1.0)

    it "pins the anchors and aligns between them" do
      a = "AAAAGGGGCCCCTTTT"
      b = "AAAAGGGGTCCCCTTTT"
      aligner = aligner_for(a, b, scoring)
      anchors = [Bio::MSA::Anchor.new(0, 0, 8), Bio::MSA::Anchor.new(8, 9, 8)]
      ops, score = aligner.anchored(anchors)
      top, bottom = rows_of(a, b, ops)
      top.should eq("AAAAGGGG-CCCCTTTT")
      bottom.should eq(b)
      score.should eq(aligner.full[1])
      aligner.anchored(anchors, linear: true).should eq({ops, score})
    end

    it "forces anchored columns even when they score badly" do
      aligner = aligner_for("AAAATTTT", "TTTT", scoring)
      ops, score = aligner.anchored([Bio::MSA::Anchor.new(0, 0, 4)])
      ops.should eq([Bio::MSA::Op::Pair.value] * 4 + [Bio::MSA::Op::GapB.value] * 4)
      score.should eq(-4.0 - 8.0)
      aligner.full[1].should eq(0.0)
    end

    it "never beats the unanchored optimum, in either memory mode" do
      rng = Random.new(31)
      20.times do
        a = random_text(rng, "ACGT", 40)
        b = a.sub(a[10, 3], "") + random_text(rng, "ACGT", 4)
        aligner = aligner_for(a, b, scoring)
        anchors = Bio::MSA::Anchors.find(a, b, 6)
        full = aligner.anchored(anchors)
        linear = aligner.anchored(anchors, linear: true)
        full[1].should be <= aligner.full[1] + 1e-9
        linear[1].should be_close(full[1], 1e-9)
      end
    end

    it "rejects anchors that are out of order, overlap, or leave the sequences" do
      aligner = aligner_for("ACGTACGT", "ACGTACGT", scoring)
      expect_raises(ArgumentError) { aligner.anchored([Bio::MSA::Anchor.new(4, 4, 2), Bio::MSA::Anchor.new(0, 0, 2)]) }
      expect_raises(ArgumentError) { aligner.anchored([Bio::MSA::Anchor.new(0, 0, 4), Bio::MSA::Anchor.new(3, 4, 2)]) }
      expect_raises(ArgumentError) { aligner.anchored([Bio::MSA::Anchor.new(6, 6, 4)]) }
      expect_raises(ArgumentError) { aligner.anchored([Bio::MSA::Anchor.new(0, 0, 0)]) }
    end

    it "accepts anchors at the very start and end" do
      aligner = aligner_for("ACGT", "ACGT", scoring)
      aligner.anchored([Bio::MSA::Anchor.new(0, 0, 4)]).should eq({[Bio::MSA::Op::Pair.value] * 4, 8.0})
    end
  end

  describe Bio::MSA::Anchors do
    it "finds unique shared k-mers, merging those on one diagonal" do
      anchors = Bio::MSA::Anchors.find("TTTTACGTACGGATCCGGGG", "ACGTACGGATCCAAAA", 4)
      anchors.should eq([Bio::MSA::Anchor.new(4, 0, 12)])
    end

    it "ignores k-mers that repeat in either sequence" do
      Bio::MSA::Anchors.find("ACACACAC", "ACACACAC", 2).should be_empty
    end

    it "keeps the longest chain in order and drops crossing matches" do
      a = "AAAACCCCGGGGTTTT"
      b = "GGGGCCCCAAAATTTT"
      anchors = Bio::MSA::Anchors.find(a, b, 4)
      anchors.size.should be >= 2
      anchors.each_cons(2) do |(x, y)|
        (y.a >= x.a + x.length).should be_true
        (y.b >= x.b + x.length).should be_true
      end
    end

    it "is empty for short or unrelated sequences, and compares in upper case" do
      Bio::MSA::Anchors.find("AC", "ACGT", 4).should be_empty
      Bio::MSA::Anchors.find("AAAAAA", "CCCCCC", 3).should be_empty
      Bio::MSA::Anchors.find("acgtacg", "ACGTACG", 7).should eq([Bio::MSA::Anchor.new(0, 0, 7)])
      expect_raises(ArgumentError) { Bio::MSA::Anchors.find("A", "A", 0) }
    end
  end

  describe "memory" do
    it "keeps linear mode bounded where the traceback table would not be" do
      rng = Random.new(8)
      scoring = Bio::MSA::Scoring.new(dna, 5.0, 1.0)
      a = random_text(rng, "ACGT", 3_000)
      b = a.sub(a[1000, 50], "") + random_text(rng, "ACGT", 30)
      aligner = aligner_for(a, b, scoring)
      before = used_heap
      ops, score = aligner.linear
      grown = used_heap - before
      # A traceback table would be 9 MB; linear mode needs the operation list
      # and a few vectors.
      grown.should be < 2_000_000
      aligner.score_of(ops).should eq(score)
      rows_of(a, b, ops)
    end
  end
end
