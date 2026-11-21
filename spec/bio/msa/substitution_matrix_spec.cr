require "../../spec_helper"

private def demo2 : Array(Bio::AAindex2)
  Bio::FlatFile.open(Bio::AAindex2, fixture_path("aaindex", "aaindex2"), &.to_a)
end

private def demo1 : Array(Bio::AAindex1)
  Bio::FlatFile.open(Bio::AAindex1, fixture_path("aaindex", "aaindex1"), &.to_a)
end

# The layout of the NCBI matrix files, with invented scores.
private NCBI_TEXT = <<-MATRIX
  # Invented matrix in the NCBI layout.
  # Rows and columns: A C G
     A  C  G  *
  A  4 -1  0 -4
  C -1  9 -3 -4
  G  0 -3  6 -4
  * -4 -4 -4  1
  MATRIX

describe Bio::MSA::SubstitutionMatrix do
  describe ".identity" do
    matrix = Bio::MSA::SubstitutionMatrix.identity("ACGT", 5.0, -4.0)

    it "scores matches and mismatches" do
      matrix['A', 'A'].should eq(5.0)
      matrix['A', 'T'].should eq(-4.0)
      matrix.size.should eq(4)
      matrix.min.should eq(-4.0)
      matrix.max.should eq(5.0)
    end

    it "compares in upper case and scores unlabeled residues as unknown" do
      matrix['a', 'A'].should eq(5.0)
      matrix['A', 'N'].should eq(0.0)
      matrix['N', 'N'].should eq(0.0)
      matrix.with_unknown(-1.0)['N', 'N'].should eq(-1.0)
      matrix.includes?('g').should be_true
      matrix.includes?('N').should be_false
    end
  end

  describe "validation" do
    it "rejects bad shapes and values" do
      expect_raises(ArgumentError, /at least one/) { Bio::MSA::SubstitutionMatrix.new([] of Char, [] of Float64) }
      expect_raises(ArgumentError, /Expected 4 scores/) { Bio::MSA::SubstitutionMatrix.new("AC".chars, [1.0, 2.0, 3.0]) }
      expect_raises(ArgumentError, /Repeated/) { Bio::MSA::SubstitutionMatrix.new("AA".chars, [1.0, 1.0, 1.0, 1.0]) }
      expect_raises(ArgumentError, /not finite/) { Bio::MSA::SubstitutionMatrix.new("AC".chars, [1.0, Float64::NAN, Float64::NAN, 1.0]) }
      expect_raises(ArgumentError, /not symmetric/) { Bio::MSA::SubstitutionMatrix.new("AC".chars, [1.0, 2.0, 3.0, 1.0]) }
      expect_raises(ArgumentError, /unknown/) { Bio::MSA::SubstitutionMatrix.new("A".chars, [1.0], Float64::INFINITY) }
    end
  end

  describe ".from_aaindex2" do
    it "reads a lower-triangle entry completed by symmetry" do
      matrix = Bio::MSA::SubstitutionMatrix.from_aaindex2(demo2[0])
      matrix.size.should eq(20)
      matrix['A', 'A'].should eq(6.0)
      matrix['R', 'A'].should eq(2.0)
      matrix['A', 'R'].should eq(2.0)
      matrix['D', 'A'].should eq(5.0)
      matrix['a', 'd'].should eq(5.0)
    end

    it "rejects an entry whose rows and columns differ, or that has missing values" do
      expect_raises(ArgumentError, /different row and column/) { Bio::MSA::SubstitutionMatrix.from_aaindex2(demo2[1]) }
    end
  end

  describe ".from_aaindex1" do
    it "scores residue pairs by property distance, leaving out residues without a value" do
      matrix = Bio::MSA::SubstitutionMatrix.from_aaindex1(demo1[0])
      matrix['A', 'A'].should eq(0.0)
      matrix['A', 'R'].should be_close(-(1.29 - 0.96), 1e-12)
      matrix['R', 'A'].should be_close(-(1.29 - 0.96), 1e-12)
      with_gap = Bio::MSA::SubstitutionMatrix.from_aaindex1(demo1[1])
      with_gap.size.should be < 20
      with_gap.includes?('C').should be_false
    end

    it "needs at least one value" do
      expect_raises(ArgumentError, /no values/) { Bio::MSA::SubstitutionMatrix.from_property({'A' => nil.as(Float64?)}) }
    end
  end

  describe "scaling" do
    matrix = Bio::MSA::SubstitutionMatrix.new("AC".chars, [4.0, -2.0, -2.0, 8.0], 1.0)

    it "scales, shifts, and negates every score and the unknown score" do
      scaled = matrix.scaled(0.5)
      scaled['A', 'A'].should eq(2.0)
      scaled['A', 'C'].should eq(-1.0)
      scaled['X', 'A'].should eq(0.5)
      matrix.shifted(1.0)['C', 'C'].should eq(9.0)
      matrix.shifted(1.0)['X', 'C'].should eq(2.0)
      matrix.negated['A', 'A'].should eq(-4.0)
      matrix.negated.negated['A', 'C'].should eq(-2.0)
    end

    it "scales so the largest absolute score is the limit" do
      matrix.scaled_to(4.0)['C', 'C'].should eq(4.0)
      matrix.scaled_to(4.0)['A', 'C'].should eq(-1.0)
      Bio::MSA::SubstitutionMatrix.new("AC".chars, [1.0, -3.0, -3.0, 1.0]).scaled_to(6.0)['A', 'C'].should eq(-6.0)
    end

    it "rejects a zero matrix, a bad limit, and a non-finite factor" do
      zeros = Bio::MSA::SubstitutionMatrix.new("A".chars, [0.0])
      expect_raises(ArgumentError, /zeros/) { zeros.scaled_to(1.0) }
      expect_raises(ArgumentError, /positive/) { matrix.scaled_to(0.0) }
      expect_raises(ArgumentError, /finite/) { matrix.scaled(Float64::INFINITY) }
    end

    it "does not change the original" do
      matrix.scaled(2.0)
      matrix['A', 'A'].should eq(4.0)
    end
  end

  describe ".parse" do
    it "reads the NCBI layout" do
      matrix = Bio::MSA::SubstitutionMatrix.parse(NCBI_TEXT)
      matrix.symbols.should eq("ACG*".chars)
      matrix['C', 'C'].should eq(9.0)
      matrix['G', 'A'].should eq(0.0)
      matrix['*', 'A'].should eq(-4.0)
    end

    it "reports errors with a line number" do
      expect_raises(Bio::ParseError, /No matrix/) { Bio::MSA::SubstitutionMatrix.parse("# nothing\n") }
      error = expect_raises(Bio::ParseError, /Row 2 must be C/) do
        Bio::MSA::SubstitutionMatrix.parse("   A  C\nA 1 2\nC 2\n")
      end
      error.line_number.should eq(3)
      error.format.should eq("substitution matrix")
      expect_raises(Bio::ParseError, /Not a number/) { Bio::MSA::SubstitutionMatrix.parse("   A  C\nA 1 x\nC 2 1\n") }
      expect_raises(Bio::ParseError, /Expected 2 rows/) { Bio::MSA::SubstitutionMatrix.parse("   A  C\nA 1 2\n") }
      expect_raises(Bio::ParseError, /not symmetric/) { Bio::MSA::SubstitutionMatrix.parse("   A  C\nA 1 2\nC 3 1\n") }
      expect_raises(Bio::ParseError, /longer than one/) { Bio::MSA::SubstitutionMatrix.parse("  AA C\nA 1 2\n") }
    end
  end

  describe Bio::MSA::Scoring do
    matrix = Bio::MSA::SubstitutionMatrix.identity("AC", 1.0, -1.0)

    it "prices a gap as open plus extensions" do
      scoring = Bio::MSA::Scoring.new(matrix, 5.0, 2.0)
      scoring.gap_cost(0).should eq(0.0)
      scoring.gap_cost(1).should eq(5.0)
      scoring.gap_cost(4).should eq(11.0)
    end

    it "rejects unusable penalties" do
      expect_raises(ArgumentError) { Bio::MSA::Scoring.new(matrix, 1.0, 2.0) }
      expect_raises(ArgumentError) { Bio::MSA::Scoring.new(matrix, -1.0, -2.0) }
      expect_raises(ArgumentError) { Bio::MSA::Scoring.new(matrix, Float64::NAN, 0.0) }
    end

    it "has a nucleotide default that treats T and U alike" do
      scoring = Bio::MSA::Scoring.nucleotide
      scoring.matrix['T', 'U'].should eq(5.0)
      scoring.matrix['A', 'C'].should eq(-4.0)
      scoring.matrix['N', 'A'].should eq(0.0)
    end
  end
end
