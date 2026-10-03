require "../spec_helper"

describe Bio::Strand do
  it "parses and writes GFF/BED strand symbols" do
    {'+' => Bio::Strand::Forward, '-' => Bio::Strand::Reverse,
     '.' => Bio::Strand::Unstranded, '?' => Bio::Strand::Unknown}.each do |symbol, strand|
      Bio::Strand.from_symbol(symbol).should eq(strand)
      strand.symbol.should eq(symbol)
    end
  end

  it "rejects other symbols" do
    expect_raises(ArgumentError, /'x'/) { Bio::Strand.from_symbol('x') }
    expect_raises(ArgumentError) { Bio::Strand.from_symbol('1') }
  end

  it "swaps forward and reverse and keeps the others" do
    Bio::Strand::Forward.opposite.should eq(Bio::Strand::Reverse)
    Bio::Strand::Reverse.opposite.should eq(Bio::Strand::Forward)
    Bio::Strand::Unstranded.opposite.should eq(Bio::Strand::Unstranded)
    Bio::Strand::Unknown.opposite.should eq(Bio::Strand::Unknown)
  end
end

describe Bio::Span do
  describe "zero-based, half-open coordinates" do
    it "measures stop - start residues" do
      span = Bio::Span.new(2, 5)

      span.start.should eq(2)
      span.stop.should eq(5)
      span.size.should eq(3)
      span.empty?.should be_false
      span.to_range.should eq(2_i64...5_i64)
    end

    it "includes start and excludes stop" do
      span = Bio::Span.new(2, 5)

      span.includes?(1).should be_false
      span.includes?(2).should be_true
      span.includes?(4).should be_true
      span.includes?(5).should be_false
    end

    it "allows empty spans, which include no position" do
      site = Bio::Span.new(3, 3)

      site.size.should eq(0)
      site.empty?.should be_true
      site.includes?(3).should be_false
      Bio::Span.new(0, 0).empty?.should be_true
    end

    it "rejects negative starts and reversed ends" do
      expect_raises(ArgumentError, /0 <= start <= stop/) { Bio::Span.new(-1, 3) }
      expect_raises(ArgumentError, /0 <= start <= stop/) { Bio::Span.new(5, 4) }
    end

    it "uses Int64 for positions beyond Int32::MAX" do
      start = Int32::MAX.to_i64 + 10
      span = Bio::Span.new(start, start + 5)

      span.start.should eq(2_147_483_657_i64)
      span.size.should eq(5)
      Bio::Span.from_one_based(start, start).to_one_based.should eq({start, start})
    end

    it "indexes a Bio::Sequence through to_range" do
      seq = Bio::Sequence.new("ACGTACGT")

      seq[Bio::Span.new(2, 5).to_range].seq.should eq("GTA")
      seq[Bio::Span.new(0, 8).to_range].seq.should eq("ACGTACGT")
      seq[Bio::Span.new(8, 8).to_range].seq.should eq("")
    end
  end

  describe "one-based, closed boundary conversion" do
    it "shifts the first position and keeps the last" do
      span = Bio::Span.from_one_based(123, 456)

      span.start.should eq(122)
      span.stop.should eq(456)
      span.size.should eq(334)
      span.to_one_based.should eq({123, 456})
    end

    it "maps the first and last residue of a sequence" do
      Bio::Span.from_one_based(1, 1).to_range.should eq(0_i64...1_i64)
      Bio::Span.from_one_based(1, 10).to_range.should eq(0_i64...10_i64)
      Bio::Span.from_one_based(10, 10).to_range.should eq(9_i64...10_i64)
    end

    it "maps INSDC sites between bases to empty spans" do
      # INSDC "754^755" is the site between bases 754 and 755.
      site = Bio::Span.from_one_based(755, 754)

      site.start.should eq(754)
      site.empty?.should be_true
      site.to_one_based.should eq({755, 754})
      Bio::Span.from_one_based(1, 0).to_range.should eq(0_i64...0_i64)
    end

    it "rejects positions before 1 and intervals that end before first - 1" do
      expect_raises(ArgumentError, /at least 1/) { Bio::Span.from_one_based(0, 5) }
      expect_raises(ArgumentError, /at least 1/) { Bio::Span.from_one_based(-3, 5) }
      expect_raises(ArgumentError, /first - 1/) { Bio::Span.from_one_based(5, 3) }
    end

    it "round-trips every small interval" do
      (1..6).each do |first|
        (first - 1..6).each do |last|
          Bio::Span.from_one_based(first, last).to_one_based.should eq({first, last})
        end
      end
    end

    it "agrees with BED, whose coordinates are already zero-based and half-open" do
      # BED "chr1 0 100" and GFF "chr1 . gene 1 100" describe the same residues.
      Bio::Span.new(0, 100).should eq(Bio::Span.from_one_based(1, 100))
    end
  end

  describe "strand, fuzzy ends, and remote accessions" do
    it "defaults to an exact forward span on the same record" do
      span = Bio::Span.new(0, 1)

      span.strand.should eq(Bio::Strand::Forward)
      span.start_fuzziness.should eq(Bio::Span::Fuzziness::Exact)
      span.stop_fuzziness.should eq(Bio::Span::Fuzziness::Exact)
      span.fuzzy?.should be_false
      span.accession.should be_nil
      span.remote?.should be_false
    end

    it "represents INSDC complement(<345..>500)" do
      span = Bio::Span.from_one_based(345, 500, strand: Bio::Strand::Reverse,
        start_fuzziness: Bio::Span::Fuzziness::Before, stop_fuzziness: Bio::Span::Fuzziness::After)

      span.to_one_based.should eq({345, 500})
      span.strand.should eq(Bio::Strand::Reverse)
      span.start_fuzziness.should eq(Bio::Span::Fuzziness::Before)
      span.stop_fuzziness.should eq(Bio::Span::Fuzziness::After)
      span.fuzzy?.should be_true
    end

    it "represents INSDC J00194.1:100..202 as a remote span" do
      span = Bio::Span.from_one_based(100, 202, accession: "J00194.1")

      span.remote?.should be_true
      span.accession.should eq("J00194.1")
      span.to_range.should eq(99_i64...202_i64)
    end

    it "represents an origin-crossing feature as two spans" do
      # INSDC join(9..10,1..2) on a 10 bp circular molecule.
      seq = Bio::Sequence.new("ACGTACGTTG", topology: Bio::Topology::Circular)
      parts = [Bio::Span.from_one_based(9, 10), Bio::Span.from_one_based(1, 2)]

      parts.sum(&.size).should eq(4)
      parts.join { |span| seq[span.to_range].seq }.should eq("TGAC")
    end

    it "compares by value and copies with validation" do
      span = Bio::Span.new(1, 4, strand: Bio::Strand::Reverse)

      span.should eq(Bio::Span.new(1, 4, strand: Bio::Strand::Reverse))
      span.should_not eq(Bio::Span.new(1, 4))
      span.copy_with(strand: Bio::Strand::Forward).should eq(Bio::Span.new(1, 4))
      span.copy_with(stop: 9).size.should eq(8)
      expect_raises(ArgumentError) { span.copy_with(stop: 0) }
    end
  end
end
