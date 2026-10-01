require "../../spec_helper"

describe Bio::Sequence::Common do
  describe "BioRuby test_common.rb" do
    obj = Bio::Sequence::NA.new("atgcatgcatgcatgcaaaa")

    it "returns the residues from to_s and seq" do
      obj.to_s.should eq("atgcatgcatgcatgcaaaa")
      obj.seq.should eq("atgcatgcatgcatgcaaaa")
    end

    it "totals weights over the residues" do
      obj.total({'a' => 1, 'c' => 2, 'g' => 4, 't' => 3}).should eq(44.0)
    end

    it "counts the composition" do
      obj.composition.should eq({'a' => 8, 'c' => 4, 'g' => 4, 't' => 4})
    end

    it "splices join(1..4, 13..16)" do
      spans = [Bio::Span.from_one_based(1, 4), Bio::Span.from_one_based(13, 16)]
      obj.splice(spans).seq.should eq("atgcatgc")
    end

    it "yields windows without changing the receiver" do
      obj.window_search(4) { obj.size.should eq(20) }
    end

    it "takes one-based subseq arguments" do
      Bio::Sequence.new("hahasubhehe").subseq(5, 7).seq.should eq("sub")
    end

    it "rejects subseq positions below 1, including on a blank sequence" do
      expect_raises(ArgumentError) { Bio::Sequence.new("").subseq(5) }
      expect_raises(ArgumentError) { Bio::Sequence.new("blahblah").subseq(0) }
    end

    it "searches windows of 3 with the default step and no residue" do
      windows = [] of String
      rest = Bio::Sequence.new("agtca").window_search(3) { |window| windows << window.seq }
      windows.should eq(%w[agt gtc tca])
      rest.seq.should eq("")
    end

    it "searches windows of 3 with step 2 and a residue" do
      windows = [] of String
      rest = Bio::Sequence.new("agtcat").window_search(3, 2) { |window| windows << window.seq }
      windows.should eq(%w[agt tca])
      rest.seq.should eq("t")
    end

    describe "randomize" do
      str = "attcacgcctgctattcccgtcagcctgagcttgccgcgaagctgatgaaagatgttatc"
      seq = Bio::Sequence::NA.new(str)

      it "keeps length and composition, leaves the receiver alone, and shuffles" do
        shuffled = (1..3).map { |i| seq.randomize(Random.new(i)) }

        seq.seq.should eq(str)
        shuffled.each do |result|
          result.should be_a(Bio::Sequence::NA)
          result.size.should eq(str.size)
          result.composition.should eq(seq.composition)
        end
        shuffled.uniq.size.should eq(3)
      end

      it "yields every residue once with a block" do
        collected = String.build { |io| seq.randomize(Random.new(7)) { |char| io << char } }
        Bio::Sequence::NA.new(collected).composition.should eq(seq.composition)
        collected.should_not eq(str)
      end

      it "builds a shuffled sequence from counts" do
        counts = {'a' => 20, 'c' => 19, 'g' => 18, 't' => 17}
        results = (1..3).map { |i| Bio::Sequence::NA.randomize(counts, Random.new(i)) }

        results.each do |result|
          result.size.should eq(74)
          result.composition.should eq(counts)
        end
        results.uniq.size.should eq(3)
        seq.seq.should eq(str)
      end

      it "places each residue at every position about equally often" do
        # BioRuby runs a chi-square test; this checks the same property
        # deterministically with a fixed seed and a loose bound.
        random = Random.new(2006)
        hits = Array.new(10, 0)
        sample = Bio::Sequence.new("ccccgggtta")
        5000.times { hits[sample.randomize(random).seq.index!('a')] += 1 }
        hits.each(&.should(be_close(500, 100)))
      end
    end
  end

  describe "subseq" do
    seq = Bio::Sequence.new("ACGTACGT")

    it "defaults last to the end and allows an empty result" do
      seq.subseq(5).seq.should eq("ACGT")
      seq.subseq(1).seq.should eq("ACGTACGT")
      seq.subseq(9, 8).seq.should eq("")
      seq.subseq(3, 2).seq.should eq("")
    end

    it "rejects a last before first - 1 and a last past the end" do
      expect_raises(ArgumentError) { seq.subseq(4, 2) }
      expect_raises(IndexError) { seq.subseq(1, 9) }
    end

    it "matches Span.from_one_based slicing" do
      seq.subseq(2, 5).seq.should eq(seq[Bio::Span.from_one_based(2, 5).to_range].seq)
    end
  end

  describe "window_search" do
    seq = Bio::Sequence.new("ACGTA")

    it "returns the whole sequence when no window fits" do
      yielded = 0
      seq.window_search(6) { yielded += 1 }.seq.should eq("ACGTA")
      yielded.should eq(0)
      Bio::Sequence.new("").window_search(1) { yielded += 1 }.seq.should eq("")
      yielded.should eq(0)
    end

    it "yields one window of the full size" do
      windows = [] of String
      seq.window_search(5) { |window| windows << window.seq }.seq.should eq("")
      windows.should eq(["ACGTA"])
    end

    it "keeps residues the steps skip past" do
      windows = [] of String
      seq.window_search(1, 3) { |window| windows << window.seq }.seq.should eq("A")
      windows.should eq(["A", "T"])
    end

    it "rejects sizes below 1" do
      expect_raises(ArgumentError) { seq.window_search(0) { } }
      expect_raises(ArgumentError) { seq.window_search(2, 0) { } }
    end

    it "does not wrap around the origin of a circular sequence" do
      windows = [] of String
      circular = seq.copy_with(topology: Bio::Topology::Circular)
      circular.window_search(3, 3) { |window| windows << window.seq }
      windows.should eq(["ACG"])
    end
  end

  describe "composition and total" do
    it "is empty for an empty sequence" do
      Bio::Sequence.new("").composition.should be_empty
      Bio::Sequence.new("").total({'A' => 1.0}).should eq(0.0)
    end

    it "is case-sensitive and reads absent residues as 0" do
      counts = Bio::Sequence.new("AaN-").composition
      counts.should eq({'A' => 1, 'a' => 1, 'N' => 1, '-' => 1})
      counts['G'].should eq(0)
    end

    it "counts characters outside ASCII" do
      Bio::Sequence.new("aéé").composition.should eq({'a' => 1, 'é' => 2})
    end

    it "takes integer or float weights and ignores unweighted residues" do
      seq = Bio::Sequence.new("catccagtccctggt")
      seq.total({'a' => 1000, 'g' => 100, 't' => 10, 'c' => 1}).should eq(2346.0)
      seq.total({'a' => 0.5}).should eq(1.0)
    end
  end

  describe "splice" do
    seq = Bio::Sequence::NA.new("aaaccgggtt")

    it "reverse-complements spans on the reverse strand" do
      spans = [Bio::Span.new(0, 3), Bio::Span.new(3, 6, strand: Bio::Strand::Reverse)]
      seq.splice(spans).seq.should eq("aaacgg")
    end

    it "joins spans across the origin of a circular molecule" do
      # INSDC join(9..10,1..2) on a 10 bp molecule
      spans = [Bio::Span.from_one_based(9, 10), Bio::Span.from_one_based(1, 2)]
      seq.splice(spans).seq.should eq("ttaa")
    end

    it "keeps unstranded spans and accepts a single span or none" do
      seq.splice(Bio::Span.new(2, 5, strand: Bio::Strand::Unstranded)).seq.should eq("acc")
      seq.splice([] of Bio::Span).seq.should eq("")
      seq.splice(Bio::Span.new(4, 4)).seq.should eq("")
    end

    it "rejects spans past the end and remote spans" do
      expect_raises(IndexError, /ends past/) { seq.splice(Bio::Span.new(8, 11)) }
      expect_raises(ArgumentError, /remote record J00194.1/) do
        seq.splice(Bio::Span.new(0, 2, accession: "J00194.1"))
      end
    end

    it "rejects reverse-strand spans of an amino acid sequence" do
      aa = Bio::Sequence::AA.new("MKV")
      aa.splice(Bio::Span.new(0, 2)).seq.should eq("MK")
      expect_raises(ArgumentError, /no reverse strand/) do
        aa.splice(Bio::Span.new(0, 2, strand: Bio::Strand::Reverse))
      end
    end
  end
end
