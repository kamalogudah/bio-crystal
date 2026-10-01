require "../spec_helper"

describe Bio::Sequence do
  it "holds residues, entry ID, and definition" do
    seq = Bio::Sequence.new("acgt", entry_id: "s1", definition: "s1 test record")

    seq.seq.should eq("acgt")
    seq.entry_id.should eq("s1")
    seq.definition.should eq("s1 test record")
    seq.size.should eq(4)
    seq.length.should eq(4)
    seq.to_s.should eq("acgt")
    seq.empty?.should be_false
  end

  it "defaults entry ID and definition to nil" do
    seq = Bio::Sequence.new("")

    seq.entry_id.should be_nil
    seq.definition.should be_nil
    seq.empty?.should be_true
  end

  it "compares by value" do
    a = Bio::Sequence.new("ACGT", entry_id: "x", definition: "x d")

    a.should eq(Bio::Sequence.new("ACGT", entry_id: "x", definition: "x d"))
    a.hash.should eq(Bio::Sequence.new("ACGT", entry_id: "x", definition: "x d").hash)
    a.should_not eq(Bio::Sequence.new("ACGA", entry_id: "x", definition: "x d"))
    a.should_not eq(Bio::Sequence.new("ACGT", entry_id: "y", definition: "x d"))
    a.should_not eq(Bio::Sequence.new("ACGT", entry_id: "x"))
  end

  describe "transformations" do
    original = Bio::Sequence.new("acGTn", entry_id: "s1", definition: "s1 demo")

    it "returns new records and keeps the receiver unchanged" do
      original.upcase.should eq(Bio::Sequence.new("ACGTN", entry_id: "s1", definition: "s1 demo"))
      original.downcase.seq.should eq("acgtn")
      original.reverse.seq.should eq("nTGca")
      original.seq.should eq("acGTn")
    end

    it "changes only ASCII letter case" do
      seq = Bio::Sequence.new("aZ*-.é@[`{")

      seq.upcase.seq.should eq("AZ*-.é@[`{")
      seq.downcase.seq.should eq("az*-.é@[`{")
      seq.upcase.seq.valid_encoding?.should be_true
      seq.upcase.seq.size.should eq(10)
    end

    it "slices with zero-based, half-open ranges" do
      original[1...3].seq.should eq("cG")
      original[1..3].seq.should eq("cGT")
      original[-2..].seq.should eq("Tn")
      original[2, 10].seq.should eq("GTn")
      original[5..].seq.should eq("")
      original[1...3].entry_id.should eq("s1")
    end

    it "rejects slices starting outside the sequence" do
      expect_raises(IndexError) { original[6..] }
      expect_raises(IndexError) { original[6, 1] }
    end

    it "replaces fields with copy_with, including clearing them" do
      copy = original.copy_with(entry_id: "s2", definition: nil)

      copy.seq.should eq("acGTn")
      copy.entry_id.should eq("s2")
      copy.definition.should be_nil
    end
  end

  describe "topology" do
    circular = Bio::Sequence.new("ACGTAC", entry_id: "p1", topology: Bio::Topology::Circular)

    it "defaults to linear" do
      Bio::Sequence.new("AC").topology.should eq(Bio::Topology::Linear)
      Bio::Sequence.new("AC").circular?.should be_false
      circular.circular?.should be_true
    end

    it "is part of equality" do
      circular.should_not eq(circular.copy_with(topology: Bio::Topology::Linear))
      circular.should eq(Bio::Sequence.new("ACGTAC", entry_id: "p1", topology: Bio::Topology::Circular))
    end

    it "is kept by whole-sequence transformations" do
      circular.upcase.circular?.should be_true
      circular.reverse.circular?.should be_true
    end

    it "is linear for slices, which do not wrap around the origin" do
      circular[0...3].topology.should eq(Bio::Topology::Linear)
      circular[4, 10].seq.should eq("AC")
    end
  end

  describe "ownership" do
    it "returns the stored residues from seq and to_s without copying" do
      residues = "ACGT"
      seq = Bio::Sequence.new(residues)

      seq.seq.should be(residues)
      seq.to_s.should be(residues)
      String.build { |io| io << seq }.should eq("ACGT")
    end

    it "copies the residues of partial slices and transformations" do
      seq = Bio::Sequence.new("ACGT", entry_id: "a")

      seq[1..].seq.should eq("CGT")
      seq[1..].seq.should_not be(seq.seq)
      seq.upcase.seq.should_not be(seq.seq)
      seq[0..].should_not be(seq)
    end

    it "keeps records usable as hash keys" do
      counts = Hash(Bio::Sequence, Int32).new(0)
      2.times { counts[Bio::Sequence.new("AC", entry_id: "a")] += 1 }

      counts.should eq({Bio::Sequence.new("AC", entry_id: "a") => 2})
    end
  end
end
