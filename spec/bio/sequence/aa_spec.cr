require "../../spec_helper"

describe Bio::Sequence::AA do
  describe "BioRuby test_aa.rb and test_sequence.rb" do
    str = "RRLEHTFVFLRNFSLMLLRY"
    obj = Bio::Sequence::AA.new(str)
    all = Bio::Sequence::AA.new("ACDEFGHIKLMNPQRSTVWYU")

    it "removes tabs, line breaks, and spaces and upper-cases" do
      Bio::Sequence::AA.new("RRLEHTFVFL\tRNFSLMLLRY").seq.should eq(str)
      Bio::Sequence::AA.new("RRLEHTFVFL\nRNFSLMLLRY").seq.should eq(str)
      Bio::Sequence::AA.new("RRLEHTFVFL\n\rRNFSLMLLRY").seq.should eq(str)
      Bio::Sequence::AA.new("RRLEHTFVFL RNFSLMLLRY").seq.should eq(str)
      Bio::Sequence::AA.new("S T\tR\nI\rP").seq.should eq("STRIP")
      Bio::Sequence::AA.new("upcase").seq.should eq("UPCASE")
      Bio::Sequence::AA.new("").size.should eq(0)
      all.seq.should eq("ACDEFGHIKLMNPQRSTVWYU")
    end

    it "computes molecular weight" do
      obj.molecular_weight.should be_close(2612.105, 1e-4)
      all.subseq(1, 20).molecular_weight.should be_close(2395.725, 1e-4)
    end

    it "builds a regex" do
      obj.to_re.source.should eq(str)
      Bio::Sequence::AA.new("RBLEHTFVFLRNFSLMLLRY").to_re.source.should eq("R[DNB]LEHTFVFLRNFSLMLLRY")
    end

    it "gives three-letter codes" do
      obj.codes.should eq(%w[Arg Arg Leu Glu His Thr Phe Val Phe Leu Arg Asn Phe Ser Leu Met
        Leu Leu Arg Tyr])
      all.codes.should eq(%w[Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr
        Val Trp Tyr Sec])
    end

    it "gives names" do
      obj.names.should eq(["arginine", "arginine", "leucine", "glutamic acid", "histidine",
                           "threonine", "phenylalanine", "valine", "phenylalanine", "leucine",
                           "arginine", "asparagine", "phenylalanine", "serine", "leucine",
                           "methionine", "leucine", "leucine", "arginine", "tyrosine"])
      all.names.last.should eq("selenocysteine")
    end

    it "randomizes with the same composition" do
      seq = Bio::Sequence::AA.new("MRVLKFGGTSVANAERFLRVADILESNARQGQVATVLSAPAKITNHLVAMIEKTISGQDA")
      seq.randomize.composition.should eq(seq.composition)
      seq.randomize.randomize.composition.should eq(seq.composition)
      seq.randomize(Random.new(1)).should_not eq(seq.randomize(Random.new(2)))
    end

    it "builds a sequence from a composition" do
      composition = Bio::Sequence::AA.new("WWDTGAK").composition
      Bio::Sequence::AA.randomize(composition).composition.should eq(composition)
    end
  end

  describe "boundaries" do
    it "returns empty results for an empty sequence" do
      empty = Bio::Sequence::AA.new("")
      empty.molecular_weight.should eq(0.0)
      empty.codes.should be_empty
      empty.names.should be_empty
      empty.composition.should be_empty
    end

    it "rejects symbols outside the table, including stops" do
      expect_raises(ArgumentError) { Bio::Sequence::AA.new("MK*").codes }
      expect_raises(ArgumentError) { Bio::Sequence::AA.new("M-K").names }
      expect_raises(ArgumentError) { Bio::Sequence::AA.new("MKX").molecular_weight }
    end

    it "matches stops literally in a regex" do
      (Bio::Sequence::AA.new("MK*").to_re =~ "mk*").should eq(0)
    end

    it "is an immutable value" do
      seq = Bio::Sequence::AA.new("mkv")
      seq.should eq(Bio::Sequence::AA.new("MKV"))
      seq[1..].seq.should eq("KV")
      seq.subseq(2, 2).seq.should eq("K")
    end
  end

  it "is what NA#translate returns" do
    Bio::Sequence::NA.new("atgaaa").translate.should eq(Bio::Sequence::AA.new("MK"))
  end
end
