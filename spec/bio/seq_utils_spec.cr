require "spec"
require "../../src/bio"

describe Bio::SeqUtils do
  it "averages IUPAC ambiguity for GC fraction" do
    Bio::SeqUtils.gc_fraction("GCN").should be_close(5.0 / 6.0, 1e-12)
    Bio::SeqUtils.gc_fraction("").should eq(0.0)
  end

  it "translates the six frames in forward then reverse order" do
    Bio::SeqUtils.six_frame_translation("ATGAAATAG").should eq(["MK*", "*N", "EI", "LFH", "YF", "IS"])
  end

  it "handles published checksum vectors" do
    Bio::SeqUtils.crc32("123456789").should eq("cbf43926")
    Bio::SeqUtils.crc32("acgtACGTacgt").should eq("64a5c8f3")
    Bio::SeqUtils.crc64("ACGTACGTACGT").should eq("c4fbb762c4a87ebd")
    Bio::SeqUtils.gcg_checksum("abc").should eq(398)
    Bio::SeqUtils.gcg_checksum("ACGTACGTACGT").should eq(5688)
    Bio::SeqUtils.gcg_checksum("A" * 58).should eq((65 * (57 * 58 // 2 + 1)) % 10_000)
    Bio::SeqUtils.seguid("").should eq("2jmj7l5rSw0yVb/vlWAYkK/YBwk")
  end

  it "defines empty, short, and invalid numeric inputs" do
    Bio::SeqUtils.melting_temperature("").should eq(0.0)
    Bio::SeqUtils.melting_temperature("ATGC").should eq(12.0)
    Bio::SeqUtils.local_complexity("").should eq(0.0)
    Bio::SeqUtils.local_complexity("ACGT", 0).should eq(0.0)
    expect_raises(ArgumentError) { Bio::SeqUtils.local_complexity("AC", -1) }
    expect_raises(ArgumentError) { Bio::SeqUtils.gc_fraction("AC-") }
  end

  it "calculates mono and average masses for both nucleic-acid strands" do
    Bio::SeqUtils.molecular_weight("A", :dna).should be_close(329.24412, 1e-6)
    Bio::SeqUtils.molecular_weight("A", :dna, monoisotopic: true).should be_close(331.0682, 0.001)
    Bio::SeqUtils.molecular_weight("A", :dna, double_stranded: true).should be_close(649.46824, 1e-6)
    Bio::SeqUtils.molecular_weight("A", :dna, double_stranded: true, monoisotopic: true).should be_close(653.1248, 1e-4)
    Bio::SeqUtils.molecular_weight("", :dna, monoisotopic: true).should eq(0.0)
    expect_raises(ArgumentError) { Bio::SeqUtils.molecular_weight("N", :dna) }
    expect_raises(ArgumentError) { Bio::SeqUtils.molecular_weight("AT", :rna, double_stranded: true) }
  end

  it "supports nearest-neighbor melting estimates and validates salt inputs" do
    tm = Bio::SeqUtils.melting_temperature("ATGCATGC", :santalucia)
    tm.should be_close(17.4510, 0.001)
    salt_tm = Bio::SeqUtils.melting_temperature("ATGC", :santalucia_salt, 0.05)
    salt_tm.should be_close(12.0 + 16.6 * Math.log10(0.05), 1e-10)
    expect_raises(ArgumentError) { Bio::SeqUtils.melting_temperature("AT", :santalucia, 0.0) }
    expect_raises(ArgumentError) { Bio::SeqUtils.melting_temperature("AT", :wallace, 2.0) }
    expect_raises(ArgumentError) { Bio::SeqUtils.melting_temperature("AN", :santalucia) }
  end

  it "calculates ProtParam properties and pI" do
    Bio::SeqUtils.gravy("A").should eq(1.8)
    Bio::SeqUtils.aromaticity("FWY").should eq(1.0)
    Bio::SeqUtils.aliphatic_index("AVIL").should be_close(100.0 * (1 + 2.9 + 3.9 + 3.9) / 4, 1e-10)
    Bio::SeqUtils.extinction_coefficient("WWYYCC").should eq({13_980, 14_105})
    Bio::SeqUtils.charge_at_ph("K", 7.0).should be > 0
    Bio::SeqUtils.isoelectric_point("K").should be_close(10.1, 0.2)
    Bio::SeqUtils.gravy("").should eq(0.0)
    expect_raises(ArgumentError) { Bio::SeqUtils.gravy("XB") }
  end

  it "computes a reference-defined CAI and handles missing codons" do
    Bio::SeqUtils.codon_adaptation_index("TTT", ["TTT", "TTT", "TTC"]).should eq(1.0)
    Bio::SeqUtils.codon_adaptation_index("TTC", ["TTT", "TTT", "TTC"]).should be_close(0.5, 1e-12)
    Bio::SeqUtils.codon_adaptation_index("TAA", ["TTT"]).should eq(0.0)
    Bio::SeqUtils.codon_adaptation_index("", ["TTT"]).should eq(0.0)
  end
end
