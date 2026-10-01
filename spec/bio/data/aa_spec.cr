require "../../spec_helper"

describe Bio::AminoAcid do
  describe "BioRuby test_aa.rb" do
    it "converts between one-letter, three-letter, and name forms" do
      Bio::AminoAcid.to_3('A').should eq("Ala")       # test_13, test_one2three, test_to_3_1
      Bio::AminoAcid.name('A').should eq("alanine")   # test_1n, test_one2name
      Bio::AminoAcid.to_1("alanine").should eq('A')   # test_to_1_name, test_name2one
      Bio::AminoAcid.to_1("Ala").should eq('A')       # test_to_1_3, test_three2one
      Bio::AminoAcid.to_1('A').should eq('A')         # test_to_1_1
      Bio::AminoAcid.to_3("alanine").should eq("Ala") # test_to_3_name, test_name2three
      Bio::AminoAcid.to_3("Ala").should eq("Ala")     # test_to_3_3
      Bio::AminoAcid.name("Ala").should eq("alanine") # test_three2name
    end

    it "builds the BioRuby ambiguity regex (test_to_re)" do
      Bio::AminoAcid.to_re("BZACDEFGHIKLMNPQRSTVWYU").source.should eq("[DNB][EQZ]ACDEFGHIKLMNPQRSTVWYU")
    end
  end

  it "accepts any case for every form" do
    Bio::AminoAcid.to_3('w').should eq("Trp")
    Bio::AminoAcid.to_3("w").should eq("Trp")
    Bio::AminoAcid.to_1("TRP").should eq('W')
    Bio::AminoAcid.to_1("Tryptophan").should eq('W')
    Bio::AminoAcid.name("trp").should eq("tryptophan")
  end

  it "round-trips every code through its three-letter code and name" do
    "ACDEFGHIKLMNPQRSTVWYUOBZJX".each_char do |code|
      Bio::AminoAcid.valid?(code).should be_true
      Bio::AminoAcid.to_1(Bio::AminoAcid.to_3(code)).should eq(code)
      Bio::AminoAcid.to_1(Bio::AminoAcid.name(code)).should eq(code)
    end
  end

  it "covers selenocysteine, pyrrolysine, and the ambiguity codes" do
    Bio::AminoAcid.to_3('U').should eq("Sec")
    Bio::AminoAcid.to_3('O').should eq("Pyl")
    Bio::AminoAcid.name('B').should eq("asparagine or aspartic acid")
    Bio::AminoAcid.name("Glx").should eq("glutamine or glutamic acid")
    Bio::AminoAcid.to_3('J').should eq("Xle")
    Bio::AminoAcid.to_1("unknown").should eq('X')
  end

  describe "weights" do
    it "weighs free amino acids" do
      Bio::AminoAcid.weight('A').should eq(89.09)
      Bio::AminoAcid.weight('w').should eq(204.23)
      Bio::AminoAcid.weight('U').should eq(168.06)
    end

    it "weighs a peptide less one water per bond" do
      Bio::AminoAcid.weight("ACD").should be_close(89.09 + 121.15 + 133.10 - 2 * 18.015, 1e-9)
      Bio::AminoAcid.weight("A").should eq(89.09)
      Bio::AminoAcid.weight("").should eq(0.0)
    end

    it "has no weight for pyrrolysine, ambiguity codes, or stops" do
      "OBZJX".each_char do |code|
        Bio::AminoAcid.weight?(code).should be_nil
        expect_raises(ArgumentError, "No weight for amino acid") { Bio::AminoAcid.weight(code) }
      end
      expect_raises(ArgumentError, "Unknown amino acid '*'") { Bio::AminoAcid.weight("MK*") }
    end
  end

  describe "to_re" do
    it "expands every ambiguity code and ignores case" do
      re = Bio::AminoAcid.to_re("MBZJX")
      re.source.should eq("M[DNB][EQZ][ILJ][ACDEFGHIKLMNPQRSTVWYUOX]")
      (re =~ "mdqlk").should eq(0)
      (re =~ "MDQLB").should be_nil
    end

    it "matches stops literally" do
      (Bio::AminoAcid.to_re("K*") =~ "MK*").should eq(1)
    end
  end

  describe "invalid symbols" do
    it "rejects characters and strings outside the table" do
      ['*', '-', '1', ' ', 'é'].each do |char|
        Bio::AminoAcid.valid?(char).should be_false
        Bio::AminoAcid.to_3?(char).should be_nil
        expect_raises(ArgumentError, "Unknown amino acid") { Bio::AminoAcid.to_3(char) }
      end
      ["", "Al", "Alaa", "Ter", "stop", "glycin"].each do |code|
        Bio::AminoAcid.to_1?(code).should be_nil
        Bio::AminoAcid.name?(code).should be_nil
        expect_raises(ArgumentError, "Unknown amino acid") { Bio::AminoAcid.to_1(code) }
      end
      expect_raises(ArgumentError, "Unknown amino acid '-'") { Bio::AminoAcid.to_re("A-C") }
    end
  end
end
