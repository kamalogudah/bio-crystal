require "../../spec_helper"

describe Bio::NucleicAcid do
  describe "BioRuby test_na.rb" do
    it "names one-letter codes (test_NAMES_1_to_name, test_accessor, test_name)" do
      Bio::NucleicAcid.name('A').should eq("Adenine")
      Bio::NucleicAcid.name('a').should eq("Adenine")
    end

    it "weighs a free base (test_WEIGHT, test_weight, test_weight_rna)" do
      Bio::NucleicAcid.weight('a').should eq(135.15)
      Bio::NucleicAcid.weight('A').should eq(135.15)
    end

    it "builds the BioRuby ambiguity regex without changing its argument (test_to_re)" do
      pattern = "yrwskmbdvnatgc"
      re = Bio::NucleicAcid.to_re(pattern)

      re.source.should eq("[tcy][agr][atw][gcs][tgk][acm][tgcyskb][atgrwkd][agcmrsv][atgcyrwskmbdhvn]atgc")
      pattern.should eq("yrwskmbdvnatgc")
    end
  end

  describe "ambiguity codes" do
    it "expands every IUPAC code to its bases" do
      {
        'a' => "a", 'c' => "c", 'g' => "g", 't' => "t", 'u' => "t",
        'r' => "ag", 'y' => "ct", 's' => "cg", 'w' => "at", 'k' => "gt", 'm' => "ac",
        'b' => "cgt", 'd' => "agt", 'h' => "act", 'v' => "acg", 'n' => "acgt",
      }.each do |code, bases|
        Bio::NucleicAcid.bases(code).should eq(bases)
        Bio::NucleicAcid.bases(code.upcase).should eq(bases)
        Bio::NucleicAcid.valid?(code).should be_true
      end
    end

    it "writes u for t in RNA mode" do
      Bio::NucleicAcid.bases('y', rna: true).should eq("cu")
      Bio::NucleicAcid.bases('n', rna: true).should eq("acgu")
    end

    it "maps base sets back to the code that covers them" do
      Bio::NucleicAcid.ambiguity_code("ag").should eq('r')
      Bio::NucleicAcid.ambiguity_code("GA").should eq('r')
      Bio::NucleicAcid.ambiguity_code("cgt").should eq('b')
      Bio::NucleicAcid.ambiguity_code("ry").should eq('n')
      Bio::NucleicAcid.ambiguity_code("aaa").should eq('a')
      Bio::NucleicAcid.ambiguity_code("u").should eq('t')
      Bio::NucleicAcid.ambiguity_code("t", rna: true).should eq('u')
    end

    it "round-trips every code through its bases" do
      "acgtryswkmbdhvn".each_char do |code|
        Bio::NucleicAcid.ambiguity_code(Bio::NucleicAcid.bases(code)).should eq(code)
      end
    end

    it "names ambiguity codes" do
      Bio::NucleicAcid.name('R').should eq("Purine")
      Bio::NucleicAcid.name('y').should eq("Pyrimidine")
      Bio::NucleicAcid.name('M').should eq("Amino")
      Bio::NucleicAcid.name('B').should eq("not A")
      Bio::NucleicAcid.name('n').should eq("Any")
      Bio::NucleicAcid.name('U').should eq("Uracil")
    end
  end

  describe "complement" do
    it "complements every code and keeps case" do
      {'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', 'u' => 'a', 'r' => 'y', 'y' => 'r',
       's' => 's', 'w' => 'w', 'k' => 'm', 'm' => 'k', 'b' => 'v', 'v' => 'b', 'd' => 'h',
       'h' => 'd', 'n' => 'n'}.each do |code, complement|
        Bio::NucleicAcid.complement(code).should eq(complement)
        Bio::NucleicAcid.complement(code.upcase).should eq(complement.upcase)
      end
    end

    it "pairs A with U in RNA mode" do
      Bio::NucleicAcid.complement('A', rna: true).should eq('U')
      Bio::NucleicAcid.complement('m', rna: true).should eq('k')
    end
  end

  describe "to_re" do
    it "matches each ambiguity code against the bases and codes it covers" do
      re = Bio::NucleicAcid.to_re("y")
      %w[c t y].each { |base| (re =~ base).should eq(0) }
      %w[a g r n].each { |base| (re =~ base).should be_nil }
    end

    it "ignores case and supports RNA" do
      (Bio::NucleicAcid.to_re("tgyca") =~ "TGCCA").should eq(0)
      re = Bio::NucleicAcid.to_re("tyn", rna: true)
      re.source.should eq("u[ucy][augcyrwskmbdhvn]")
      (re =~ "UUA").should eq(0)
    end

    it "gives an empty pattern for an empty string" do
      Bio::NucleicAcid.to_re("").source.should eq("")
    end
  end

  describe "weights" do
    it "weighs every unambiguous base" do
      {'a' => 135.15, 'c' => 111.12, 'g' => 151.15, 't' => 126.13, 'u' => 112.10}.each do |base, expected|
        Bio::NucleicAcid.weight(base).should eq(expected)
      end
    end

    it "weighs DNA and RNA polymers as BioRuby does" do
      dna = (135.15 + 126.13 + 151.15 + 111.12) + 4 * (196.11 - 2 * 1.00794) - 3 * 18.015
      rna = (135.15 + 112.10 + 151.15 + 111.12) + 4 * (212.11 - 2 * 1.00794) - 3 * 18.015

      Bio::NucleicAcid.weight("atgc").should be_close(dna, 1e-9)
      Bio::NucleicAcid.weight("AUGC", rna: true).should be_close(rna, 1e-9)
    end

    it "weighs an empty polymer as zero and a one-base string as a polymer" do
      Bio::NucleicAcid.weight("").should eq(0.0)
      Bio::NucleicAcid.weight("a").should be_close(135.15 + 196.11 - 2 * 1.00794, 1e-9)
    end

    it "has no weight for ambiguity codes" do
      Bio::NucleicAcid.weight?('n').should be_nil
      expect_raises(ArgumentError, "No weight for nucleotide 'n'") { Bio::NucleicAcid.weight('n') }
      expect_raises(ArgumentError) { Bio::NucleicAcid.weight("acgn") }
    end
  end

  describe "invalid symbols" do
    it "rejects gaps, digits, stops, and non-ASCII characters" do
      ['-', '.', '*', '1', 'x', 'e', ' ', 'ä'].each do |char|
        Bio::NucleicAcid.valid?(char).should be_false
        Bio::NucleicAcid.name?(char).should be_nil
        Bio::NucleicAcid.bases?(char).should be_nil
        expect_raises(ArgumentError, "Invalid nucleotide code") { Bio::NucleicAcid.name(char) }
        expect_raises(ArgumentError, "Invalid nucleotide code") { Bio::NucleicAcid.bases(char) }
        expect_raises(ArgumentError, "Invalid nucleotide code") { Bio::NucleicAcid.complement(char) }
        expect_raises(ArgumentError, "Invalid nucleotide code") { Bio::NucleicAcid.to_re("ac#{char}") }
      end
    end

    it "rejects empty or invalid base sets" do
      expect_raises(ArgumentError, "No bases given") { Bio::NucleicAcid.ambiguity_code("") }
      expect_raises(ArgumentError, "Invalid nucleotide code '-'") { Bio::NucleicAcid.ambiguity_code("a-") }
    end
  end
end
