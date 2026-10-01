require "../../spec_helper"

private IUPAC = "acgtrymkswbdhvn"

describe Bio::Sequence::NA do
  describe "BioRuby test_na.rb and test_sequence.rb" do
    str = "atgcatgcatgcatgcaaaa"
    obj = Bio::Sequence::NA.new(str)
    rna = Bio::Sequence::NA.new("augcaugcaugcaugcaaaa")

    it "removes tabs, line breaks, and spaces and lower-cases" do
      Bio::Sequence::NA.new("atgcatgcat\tgca\ttgcaaaa").seq.should eq(str)
      Bio::Sequence::NA.new("atgcatgcat\ngca\ntgcaaaa").seq.should eq(str)
      Bio::Sequence::NA.new("atgcatgcat\n\rgca\n\rtgcaaaa").seq.should eq(str)
      Bio::Sequence::NA.new("a g\tc\nt\ra").seq.should eq("agcta")
      Bio::Sequence::NA.new("atgcatgcATGCATGCAAAA").seq.should eq(str)
      Bio::Sequence::NA.new("").size.should eq(0)
      rna.seq.should eq("augcaugcaugcaugcaaaa")
    end

    it "splices join(1..5,8..15)" do
      spans = [Bio::Span.from_one_based(1, 5), Bio::Span.from_one_based(8, 15)]
      obj.splice(spans).seq.should eq("atgcacatgcatg")
    end

    it "forward-complements without changing the receiver" do
      obj.forward_complement.seq.should eq("tacgtacgtacgtacgtttt")
      obj.seq.should eq(str)
    end

    it "reverse-complements, also as complement" do
      obj.reverse_complement.seq.should eq("tacgtacgtacgtacgtttt".reverse)
      obj.complement.should eq(obj.reverse_complement)
      obj.complement.seq.should eq("ttttgcatgcatgcatgcat")
      obj.seq.should eq(str)
    end

    it "complements RNA with u" do
      rna.complement.seq.should eq("uuuugcaugcaugcaugcau")
    end

    it "complements ambiguity codes" do
      Bio::Sequence::NA.new("tacgyrkmhdbvswn").complement.seq.should eq("nwsbvhdkmyrcgta")
      Bio::Sequence::NA.new("uacgyrkmhdbvswn").complement.seq.should eq("nwsbvhdkmyrcgua")
    end

    it "counts codon usage" do
      obj.codon_usage.should eq({"cat" => 1, "caa" => 1, "tgc" => 1, "gca" => 1, "atg" => 2})
    end

    it "computes GC and AT metrics" do
      g_first = Bio::Sequence::NA.new("g" + str[1..])
      obj.gc_percent.should eq(40)
      g_first.gc_percent.should eq(45)
      rna.gc_percent.should eq(40)
      obj.gc_content.should be_close(0.4, Float64::EPSILON)
      g_first.gc_content.should be_close(0.45, Float64::EPSILON)
      obj.at_content.should be_close(0.6, Float64::EPSILON)
      g_first.at_content.should be_close(0.55, Float64::EPSILON)
      obj.gc_skew.should be_close(0.0, Float64::EPSILON)
      g_first.gc_skew.should be_close(1.0 / 9.0, Float64::EPSILON)
      Bio::Sequence::NA.new(g_first.seq.tr("a", "c")).gc_skew.should be_close(-3.0 / 8.0, Float64::EPSILON)
      obj.at_skew.should be_close(1.0 / 3.0, Float64::EPSILON)
      g_first.at_skew.should be_close(3.0 / 11.0, Float64::EPSILON)
    end

    it "lists illegal bases" do
      Bio::Sequence::NA.new("ny" + str[2..]).illegal_bases.should eq(['n', 'y'])
      obj.illegal_bases.should be_empty
      Bio::Sequence::NA.new("tacgyrkmhdbvswn").illegal_bases.should eq("yrkmhdbvswn".chars.sort!)
      Bio::Sequence::NA.new("abcdefghijklmnopqrstuvwxyz-!%#$@").illegal_bases
        .should eq("bdefhijklmnopqrsvwxyz-!%#$@".chars.sort!)
    end

    it "computes molecular weight for DNA and RNA" do
      obj.molecular_weight.should be_close(6174.3974, 1e-4)
      rna.molecular_weight.should be_close(6438.2774, 1e-4)
    end

    it "builds a regex for ambiguity codes" do
      obj.to_re.source.should eq(str)
      Bio::Sequence::NA.new("anrsyw" + str[6..]).to_re.source
        .should eq("a[atgcyrwskmbdhvn][agr][gcs][tcy][atw]gcatgcatgcaaaa")
      Bio::Sequence::NA.new("atgcrymkdhvbswn").to_re.source
        .should eq("atgc[agr][tcy][acm][tgk][atgrwkd][atcwmyh][agcmrsv][tgcyskb][gcs][atw][atgcyrwskmbdhvn]")
      Bio::Sequence::NA.new("augcrymkdhvbswn").to_re.source
        .should eq("augc[agr][ucy][acm][ugk][augrwkd][aucwmyh][agcmrsv][ugcyskb][gcs][auw][augcyrwskmbdhvn]")
    end

    it "names bases" do
      obj.splice(Bio::Span.from_one_based(1, 3)).names.should eq(%w[Adenine Thymine Guanine])
      Bio::Sequence::NA.new("acgtu").names.should eq(%w[Adenine Cytosine Guanine Thymine Uracil])
    end

    it "converts between DNA and RNA" do
      u_first = Bio::Sequence::NA.new("u" + str[1..])
      u_first.seq.should eq("utgcatgcatgcatgcaaaa")
      u_first.dna.seq.should eq("ttgcatgcatgcatgcaaaa")
      obj.rna.seq.should eq("augcaugcaugcaugcaaaa")
      obj.seq.should eq(str)
    end

    it "translates DNA and RNA" do
      obj.translate.seq.should eq("MHACMQ")
      rna.translate.seq.should eq("MHACMQ")
    end

    it "keeps composition when randomized, also when chained" do
      obj.randomize.composition.should eq(obj.composition)
      obj.randomize.randomize.composition.should eq(obj.composition)
    end

    it "builds from counts, including u" do
      counts = {'a' => 10, 'c' => 20, 'g' => 30, 'u' => 40}
      Bio::Sequence::NA.randomize(counts).composition.should eq(counts)
    end
  end

  describe "translation frames (BioRuby TestSequenceNATranslation)" do
    #      K  P  G  F  *       frame 1
    obj = Bio::Sequence::NA.new("aaacccgggttttaa")

    it "translates each of the six frames" do
      obj.translate.seq.should eq("KPGF*")
      obj.translate(1).seq.should eq("KPGF*")
      obj.translate(2).seq.should eq("NPGF")
      obj.translate(3).seq.should eq("TRVL")
      obj.translate(4).seq.should eq("LKPGF")
      obj.translate(5).seq.should eq("*NPG")
      obj.translate(6).seq.should eq("KTRV")
    end

    it "reads -1, -2, -3 as frames 4, 5, 6" do
      obj.translate(-1).should eq(obj.translate(4))
      obj.translate(-2).should eq(obj.translate(5))
      obj.translate(-3).should eq(obj.translate(6))
    end

    it "rejects other frames, which BioRuby reads as frame 1" do
      [0, 7, -4].each do |frame|
        expect_raises(ArgumentError, /reading frame #{frame}/) { obj.translate(frame) }
      end
    end

    it "uses the unknown residue for codons without one residue" do
      n_codon = Bio::Sequence::NA.new("aaaNccgggttttaa")
      n_codon.translate.seq.should eq("KXGF*")
      n_codon.translate(1, 1, 'O').seq.should eq("KOGF*")
    end

    it "takes a modified codon table" do
      seleno = Bio::CodonTable[1].with("tga", 'U')
      Bio::Sequence::NA.new("tgacccgggttttaa").translate(1, seleno).seq.should eq("UPGF*")
    end

    it "translates a single codon in every frame (BioRuby TestNATranslate)" do
      aaa = Bio::Sequence::NA.new("AAA")
      [{1, "K"}, {2, ""}, {3, ""}, {4, "F"}, {5, ""}, {6, ""}].each do |(frame, protein)|
        aaa.translate(frame).seq.should eq(protein)
      end
    end
  end

  describe "translation boundaries" do
    it "translates empty and short sequences to empty proteins" do
      ["", "a", "ac"].each do |residues|
        (1..6).each { |frame| Bio::Sequence::NA.new(residues).translate(frame).seq.should eq("") }
      end
    end

    it "translates ambiguous codons that resolve to one residue" do
      Bio::Sequence::NA.new("ctnggntar").translate.seq.should eq("LG*")
      Bio::Sequence::NA.new("nnnatr").translate.seq.should eq("XX")
    end

    it "uses the unknown residue for gaps and other symbols" do
      Bio::Sequence::NA.new("atg---a-gxyz").translate.seq.should eq("MXXX")
    end

    it "takes a table by NCBI number and rejects unknown numbers" do
      Bio::Sequence::NA.new("tgaaga").translate(1, 2).seq.should eq("W*")
      expect_raises(KeyError) { Bio::Sequence::NA.new("tga").translate(1, 7) }
    end

    it "rejects a non-ASCII unknown residue" do
      expect_raises(ArgumentError, /ASCII/) { Bio::Sequence::NA.new("nnn").translate(1, 1, 'é') }
    end

    it "translates RNA on the reverse strand" do
      Bio::Sequence::NA.new("uuu").translate(4).seq.should eq("K")
    end
  end

  describe "complements" do
    it "satisfies revcomp(revcomp(s)) == s for every IUPAC code" do
      dna = Bio::Sequence::NA.new(IUPAC)
      dna.reverse_complement.reverse_complement.should eq(dna)
      dna.forward_complement.forward_complement.should eq(dna)
      rna = Bio::Sequence::NA.new(IUPAC.tr("t", "u"))
      rna.reverse_complement.reverse_complement.should eq(rna)
    end

    it "satisfies revcomp(revcomp(s)) == s for random sequences" do
      random = Random.new(42)
      alphabet = IUPAC + "-."
      100.times do
        residues = String.build { |io| random.rand(0..200).times { io << alphabet[random.rand(alphabet.size)] } }
        seq = Bio::Sequence::NA.new(residues)
        seq.reverse_complement.reverse_complement.should eq(seq)
      end
    end

    it "handles empty and one-base sequences" do
      Bio::Sequence::NA.new("").reverse_complement.seq.should eq("")
      Bio::Sequence::NA.new("a").reverse_complement.seq.should eq("t")
      Bio::Sequence::NA.new("n").reverse_complement.seq.should eq("n")
    end

    it "keeps gaps and other symbols" do
      Bio::Sequence::NA.new("ac-g.*x").reverse_complement.seq.should eq("x*.c-gt")
    end
  end

  describe "metrics boundaries" do
    it "returns zero for empty or all-ambiguous sequences" do
      ["", "nnnn", "--"].each do |residues|
        seq = Bio::Sequence::NA.new(residues)
        seq.gc_percent.should eq(0)
        seq.gc_content.should eq(0.0)
        seq.at_content.should eq(0.0)
        seq.gc_skew.should eq(0.0)
        seq.at_skew.should eq(0.0)
      end
      Bio::Sequence::NA.new("").molecular_weight.should eq(0.0)
      Bio::Sequence::NA.new("").codon_usage.should be_empty
      Bio::Sequence::NA.new("").names.should be_empty
    end

    it "does not count ambiguity codes as G or C" do
      seq = Bio::Sequence::NA.new("gcsn")
      seq.gc_percent.should eq(100)
      seq.gc_content.should eq(1.0)
    end

    it "counts u as t in AT metrics" do
      Bio::Sequence::NA.new("aauu").at_skew.should eq(0.0)
      Bio::Sequence::NA.new("aauu").at_content.should eq(1.0)
    end

    it "rejects ambiguity codes where a value needs concrete bases" do
      expect_raises(ArgumentError) { Bio::Sequence::NA.new("acgn").molecular_weight }
      expect_raises(ArgumentError) { Bio::Sequence::NA.new("ac-g").names }
      expect_raises(ArgumentError) { Bio::Sequence::NA.new("ac-g").to_re }
    end

    it "ignores trailing bases in codon usage" do
      Bio::Sequence::NA.new("atgatgc").codon_usage.should eq({"atg" => 2})
    end
  end

  it "is an immutable value" do
    seq = Bio::Sequence::NA.new("acgt")
    seq.should eq(Bio::Sequence::NA.new("ACGT"))
    seq.hash.should eq(Bio::Sequence::NA.new("ACGT").hash)
    seq[1, 2].should eq(Bio::Sequence::NA.new("cg"))
    seq[1..].seq.should eq("cgt")
    expect_raises(IndexError) { seq[5, 1] }
  end

  it "keeps the input string when it is already normalized" do
    residues = "acgt"
    Bio::Sequence::NA.new(residues).seq.should be(residues)
  end
end
