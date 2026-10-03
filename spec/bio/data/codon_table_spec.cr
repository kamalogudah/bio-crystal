require "../../spec_helper"

# Every genetic code in NCBI's gc.prt: id => {first name, ncbieaa, sncbieaa}.
private def ncbi_genetic_codes : Hash(Int32, {String, String, String})
  text = File.read(fixture_path("ncbi", "gc.prt"))
  text.scan(/\{\s*name\s+"([^"]*)".*?\bid\s+(\d+)\s*,.*?ncbieaa\s+"([^"]*)".*?sncbieaa\s+"([^"]*)"/m).to_h do |match|
    {match[2].to_i, {match[1].split.join(' '), match[3], match[4]}}
  end
end

describe Bio::CodonTable do
  describe "NCBI provenance" do
    it "holds exactly the genetic codes in gc.prt" do
      codes = ncbi_genetic_codes
      codes.size.should eq(27)
      Bio::CodonTable.ids.should eq(codes.keys.sort!)

      codes.each do |id, (name, ncbieaa, sncbieaa)|
        table = Bio::CodonTable[id]
        table.id.should eq(id)
        table.name.should eq(name)
        table.ncbieaa.should eq(ncbieaa)
        table.sncbieaa.should eq(sncbieaa)
      end
    end
  end

  describe "BioRuby test_codontable.rb" do
    standard = Bio::CodonTable[1]

    it "names and describes table 1 (test_definition)" do
      standard.name.should eq("Standard")
    end

    it "lists NCBI's start codons for table 1 (test_start)" do
      # BioRuby adds gtg; NCBI gc.prt lists only these.
      standard.start_codons.should eq(%w[ttg ctg atg])
    end

    it "lists stop codons (test_stop, test_Starts, test_stops)" do
      standard.stop_codons.should eq(%w[taa tag tga])
    end

    it "translates exact and ambiguous codons (test_accessor)" do
      standard["atg"].should eq('M')
      standard["tag"].should eq('*')
      standard["tra"].should eq('*')
      standard["tar"].should eq('*')
    end

    it "returns a modified copy instead of mutating (test_set_accessor, test_self_copy)" do
      changed = standard.with("atg", 'Y')

      changed["atg"].should eq('Y')
      standard["atg"].should eq('M')
      changed.with("atg", 'M').ncbieaa.should eq(standard.ncbieaa)
    end

    it "iterates codon and residue pairs (test_each, test_table)" do
      pairs = standard.to_a
      pairs.size.should eq(64)
      pairs.first.should eq({"ttt", 'F'})
      pairs.last.should eq({"ggg", 'G'})
      pairs.map(&.[1]).join.should eq(standard.ncbieaa)
    end

    it "reverse-translates (test_revtrans)" do
      standard.reverse_translate('M').should eq(["atg"])
      standard.reverse_translate('a').should eq(%w[gct gcc gca gcg])
      standard.reverse_translate('*').should eq(%w[taa tag tga])
      standard.reverse_translate('U').should be_empty
    end

    it "checks start and stop codons (test_start_codon?, test_stop_codon?)" do
      standard.start_codon?("atg").should be_true
      standard.start_codon?("taa").should be_false
      standard.stop_codon?("atg").should be_false
      standard.stop_codon?("taa").should be_true
    end

    it "shares built-in tables (test_self_accessor, test_Tables)" do
      Bio::CodonTable[1].should be(standard)
      Bio::CodonTable.all.size.should eq(27)
      Bio::CodonTable.all.first.should be(standard)
    end
  end

  describe "codons" do
    standard = Bio::CodonTable[1]

    it "accepts any case and reads U as T" do
      standard.translate("ATG").should eq('M')
      standard.translate("aUg").should eq('M')
      standard.translate("UGA").should eq('*')
      standard.stop_codon?("UAG").should be_true
    end

    it "translates ambiguity codes only when every codon agrees" do
      standard.translate("gcn").should eq('A')
      standard.translate("ytr").should eq('L') # CTR and TTR are all Leu
      standard.translate("ytn").should eq('X') # but TTY is Phe
      standard.translate("ath").should eq('I')
      standard.translate("atn").should eq('X')
      standard.translate("nnn").should eq('X')
      standard["atn"]?.should be_nil
      expect_raises(KeyError, %(No single residue for codon "atn")) { standard["atn"] }
    end

    it "treats an ambiguous codon as a start or stop only if every codon is one" do
      standard.stop_codon?("trr").should be_false # TGG is Trp
      standard.stop_codon?("tar").should be_true
      standard.stop_codon?("tra").should be_true
      standard.start_codon?("ntg").should be_false # GTG is not a start in code 1
      Bio::CodonTable[11].start_codon?("ntg").should be_true
    end

    it "rejects invalid symbols and lengths" do
      ["", "at", "atgc", "a-g", "atx", "at*", "a g", "atä"].each do |codon|
        standard[codon]?.should be_nil
        expect_raises(KeyError) { standard[codon] }
        expect_raises(ArgumentError, "Not a codon") { standard.translate(codon) }
        expect_raises(ArgumentError, "Not a codon") { standard.start_codon?(codon) }
        expect_raises(ArgumentError, "Not a codon") { standard.stop_codon?(codon) }
      end
    end
  end

  describe "alternative genetic codes" do
    it "vertebrate mitochondrial (2)" do
      table = Bio::CodonTable[2]
      table.name.should eq("Vertebrate Mitochondrial")
      table.translate("tga").should eq('W')
      table.translate("ata").should eq('M')
      table.translate("aga").should eq('*')
      table.stop_codons.should eq(%w[taa tag aga agg])
      table.start_codons.should eq(%w[att atc ata atg gtg])
      table.translate("agr").should eq('*')
    end

    it "yeast mitochondrial (3)" do
      table = Bio::CodonTable[3]
      table.translate("ctn").should eq('T')
      table.start_codons.should eq(%w[ata atg gtg])
    end

    it "ciliate nuclear (6)" do
      table = Bio::CodonTable[6]
      table.translate("taa").should eq('Q')
      table.translate("tar").should eq('Q')
      table.stop_codons.should eq(%w[tga])
    end

    it "bacterial, archaeal and plant plastid (11)" do
      table = Bio::CodonTable[11]
      table.ncbieaa.should eq(Bio::CodonTable[1].ncbieaa)
      table.start_codons.should eq(%w[ttg ctg att atc ata atg gtg])
    end

    it "alternative yeast nuclear (12) and Pachysolen (26) reassign CTG" do
      Bio::CodonTable[12].translate("ctg").should eq('S')
      Bio::CodonTable[26].translate("ctg").should eq('A')
    end

    it "SR1 and Gracilibacteria (25) and Balanophoraceae plastid (32)" do
      Bio::CodonTable[25].translate("tga").should eq('G')
      Bio::CodonTable[32].translate("tag").should eq('W')
      Bio::CodonTable[32].stop_codons.should eq(%w[taa tga])
    end

    it "marks context-dependent stops in codes 27, 28, and 31" do
      karyorelict = Bio::CodonTable[27]
      karyorelict.translate("tga").should eq('W')
      karyorelict.translate("taa").should eq('Q')
      karyorelict.stop_codon?("tga").should be_true
      karyorelict.stop_codon?("taa").should be_false
      karyorelict.stop_codons.should eq(%w[tga])

      condylostoma = Bio::CodonTable[28]
      condylostoma.translate("tar").should eq('Q')
      condylostoma.stop_codons.should eq(%w[taa tag tga])

      blastocrithidia = Bio::CodonTable[31]
      blastocrithidia.translate("taa").should eq('E')
      blastocrithidia.stop_codons.should eq(%w[taa tag])
      blastocrithidia.reverse_translate('*').should be_empty
    end

    it "has start and stop codons in every code" do
      Bio::CodonTable.all.each do |table|
        table.start_codons.should contain("atg")
        table.stop_codons.should_not be_empty
      end
    end
  end

  describe "unknown codes" do
    it "raises KeyError or returns nil" do
      [0, 7, 8, 17, 20, 34, -1].each do |id|
        Bio::CodonTable[id]?.should be_nil
        expect_raises(KeyError, "Unknown NCBI genetic code #{id}") { Bio::CodonTable[id] }
      end
    end
  end

  describe "custom tables" do
    it "turns a stop into a sense codon and back" do
      standard = Bio::CodonTable[1]
      sec = standard.with("TGA", 'u')

      sec.translate("tga").should eq('U')
      sec.stop_codons.should eq(%w[taa tag])
      sec.id.should be_nil
      sec.name.should eq("Standard")
      sec.should_not eq(standard)

      back = sec.with("tga", '*')
      back.stop_codons.should eq(%w[taa tag tga])
      back.should eq(Bio::CodonTable.new(standard.ncbieaa, standard.sncbieaa, name: "Standard"))
    end

    it "clears a context-dependent stop when the codon is reassigned" do
      Bio::CodonTable[27].with("tga", 'W').stop_codon?("tga").should be_false
    end

    it "keeps a start mark when only the residue changes" do
      Bio::CodonTable[1].with("ctg", 'S').start_codon?("ctg").should be_true
    end

    it "rejects ambiguous or invalid codons" do
      expect_raises(ArgumentError, %(Not an unambiguous codon: "tgn")) { Bio::CodonTable[1].with("tgn", 'W') }
      expect_raises(ArgumentError, "Not an unambiguous codon") { Bio::CodonTable[1].with("tg", 'W') }
    end

    it "builds from ncbieaa and sncbieaa strings" do
      table = Bio::CodonTable.new("K" * 64, "M" + "-" * 62 + "*", name: "toy")
      table.translate("nnn").should eq('K')
      table.start_codons.should eq(%w[ttt])
      table.stop_codons.should eq(%w[ggg])
      table.sncbieaa.should eq("M" + "-" * 62 + "*")
      table.id.should be_nil
      table.to_s.should eq(%(Bio::CodonTable("toy")))
      Bio::CodonTable[2].inspect.should eq(%(Bio::CodonTable(2, "Vertebrate Mitochondrial")))
    end

    it "validates ncbieaa and sncbieaa strings" do
      expect_raises(ArgumentError, "ncbieaa must be") { Bio::CodonTable.new("K" * 63) }
      expect_raises(ArgumentError, "ncbieaa must be") { Bio::CodonTable.new("k" * 64) }
      expect_raises(ArgumentError, "sncbieaa must be") { Bio::CodonTable.new("K" * 64, "-" * 63) }
      expect_raises(ArgumentError, "sncbieaa must be") { Bio::CodonTable.new("K" * 64, "X" * 64) }
    end

    it "builds from a codon mapping like BioRuby's CodonTable.new(hash)" do
      standard = Bio::CodonTable[1]
      mapping = standard.to_h
      table = Bio::CodonTable.from_codons(mapping, starts: %w[ATG], name: "mine")

      table.ncbieaa.should eq(standard.ncbieaa)
      table.start_codons.should eq(%w[atg])
      table.stop_codons.should eq(%w[taa tag tga])
      table.name.should eq("mine")

      mapping.delete("ggg")
      expect_raises(ArgumentError, %(Missing codon "ggg")) { Bio::CodonTable.from_codons(mapping) }
      expect_raises(ArgumentError, "Not an unambiguous codon") do
        Bio::CodonTable.from_codons(standard.to_h.merge({"nnn" => 'X'}))
      end
      expect_raises(ArgumentError, "ncbieaa must be") do
        Bio::CodonTable.from_codons(standard.to_h.merge({"ggg" => '1'}))
      end
    end
  end

  it "can be shared between fibers" do
    channel = Channel(String).new
    4.times do
      spawn { channel.send(Bio::CodonTable[2].translate("tga").to_s + Bio::CodonTable[11].stop_codons.join) }
    end
    4.times { channel.receive.should eq("Wtaatagtga") }
  end
end
