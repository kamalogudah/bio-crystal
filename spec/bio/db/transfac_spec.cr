require "../../spec_helper"

# TRANSFAC is parser-only: BioRuby has no test_transfac.rb, and TRANSFAC
# records are licensed, so every case runs on original, invented entries
# in the TRANSFAC 7.0 layout (spec/fixtures/transfac/demo.dat). The
# detection case of BioRuby's test_autodetection.rb is restated too.

private def transfac_entries : Array(Bio::TRANSFAC)
  Bio::FlatFile.open(Bio::TRANSFAC, fixture_path("transfac", "demo.dat"), &.to_a)
end

describe Bio::TRANSFAC do
  entries = transfac_entries

  it "skips the release header and picks each class from the accession" do
    entries.map(&.class).should eq([Bio::TRANSFAC::MATRIX, Bio::TRANSFAC::SITE, Bio::TRANSFAC::FACTOR,
                                    Bio::TRANSFAC::GENE, Bio::TRANSFAC::CLASS, Bio::TRANSFAC::CELL])
    entries.map(&.entry_id).should eq(%w[M99001 R99001 T99001 G990001 C9901 9001])
    Bio::TRANSFAC.auto("AC  X1\n//\n").class.should eq(Bio::TRANSFAC)
  end

  describe Bio::TRANSFAC::MATRIX do
    matrix = entries[0].as(Bio::TRANSFAC::MATRIX)

    it "reads the common fields" do
      {matrix.ac, matrix.id, matrix.na, matrix.de}.should eq({"M99001", "V$DEMO_01", "DemoF",
                                                              "demonstration binding factor"})
      matrix.definition.should eq(matrix.de)
      matrix.dt.should eq(["01.01.2000 (created); xyz.", "02.02.2001 (updated); abc."])
      matrix.date.should eq(matrix.dt)
      matrix.cc.should eq("compiled sequences, all of them invented")
      matrix.ba.should eq("5 functional elements in 2 genes")
      matrix.bf.should eq(["T99001; DemoF; Species: demo, Demonstratia alpha.",
                           "T99002; DemoG; Species: demo, Demonstratia beta."])
    end

    it "reads the matrix, with frequencies, and the consensus" do
      matrix.matrix_header.should eq(%w[A C G T])
      matrix.ma.should eq([[1.0, 2.0, 2.0, 2.0], [0.0, 2.0, 2.0, 3.0], [1.0, 1.0, 5.0, 0.0],
                           [7.0, 0.0, 0.0, 0.0], [0.5, 0.5, 3.0, 3.0]])
      matrix.matrix.should eq(matrix.ma)
      matrix.consensus.should eq("NNGAK")
    end

    it "reads references" do
      matrix.rn.should eq(["[1]", "[2]"])
      matrix.rt.should eq(["An invented article title", "that spans two lines", "A second invented title"])
      refs = matrix.references
      refs[0].should eq(Bio::Reference.new(authors: ["Example A.", "Sample B."],
        title: "An invented article title that spans two lines", journal: "J. Demo. 9:90-99 (1999).",
        year: 1999, pubmed: "99999999"))
      {refs[1].authors.to_a, refs[1].year, refs[1].pubmed}.should eq({["Other C."], 2001, nil})
    end

    it "accepts a PO header and a row without a consensus letter" do
      entry = Bio::TRANSFAC.auto("AC  M1\nXX\nPO  A C G T\n01  1 2 3 4\n//\n").as(Bio::TRANSFAC::MATRIX)
      {entry.ma, entry.consensus}.should eq({[[1.0, 2.0, 3.0, 4.0]], "N"})
    end

    it "raises for a malformed row" do
      error = expect_raises(Bio::ParseError) do
        Bio::TRANSFAC.auto("AC  M1\nXX\nP0  A C G T\n01  1 2 3 4 N\n02  1 x 3 4 N\n//\n").as(Bio::TRANSFAC::MATRIX).ma
      end
      {error.format, error.line_number, error.entry_id}.should eq({"TRANSFAC", 5, "M1"})
      expect_raises(Bio::ParseError, /3 columns/) do
        Bio::TRANSFAC.auto("AC  M1\nP0  A C G T\n01  1 2 3\n//\n").as(Bio::TRANSFAC::MATRIX).ma
      end
    end
  end

  describe Bio::TRANSFAC::SITE do
    site = entries[1].as(Bio::TRANSFAC::SITE)

    it "reads the site fields, with RE kept apart from references" do
      {site.ty, site.re, site.sq, site.el, site.sf, site.st, site.s1}.should eq(
        {"DNA", "enhancer", "aggTGACTCAcc", "DEMO-site", "-120", "-110", "transcription start site"})
      site.bf.should eq(["T99001; DemoF; Species: demo, Demonstratia alpha."])
      site.so.should eq(["0001; demo cell line."])
      site.mm.should eq(["gel retardation", "footprinting"])
      site.dr.should eq(["EMBL: XX000001; DEMO1; 101-111."])
      site.references.should be_empty
      site.to_biosequence.seq.should eq("aggTGACTCAcc")
    end
  end

  describe Bio::TRANSFAC::FACTOR do
    factor = entries[2].as(Bio::TRANSFAC::FACTOR)

    it "reads the factor fields" do
      {factor.fa, factor.os, factor.org_species, factor.oc, factor.org_class}.should eq(
        {"DemoF", "demo, Demonstratia alpha", "demo, Demonstratia alpha", "Eukaryota; Demonstratia.",
         "Eukaryota; Demonstratia."})
      factor.sy.should eq(["DemoF", "demo factor 1", "DF1"])
      {factor.ho, factor.cl, factor.sz}.should eq({"DemoG (demo).", "C9901; bZIP; 1.1.1.1.1.", "60 AA; 6.6 kDa (calc.)."})
      factor.sq.should eq("MKVLAAGIVLALLSSHAQAETDKPLRGFEVNNLWTSRAPEQGIKLDEMSVRRYTP")
      factor.sc.should eq("translated from EMBL #XX000001")
      factor.ft.should eq(["1   20    PF99999; demo domain.", "21   60    basic region."])
      factor.interacting_factors.should eq(["T99002 DemoG; demo."])
      factor.mx.should eq(["M99001 V$DEMO_01."])
      factor.bs.should eq(["R99001; DEMO$GENE_01; Quality: 1; DEMO, demo."])
      factor.to_biosequence.size.should eq(55)
    end
  end

  describe "genes, classes, and cells" do
    it "reads their fields" do
      gene = entries[3].as(Bio::TRANSFAC::GENE)
      {gene.sd, gene.de, gene.bs, gene.co, gene.tr}.should eq(
        {"DemoGene", "demonstration gene", ["R99001; DEMO$GENE_01; -120..-110."], ["C99001."], ["99001."]})
      klass = entries[4].as(Bio::TRANSFAC::CLASS)
      {klass.cl, klass.sd, klass.bf, klass.dr}.should eq(
        {"bZIP", "basic region + leucine zipper", ["T99001 DemoF; demo."], ["PROSITE: PS99001."]})
      entries[5].as(Bio::TRANSFAC::CELL).cd.should eq("demo cell line")
      entries[5].to_biosequence.seq.should eq("")
    end
  end

  describe "detection" do
    it "detects BioRuby's test_transfac text and the release header, and nothing else" do
      detector = Bio::FormatDetector.default
      detector.detect(File.read(fixture_path("transfac", "demo.dat")).to_slice).should eq("TRANSFAC")
      detector.detect("AC  M99999\nXX\nID  V$XXXX_99\n".to_slice).should eq("TRANSFAC")
      Bio::TRANSFAC.detect?("AC   X1\n".to_slice).should be_false
      Bio::TRANSFAC.detect?("ID  X\nAC  X1\n".to_slice).should be_false
      Bio::TRANSFAC.detect?("VV  header\nXX\n//\n".to_slice).should be_false
    end

    it "reads through Bio::FlatFile.auto as the accession's class" do
      Bio::FlatFile.auto(fixture_path("transfac", "demo.dat"), &.map(&.class).to_a.first).should eq(Bio::TRANSFAC::MATRIX)
    end
  end
end
