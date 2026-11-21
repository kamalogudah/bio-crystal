require "../../spec_helper"

private DEMO_COUNTS  = [[7.0, 1.0, 1.0, 1.0], [0.0, 10.0, 0.0, 0.0], [0.0, 0.0, 9.0, 1.0], [5.0, 0.0, 0.0, 5.0]]
private DEMO2_COUNTS = [[3.0, 0.0, 1.0, 0.0], [0.0, 4.0, 0.0, 0.0]]

private def motif_fixture(name : String) : String
  File.read(fixture_path("motif", name))
end

private def demo_motif : Bio::Motif::PFM
  Bio::Motif::PFM.new(DEMO_COUNTS, name: "Demo", id: "DEMO0001.1")
end

describe Bio::Motif::JASPAR do
  it "reads the lettered layout" do
    motifs = Bio::Motif::JASPAR.read(motif_fixture("demo.jaspar"))
    motifs.size.should eq(2)
    motifs[0].id.should eq("DEMO0001.1")
    motifs[0].name.should eq("Demo")
    motifs[0].counts.should eq(DEMO_COUNTS)
    motifs[1].name.should eq("Second")
    motifs[1].counts.should eq(DEMO2_COUNTS)
    Bio::Motif::JASPAR.open(fixture_path("motif", "demo.jaspar")).map(&.id).should eq(["DEMO0001.1", "DEMO0002.1"])
  end

  it "reads the headerless four-row layout" do
    motif = Bio::Motif::JASPAR.read(motif_fixture("demo.pfm")).first
    motif.counts.should eq(DEMO_COUNTS)
    motif.id.should be_nil
    motif.name.should eq("")
  end

  it "separates headerless matrices by their > lines and accepts bare rows" do
    text = ">one\n1 0 0 0\n0 1 0 0\n0 0 1 0\n0 0 0 1\n>two\n2 0\n0 2\n0 0\n0 0\n"
    motifs = Bio::Motif::JASPAR.read(text)
    motifs.map(&.name).should eq(["one", "two"])
    motifs[0].consensus.should eq("ACGT")
    motifs[1].counts.should eq([[2.0, 0.0, 0.0, 0.0], [0.0, 2.0, 0.0, 0.0]])
  end

  it "puts ACGT rows in ACGT order and reads brackets or none, CRLF, and fractions" do
    text = ">X1 name with words\r\nT [0 1.5]\r\nG 0 0\r\nC [ 0 0 ]\r\nA  1  0\r\n"
    motif = Bio::Motif::JASPAR.read(text).first
    motif.id.should eq("X1")
    motif.name.should eq("name with words")
    motif.counts.should eq([[1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.5]])
  end

  it "keeps the file's letter order for other alphabets" do
    text = ">P\nM [ 2 ]\nK [ 1 ]\n"
    motif = Bio::Motif::JASPAR.read(text).first
    motif.alphabet.should eq("MK")
    motif.counts.should eq([[2.0, 1.0]])
  end

  it "round trips through the writer" do
    motifs = Bio::Motif::JASPAR.read(motif_fixture("demo.jaspar"))
    text = Bio::Motif::JASPAR.to_s(motifs)
    text.should eq(<<-JASPAR)
      >DEMO0001.1 Demo
      A  [  7  0  0  5 ]
      C  [  1 10  0  0 ]
      G  [  1  0  9  0 ]
      T  [  1  0  1  5 ]
      >DEMO0002.1 Second
      A  [ 3 0 ]
      C  [ 0 4 ]
      G  [ 1 0 ]
      T  [ 0 0 ]\n
      JASPAR
    Bio::Motif::JASPAR.read(text).should eq(motifs)
    Bio::Motif::JASPAR.read(text).map(&.id).should eq(motifs.map(&.id))
  end

  it "writes fractions and unnamed motifs" do
    text = Bio::Motif::JASPAR.to_s([Bio::Motif::PFM.new([[1.5, 0.0, 0.0, 2.0]])])
    text.should eq(">motif\nA  [ 1.5 ]\nC  [   0 ]\nG  [   0 ]\nT  [   2 ]\n")
  end

  it "rejects malformed matrices with the line" do
    expect_raises(Bio::ParseError, /differ in length.*line 3/m) { Bio::Motif::JASPAR.read(">x\nA [ 1 2 ]\nC [ 1 ]\nG [ 1 2 ]\nT [ 1 2 ]\n") }
    expect_raises(Bio::ParseError, /"x".*line 2/m) { Bio::Motif::JASPAR.read(">x\nA [ 1 x ]\n") }
    expect_raises(Bio::ParseError, /negative/) { Bio::Motif::JASPAR.read(">x\nA [ -1 ]\nC [ 1 ]\nG [ 1 ]\nT [ 1 ]\n") }
    expect_raises(Bio::ParseError, /nan|"nan"/i) { Bio::Motif::JASPAR.read(">x\nA [ nan ]\nC [ 1 ]\nG [ 1 ]\nT [ 1 ]\n") }
    expect_raises(Bio::ParseError, /no rows/) { Bio::Motif::JASPAR.read(">x\n>y\nA [ 1 ]\nC [ 1 ]\nG [ 1 ]\nT [ 1 ]\n") }
    expect_raises(Bio::ParseError, /four rows/) { Bio::Motif::JASPAR.read("1 2\n3 4\n") }
    expect_raises(Bio::ParseError, /repeated/) { Bio::Motif::JASPAR.read(">x\nA [ 1 ]\nA [ 1 ]\n") }
    expect_raises(Bio::ParseError, /letters and some do not/) { Bio::Motif::JASPAR.read(">x\nA [ 1 ]\n1\n") }
    expect_raises(Bio::ParseError, /no counts/) { Bio::Motif::JASPAR.read(">x\nA\n") }
    # three rows are a three-letter alphabet, not an error: the reader cannot tell a truncated file from one
    Bio::Motif::JASPAR.read(">x\nA [ 1 ]\nC [ 1 ]\nG [ 1 ]\n").first.alphabet.should eq("ACG")
  end

  it "reads empty input as no motifs" do
    Bio::Motif::JASPAR.read("").should be_empty
    Bio::Motif::JASPAR.read("\n\n").should be_empty
  end
end

describe Bio::Motif::TRANSFAC do
  it "reads entries with their identifiers and fields" do
    motifs = Bio::Motif::TRANSFAC.read(motif_fixture("demo.transfac"))
    motifs.size.should eq(2)
    first = motifs[0]
    first.id.should eq("M99001")
    first.name.should eq("V$DEMO_01")
    first.counts.should eq(DEMO_COUNTS)
    first.attributes["BF"].should eq(["T99001; DemoFactor; Species: demo.", "T99002; OtherFactor; Species: demo."])
    first.attributes["DT"].should eq(["01.01.2026"])
    first.attributes["CC"].should eq(["hand-written for the specs"])
    first.attributes.has_key?("XX").should be_false
    motifs[1].counts.should eq(DEMO2_COUNTS)
    Bio::Motif::TRANSFAC.open(fixture_path("motif", "demo.transfac")).size.should eq(2)
  end

  it "round trips counts, identifiers, names, and fields" do
    motifs = Bio::Motif::TRANSFAC.read(motif_fixture("demo.transfac"))
    again = Bio::Motif::TRANSFAC.read(Bio::Motif::TRANSFAC.to_s(motifs))
    again.should eq(motifs)
    again.map(&.id).should eq(motifs.map(&.id))
    again.map(&.name).should eq(motifs.map(&.name))
    again[0].attributes.should eq(motifs[0].attributes)
  end

  it "writes the IUPAC consensus letter for each position" do
    text = Bio::Motif::TRANSFAC.to_s([demo_motif])
    text.should contain("P0      A      C      G      T\n")
    text.should contain("01      7      1      1      1 A\n")
    text.should contain("04      5      0      0      5 W\n") # A and T at 50% each: 0.25 is the cutoff
    text.should end_with("XX\n//\n")
  end

  it "accepts fractional counts, the PO spelling, any column order, and no AC line" do
    text = "ID  X\nPO  T  A  C  G\n01  1.5  2  0  0\n02  0  0  1  0\n//\n"
    motif = Bio::Motif::TRANSFAC.read(text).first
    motif.id.should be_nil
    # the header says T A C G: 1.5 T and 2 A in the first row, 1 C in the second
    motif.counts.should eq([[2.0, 0.0, 0.0, 1.5], [0.0, 1.0, 0.0, 0.0]])
  end

  it "skips entries without a matrix and reads the last entry without //" do
    text = "AC  T00001\nID  a factor\n//\nAC  M00001\nP0 A C G T\n01 1 0 0 0\n"
    motifs = Bio::Motif::TRANSFAC.read(text)
    motifs.map(&.id).should eq(["M00001"])
  end

  it "rejects malformed matrices" do
    expect_raises(Bio::ParseError, /should be 2/) { Bio::Motif::TRANSFAC.read("P0 A C G T\n01 1 0 0 0\n03 1 0 0 0\n//\n") }
    expect_raises(Bio::ParseError, /fields/) { Bio::Motif::TRANSFAC.read("P0 A C G T\n01 1 0 0\n//\n") }
    expect_raises(Bio::ParseError, /line 2/) { Bio::Motif::TRANSFAC.read("P0 A C G T\n01 1 x 0 0\n//\n") }
    expect_raises(Bio::ParseError, /no rows/) { Bio::Motif::TRANSFAC.read("P0 A C G T\nXX\n//\n") }
    expect_raises(Bio::ParseError, /not a letter/) { Bio::Motif::TRANSFAC.read("P0 A CC G T\n//\n") }
    expect_raises(Bio::ParseError, /Unexpected line/) { Bio::Motif::TRANSFAC.read("P0 A C G T\n01 1 0 0 0\nnonsense\n//\n") }
    expect_raises(Bio::ParseError, /negative/) { Bio::Motif::TRANSFAC.read("P0 A C G T\n01 1 -1 0 0\n//\n") }
  end

  it "reads empty input as no motifs" do
    Bio::Motif::TRANSFAC.read("").should be_empty
  end
end

describe Bio::Motif::MEME do
  it "reads a minimal motif file, scaling probabilities by nsites" do
    motifs, background = Bio::Motif::MEME.read_with_background(motif_fixture("demo.meme"))
    motifs.size.should eq(2)
    motifs[0].id.should eq("DEMO0001.1")
    motifs[0].name.should eq("Demo")
    motifs[0].counts.each_with_index { |row, i| row.each_with_index { |v, j| v.should be_close(DEMO_COUNTS[i][j], 1e-9) } }
    motifs[0].attributes["evalue"].should eq(["0.0"])
    motifs[1].name.should eq("DEMO0002.1") # no alternative name: the identifier
    motifs[1].counts.should eq(DEMO2_COUNTS)
    motifs[1].attributes["evalue"].should eq(["0.0015"])
    background.try(&.['A']).should eq(0.3)
    background.try(&.['C']).should eq(0.2)
    Bio::Motif::MEME.read(motif_fixture("demo.meme")).size.should eq(2)
    Bio::Motif::MEME.open(fixture_path("motif", "demo.meme")).size.should eq(2)
  end

  it "keeps probabilities when the file gives no nsites" do
    text = "MEME version 4\n\nALPHABET= ACGT\n\nMOTIF m\nletter-probability matrix: alength= 4 w= 1\n 0.5 0.5 0 0\n"
    Bio::Motif::MEME.read(text).first.counts.should eq([[0.5, 0.5, 0.0, 0.0]])
  end

  it "reads a protein matrix by its alength and a custom alphabet name as an error" do
    row = (["0.05"] * 20).join(' ')
    motif = Bio::Motif::MEME.read("MOTIF p\nletter-probability matrix: alength= 20 w= 1 nsites= 20\n #{row}\n").first
    motif.alphabet.should eq("ACDEFGHIKLMNPQRSTVWY")
    motif.counts.first.each(&.should(be_close(1.0, 1e-12)))
    expect_raises(Bio::ParseError, /names no alphabet/) { Bio::Motif::MEME.read("MOTIF p\nletter-probability matrix: alength= 3 w= 1\n 0.2 0.3 0.5\n") }
  end

  it "reads the motifs of a MEME report" do
    motifs = Bio::Motif::MEME.read(File.read(fixture_path("meme", "dna.meme.txt")))
    motifs.should_not be_empty
    motifs.each { |motif| motif.alphabet.should eq("ACGT") }
  end

  it "round trips probabilities through the writer" do
    motifs = Bio::Motif::MEME.read(motif_fixture("demo.meme"))
    text = Bio::Motif::MEME.to_s(motifs, background: Bio::Motif::Background.new({'A' => 0.3, 'C' => 0.2, 'G' => 0.2, 'T' => 0.3}))
    text.should eq(motif_fixture("demo.meme"))
    Bio::Motif::MEME.read(text).each_with_index do |motif, index|
      motif.counts.flatten.zip(motifs[index].counts.flatten) { |a, b| a.should be_close(b, 1e-6) }
    end
  end

  it "writes counts as probabilities with nsites from the first position" do
    text = Bio::Motif::MEME.to_s([demo_motif], strands: "+")
    text.should contain("strands: +\n")
    text.should contain("MOTIF DEMO0001.1 Demo\nletter-probability matrix: alength= 4 w= 4 nsites= 10 E= 0\n")
    text.should contain(" 0.700000  0.100000  0.100000  0.100000\n")
    text.should_not contain("Background")
  end

  it "writes names without white space and protein alphabets without strands" do
    protein = Bio::Motif::PFM.from_sites(["MK", "ML"], "ACDEFGHIKLMNPQRSTVWY", name: "my motif", id: "P 1")
    text = Bio::Motif::MEME.to_s([protein])
    text.should contain("ALPHABET= ACDEFGHIKLMNPQRSTVWY")
    text.should_not contain("strands")
    text.should contain("MOTIF P_1 my_motif\n")
    Bio::Motif::MEME.read(text).first.alphabet.should eq("ACDEFGHIKLMNPQRSTVWY")
  end

  it "rejects what it cannot write" do
    expect_raises(ArgumentError, /No motifs/) { Bio::Motif::MEME.to_s([] of Bio::Motif::PFM) }
    protein = Bio::Motif::PFM.from_sites(["MK"], "ACDEFGHIKLMNPQRSTVWY")
    expect_raises(ArgumentError, /different alphabets/) { Bio::Motif::MEME.to_s([demo_motif, protein]) }
    expect_raises(ArgumentError, /differ/) { Bio::Motif::MEME.to_s([demo_motif], background: Bio::Motif::Background.uniform("AC")) }
    expect_raises(ArgumentError, /no counts/) { Bio::Motif::MEME.to_s([Bio::Motif::PFM.new([[0.0, 0.0, 0.0, 0.0]])]) }
  end

  it "rejects malformed files" do
    expect_raises(Bio::ParseError, /fewer than/) { Bio::Motif::MEME.read("MOTIF m\nletter-probability matrix: alength= 4 w= 3\n 1 0 0 0\n") }
    expect_raises(Bio::ParseError, /MEME/) { Bio::Motif::MEME.read("MOTIF m\nletter-probability matrix: alength= 4 w= 1\n 1 0 x 0\n") }
    expect_raises(Bio::ParseError, /does not fit/) { Bio::Motif::MEME.read("ALPHABET= ACG\nMOTIF m\nletter-probability matrix: alength= 4 w= 1\n 1 0 0 0\n") }
    expect_raises(Bio::ParseError, /not negative/) { Bio::Motif::MEME.read("ALPHABET= ACGT\nMOTIF m\nletter-probability matrix: alength= 4 w= 1\n -1 0 0 0\n") }
  end
end

describe Bio::Motif::AlignACE do
  it "counts the sites of each motif" do
    motifs = Bio::Motif::AlignACE.read(motif_fixture("demo.alignace"))
    motifs.map(&.name).should eq(["Motif 1", "Motif 2"])
    motifs.map(&.id).should eq(["1", "2"])
    motifs[0].counts.should eq([[3.0, 1.0, 0.0, 0.0], [0.0, 4.0, 0.0, 0.0], [0.0, 0.0, 4.0, 0.0], [3.0, 0.0, 0.0, 1.0]])
    motifs[0].consensus.should eq("ACGA")
    motifs[0].attributes["map_score"].should eq(["8.25"])
    motifs[0].attributes["sites"].size.should eq(4)
    motifs[0].attributes["sites"][2].should eq("ACGA\t3\t-\t7")
    motifs[1].counts.should eq([[0.0, 0.0, 0.0, 2.0], [1.0, 0.0, 0.0, 1.0]])
    Bio::Motif::AlignACE.open(fixture_path("motif", "demo.alignace")).size.should eq(2)
  end

  it "ignores everything outside the motif blocks and reads no motifs from other text" do
    Bio::Motif::AlignACE.read("hello\nACGT 1\n").should be_empty
    Bio::Motif::AlignACE.read("").should be_empty
  end

  it "ends a sites block at the first line that is not a site and reads lowercase and bare sites" do
    motifs = Bio::Motif::AlignACE.read("Motif 3\nacg\nACT\n\nMAP Score: 2\nGGG\n")
    motifs.first.counts.should eq([[2.0, 0.0, 0.0, 0.0], [0.0, 2.0, 0.0, 0.0], [0.0, 0.0, 1.0, 1.0]])
  end

  it "rejects empty motifs, ragged sites, and sites with N" do
    expect_raises(Bio::ParseError, /no sites/) { Bio::Motif::AlignACE.read("Motif 1\nMAP Score: 1\n") }
    expect_raises(Bio::ParseError, /3 long, the first was 4/) { Bio::Motif::AlignACE.read("Motif 1\nACGT\nACG\n") }
    expect_raises(Bio::ParseError, /has an N/) { Bio::Motif::AlignACE.read("Motif 1\nACNT\n") }
  end
end

describe Bio::Motif::ClusterBuster do
  it "reads one row of counts per position" do
    motifs = Bio::Motif::ClusterBuster.read(motif_fixture("demo.clusterbuster"))
    motifs.map(&.name).should eq(["DEMO0001.1 Demo", "DEMO0002.1"])
    motifs[0].counts.should eq(DEMO_COUNTS)
    motifs[1].counts.should eq(DEMO2_COUNTS)
    Bio::Motif::ClusterBuster.open(fixture_path("motif", "demo.clusterbuster")).size.should eq(2)
  end

  it "round trips through the writer" do
    motifs = Bio::Motif::ClusterBuster.read(motif_fixture("demo.clusterbuster"))
    text = Bio::Motif::ClusterBuster.to_s(motifs)
    text.should eq(">DEMO0001.1 Demo\n7 1 1 1\n0 10 0 0\n0 0 9 1\n5 0 0 5\n\n>DEMO0002.1\n3 0 1 0\n0 4 0 0\n\n")
    Bio::Motif::ClusterBuster.read(text).should eq(motifs)
  end

  it "writes fractions and falls back to the id for a name" do
    text = Bio::Motif::ClusterBuster.to_s([Bio::Motif::PFM.new([[0.5, 1.0, 0.0, 0.0]], id: "X1")])
    text.should eq(">X1\n0.5 1 0 0\n\n")
  end

  it "refuses to write a protein motif" do
    expect_raises(ArgumentError, /ACGT/) { Bio::Motif::ClusterBuster.to_s([Bio::Motif::PFM.new([[1.0, 1.0]], "AB")]) }
  end

  it "rejects malformed files" do
    expect_raises(Bio::ParseError, /before any/) { Bio::Motif::ClusterBuster.read("1 2 3 4\n") }
    expect_raises(Bio::ParseError, /3 counts.*line 2/m) { Bio::Motif::ClusterBuster.read(">x\n1 2 3\n") }
    expect_raises(Bio::ParseError, /no rows/) { Bio::Motif::ClusterBuster.read(">x\n>y\n1 2 3 4\n") }
    expect_raises(Bio::ParseError, /"q"/) { Bio::Motif::ClusterBuster.read(">x\n1 2 q 4\n") }
    Bio::Motif::ClusterBuster.read("").should be_empty
  end
end

describe "motif formats together" do
  it "carries one matrix through every text format with the same counts" do
    pfm = demo_motif
    Bio::Motif::JASPAR.read(Bio::Motif::JASPAR.to_s([pfm])).first.should eq(pfm)
    Bio::Motif::TRANSFAC.read(Bio::Motif::TRANSFAC.to_s([pfm])).first.should eq(pfm)
    Bio::Motif::ClusterBuster.read(Bio::Motif::ClusterBuster.to_s([pfm])).first.should eq(pfm)
    meme = Bio::Motif::MEME.read(Bio::Motif::MEME.to_s([pfm])).first
    meme.consensus.should eq(pfm.consensus)
    meme.to_pssm(1.0).scores.flatten.zip(pfm.to_pssm(1.0).scores.flatten) { |a, b| a.should be_close(b, 1e-5) }
  end

  it "reads from an IO" do
    Bio::Motif::JASPAR.read(IO::Memory.new(motif_fixture("demo.jaspar"))).size.should eq(2)
    Bio::Motif::TRANSFAC.read(IO::Memory.new(motif_fixture("demo.transfac"))).size.should eq(2)
  end

  it "rejects invalid UTF-8" do
    expect_raises(Bio::ParseError, /UTF-8/) { Bio::Motif::JASPAR.read(String.new(Bytes[0x3e, 0xff, 0x0a])) }
  end
end
