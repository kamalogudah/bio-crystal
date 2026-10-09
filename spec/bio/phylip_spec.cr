require "../spec_helper"

# Fixtures in spec/fixtures/phylip are invented alignments and the PHYLIP
# 3.697 output for them (see its generate.sh). BioRuby has no PHYLIP tests.

private def phylip_fixture(name : String) : String
  File.read(fixture_path("phylip", name))
end

private NAMES = ["Alpha", "Beta", "Gamma 1", "Gamma 2", "Delta", "Epsilon", "Zeta", "Eta", "Theta"]

describe Bio::Phylip::PhylipFormat do
  it "reads an interleaved alignment with strict names" do
    phylip = Bio::Phylip::PhylipFormat.new(phylip_fixture("dna.interleaved.phy"))
    {phylip.number_of_sequences, phylip.alignment_length, phylip.interleaved?}.should eq({9, 84, true})
    phylip.names.should eq(NAMES)
    phylip.sequences[2].should eq("GCAGATGGGCCTTTGTTTCGGGAAAAGGTGATGCTTTCTAGGTCTTGGATCGCAATATTGCGTGTCTGGGAACC---CCAACGT")
    alignment = phylip.alignment
    {alignment.size, alignment.length, alignment.aligned?}.should eq({9, 84, true})
    alignment["Gamma 1"].seq.should eq(phylip.sequences[2])
  end

  it "reads the same alignment written sequentially" do
    interleaved = Bio::Phylip::PhylipFormat.new(phylip_fixture("dna.interleaved.phy"))
    sequential = Bio::Phylip::PhylipFormat.new(phylip_fixture("dna.sequential.phy"))
    sequential.interleaved?.should be_false
    {sequential.names, sequential.sequences}.should eq({interleaved.names, interleaved.sequences})
  end

  it "reads a protein alignment with gaps" do
    phylip = Bio::Phylip::PhylipFormat.new(phylip_fixture("protein.phy"))
    {phylip.number_of_sequences, phylip.alignment_length}.should eq({6, 46})
    phylip.sequences[0].should eq("LPLVELLWIRPIWWNSLYMFPV-PEEWWAYYPYVIIRYRKRANDWC")
  end

  it "reads what Bio::Alignment's PHYLIP writers write" do
    alignment = Bio::Alignment.new({"human" => "ACGTACGTACGTAC", "mouse" => "ACGTTCGTAC-TAC", "rat" => "ACGT--GTACGTAC"})
    [alignment.output(Bio::Alignment::PhylipFormatter.new(width: 10)), alignment.output(Bio::Alignment::PhylipFormatter.new(interleaved: false, width: 10))].each do |text|
      phylip = Bio::Phylip::PhylipFormat.new(text)
      {phylip.names, phylip.sequences}.should eq({alignment.names, alignment.sequences})
    end
  end

  it "detects sequential rows whose continuation lines are not indented, and follows a forced layout" do
    text = "2 12\nfirst     ACGTAC\nGTACGT\nsecond    TTTTTT\nGGGGGG\n"
    phylip = Bio::Phylip::PhylipFormat.new(text)
    {phylip.interleaved?, phylip.sequences}.should eq({false, ["ACGTACGTACGT", "TTTTTTGGGGGG"]})
    ambiguous = "2 6\na         ACG\nb         TTT\nCCC\nGGG\n"
    Bio::Phylip::PhylipFormat.new(ambiguous).sequences.should eq(["ACGCCC", "TTTGGG"])
    expect_raises(Bio::ParseError) { Bio::Phylip::PhylipFormat.new(ambiguous, interleaved: false) }
  end

  it "reads relaxed names of any length" do
    text = "2 8\nHomo_sapiens_chr1 ACGT ACGT\nMus_musculus      ACGA ACGA\n"
    phylip = Bio::Phylip::PhylipFormat.new(text, names: :relaxed)
    phylip.names.should eq(%w[Homo_sapiens_chr1 Mus_musculus])
    expect_raises(Bio::ParseError) { Bio::Phylip::PhylipFormat.new(text) }
  end

  it "ignores digits and spaces in residues, as PHYLIP does, and keeps . and ?" do
    phylip = Bio::Phylip::PhylipFormat.new("1 10\nseq       1 AC.GT ?NNN-   10\n")
    phylip.sequences.should eq(["AC.GT?NNN-"])
  end

  describe "malformed input" do
    it "raises for a bad header, with the line" do
      ["", "  \n", "9\n", "a b\n", "0 5\n", "3 4 I\n"].each do |text|
        expect_raises(Bio::ParseError) { Bio::Phylip::PhylipFormat.new(text) }
      end
      error = expect_raises(Bio::ParseError, "Expected a header") { Bio::Phylip::PhylipFormat.new("\n x 5\n") }
      {error.format, error.line_number, error.byte_offset}.should eq({"PHYLIP", 2, 1})
    end

    it "raises for rows of the wrong length or too few rows" do
      text = phylip_fixture("dna.sequential.phy")
      expect_raises(Bio::ParseError, "sites") { Bio::Phylip::PhylipFormat.new(text.sub("           ACCT\n", "           ACCTA\n")) }
      expect_raises(Bio::ParseError, "Expected 9 sequences, found 8") { Bio::Phylip::PhylipFormat.new(phylip_fixture("dna.interleaved.phy").lines(chomp: false).first(9).join) }
      expect_raises(Bio::ParseError, "sites") { Bio::Phylip::PhylipFormat.new("2 4\na         ACGT\nb         ACG\n") }
    end

    it "raises for non-ASCII residues" do
      expect_raises(Bio::ParseError, "Invalid residue") { Bio::Phylip::PhylipFormat.new("1 2\na         Aé\n") }
    end

    it "raises for a second data set" do
      expect_raises(Bio::ParseError, "More than one data set") { Bio::Phylip::PhylipFormat.new(phylip_fixture("dna.boot.phy")) }
    end

    it "raises for an overlong line" do
      reader = Bio::Phylip::AlignmentReader.new(phylip_fixture("dna.interleaved.phy"), max_line_size: 20)
      expect_raises(Bio::ParseError, "Line longer than 20 bytes") { reader.first }
    end
  end
end

describe Bio::Phylip::AlignmentReader do
  it "reads each bootstrap replicate in turn" do
    replicates = Bio::Phylip::AlignmentReader.open(fixture_path("phylip", "dna.boot.phy"), &.to_a)
    replicates.size.should eq(2)
    replicates.map(&.names).uniq!.should eq([NAMES])
    replicates.map(&.sequences.first[0, 10]).should eq(["GCCAAAAAGC", "GGCCAGATTG"])
    replicates.all?(&.interleaved?).should be_true
  end
end

describe Bio::Phylip::DistanceMatrix do
  it "reads a square matrix with continuation lines" do
    matrix = Bio::Phylip::DistanceMatrix.new(phylip_fixture("dna.dist"))
    {matrix.otus, matrix.shape, matrix.otu_names}.should eq({9, Bio::Phylip::DistanceMatrix::Shape::Square, NAMES})
    {matrix[0, 1], matrix[0, 8], matrix[8, 7], matrix["Gamma 1", "Theta"]}.should eq({0.088872, 0.600198, 0.181789, 0.389834})
    matrix.matrix.each_with_index { |row, i| row[i].should eq(0.0) }
  end

  it "reads a lower-triangular matrix as the same square matrix" do
    square = Bio::Phylip::DistanceMatrix.new(phylip_fixture("dna.dist"))
    lower = Bio::Phylip::DistanceMatrix.new(phylip_fixture("dna.lower.dist"))
    lower.shape.should eq(Bio::Phylip::DistanceMatrix::Shape::Lower)
    lower.matrix.should eq(square.matrix)
  end

  it "reads an upper-triangular matrix" do
    upper = Bio::Phylip::DistanceMatrix.new("    3\na          0.1 0.2\nb          0.3\nc\n")
    upper.shape.should eq(Bio::Phylip::DistanceMatrix::Shape::Upper)
    upper.matrix.should eq([[0.0, 0.1, 0.2], [0.1, 0.0, 0.3], [0.2, 0.3, 0.0]])
  end

  it "reads protdist's wider columns" do
    matrix = Bio::Phylip::DistanceMatrix.new(phylip_fixture("protein.dist"))
    {matrix.otus, matrix["Alpha", "Epsilon"]}.should eq({6, 1.189342})
  end

  it "writes square and lower-triangular matrices byte for byte as dnadist" do
    square = Bio::Phylip::DistanceMatrix.new(phylip_fixture("dna.dist"))
    square.to_s.should eq(phylip_fixture("dna.dist"))
    square.to_s(:lower).should eq(phylip_fixture("dna.lower.dist"))
    Bio::Phylip::DistanceMatrix.new(phylip_fixture("dna.lower.dist")).to_s(:square).should eq(phylip_fixture("dna.dist"))
  end

  it "generates text from a matrix (BioRuby's generate)" do
    Bio::Phylip::DistanceMatrix.generate([[0.0, 0.5], [0.5, 0.0]]).should eq("    2\nOTU0       0.000000 0.500000\nOTU1       0.500000 0.000000\n")
    expect_raises(ArgumentError, "Expected a 2 x 2 matrix") { Bio::Phylip::DistanceMatrix.generate([[0.0], [0.5, 0.0]]) }
  end

  it "reads relaxed names" do
    matrix = Bio::Phylip::DistanceMatrix.new("2\nlong_taxon_name 0 1.5\nb 1.5 0\n", names: :relaxed)
    {matrix.otu_names, matrix["long_taxon_name", "b"]}.should eq({["long_taxon_name", "b"], 1.5})
  end

  describe "malformed input" do
    it "raises for a bad header, short rows, bad numbers, and missing rows" do
      expect_raises(Bio::ParseError, "Expected a header") { Bio::Phylip::DistanceMatrix.new("x\n") }
      text = phylip_fixture("dna.dist")
      error = expect_raises(Bio::ParseError, "Row has 8 distances, expected 9") { Bio::Phylip::DistanceMatrix.new(text.sub(" 0.389834\n", "\n")) }
      {error.format, error.entry_id}.should eq({"PHYLIP distance", "Gamma 1"})
      expect_raises(Bio::ParseError, "Invalid distance \"0.1x\"") { Bio::Phylip::DistanceMatrix.new(text.sub("0.088872", "0.1x")) }
      expect_raises(Bio::ParseError, "Expected 9 rows, found 8") { Bio::Phylip::DistanceMatrix.new(text.lines(chomp: false)[0, 17].join) }
      expect_raises(Bio::ParseError, "Row has 2 distances for 4 taxa") { Bio::Phylip::DistanceMatrix.new("4\na          0.0 1.0\n") }
    end

    it "raises for a second matrix" do
      expect_raises(Bio::ParseError, "More than one matrix") { Bio::Phylip::DistanceMatrix.new(phylip_fixture("dna.boot.dist")) }
    end
  end
end

describe Bio::Phylip::DistanceMatrixReader do
  it "reads each matrix of a bootstrap run" do
    matrices = Bio::Phylip::DistanceMatrixReader.open(fixture_path("phylip", "dna.boot.dist"), &.to_a)
    matrices.map(&.[](0, 1)).should eq([0.118928, 0.062146])
    matrices.map(&.otu_names).uniq!.should eq([NAMES])
  end
end
