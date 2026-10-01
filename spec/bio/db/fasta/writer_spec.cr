require "../../../spec_helper"

private def format(record : Bio::Sequence, width : Int32? = Bio::Fasta::Writer::DEFAULT_WIDTH) : String
  String.build { |io| Bio::Fasta::Writer.new(io, width).write(record) }
end

describe Bio::Fasta::Writer do
  it "wraps sequence lines at 70 residues by default" do
    text = format(Bio::Sequence.new("A" * 150, entry_id: "a", definition: "a long"))

    text.should eq(">a long\n#{"A" * 70}\n#{"A" * 70}\n#{"A" * 10}\n")
  end

  it "wraps at a custom width" do
    format(Bio::Sequence.new("ACGTACGT", entry_id: "s"), width: 3).should eq(">s\nACG\nTAC\nGT\n")
    format(Bio::Sequence.new("ACGTAC", entry_id: "s"), width: 3).should eq(">s\nACG\nTAC\n")
  end

  it "writes each sequence on one line when width is nil" do
    format(Bio::Sequence.new("A" * 200, entry_id: "s"), width: nil).should eq(">s\n#{"A" * 200}\n")
  end

  it "writes only the header for an empty sequence" do
    format(Bio::Sequence.new("", entry_id: "e")).should eq(">e\n")
    format(Bio::Sequence.new(""), width: nil).should eq(">\n")
  end

  it "chains writes with <<" do
    io = IO::Memory.new
    Bio::Fasta::Writer.new(io) << Bio::Sequence.new("A", entry_id: "1") << Bio::Sequence.new("C", entry_id: "2")

    io.to_s.should eq(">1\nA\n>2\nC\n")
  end

  it "formats a single record with Sequence#to_fasta" do
    Bio::Sequence.new("ACGTA", entry_id: "s").to_fasta(2).should eq(">s\nAC\nGT\nA\n")
  end

  it "preserves entry ID, definition, and residues but not topology" do
    circular = Bio::Sequence.new("ACGT", entry_id: "p", definition: "p plasmid", topology: Bio::Topology::Circular)

    format(circular).should eq(format(circular.copy_with(topology: Bio::Topology::Linear)))
    format(circular).should eq(">p plasmid\nACGT\n")
  end

  describe "headers" do
    it "writes the definition when it starts with the entry ID" do
      format(Bio::Sequence.new("A", entry_id: "id", definition: "id some text")).should start_with(">id some text\n")
    end

    it "prefixes the entry ID when the definition does not start with it" do
      format(Bio::Sequence.new("A", entry_id: "id", definition: "some text")).should start_with(">id some text\n")
      format(Bio::Sequence.new("A", entry_id: "id", definition: "id2 text")).should start_with(">id id2 text\n")
    end

    it "writes whichever of entry ID and definition is present" do
      format(Bio::Sequence.new("A", entry_id: "only")).should start_with(">only\n")
      format(Bio::Sequence.new("A", definition: "free text")).should start_with(">free text\n")
    end

    it "drops whitespace around the definition" do
      format(Bio::Sequence.new("A", entry_id: "id", definition: "  id text \t")).should start_with(">id text\n")
      format(Bio::Sequence.new("A", entry_id: "id", definition: "   ")).should start_with(">id\n")
    end
  end

  describe "invalid records" do
    it "rejects residues the reader would not accept, before writing" do
      io = IO::Memory.new
      writer = Bio::Fasta::Writer.new(io)

      expect_raises(ArgumentError, /invalid residue byte 0x20 at index 2/) { writer << Bio::Sequence.new("AC GT", entry_id: "s") }
      expect_raises(ArgumentError, /'>'/) { writer << Bio::Sequence.new("AC>GT") }
      expect_raises(ArgumentError, /byte 0x0A/) { writer << Bio::Sequence.new("AC\nGT") }
      expect_raises(ArgumentError, /'1'/) { writer << Bio::Sequence.new("AC1") }
      io.size.should eq(0)
    end

    it "rejects entry IDs that would not read back unchanged" do
      expect_raises(ArgumentError, /entry ID/) { format(Bio::Sequence.new("A", entry_id: "two words")) }
      expect_raises(ArgumentError, /entry ID/) { format(Bio::Sequence.new("A", entry_id: "")) }
    end

    it "rejects line breaks in the definition" do
      expect_raises(ArgumentError, /line break/) { format(Bio::Sequence.new("A", entry_id: "a", definition: "a\nb")) }
      expect_raises(ArgumentError, /line break/) { format(Bio::Sequence.new("A", entry_id: "a", definition: "a\rb")) }
    end

    it "rejects a non-positive width" do
      expect_raises(ArgumentError, /width/) { Bio::Fasta::Writer.new(IO::Memory.new, 0) }
    end
  end

  it "creates a file by path" do
    path = File.tempname("bio-fasta", ".fa")
    begin
      Bio::Fasta::Writer.open(path, width: 2) { |writer| writer << Bio::Sequence.new("ACG", entry_id: "f") }

      File.read(path).should eq(">f\nAC\nG\n")
    ensure
      File.delete?(path)
    end
  end
end
