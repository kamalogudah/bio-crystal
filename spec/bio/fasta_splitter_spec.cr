require "../spec_helper"

private def split(text : String, **options) : {Array(Bio::Fasta::Splitter::Part), Array(String)}
  outputs = [] of IO::Memory
  parts = Bio::Fasta::Splitter.split(IO::Memory.new(text), **options) do |_|
    outputs << IO::Memory.new
    outputs.last
  end
  {parts, outputs.map(&.to_s)}
end

describe Bio::Fasta::Splitter do
  text = ">a first\nACGT\nAC\n>b\nAC\n>c second\nGGGGGG\n>d\nT\n"

  it "splits by record count and keeps definitions" do
    parts, outputs = split(text, records: 2)
    parts.map(&.ids).should eq([["a", "b"], ["c", "d"]])
    parts.map(&.number).should eq([1, 2])
    parts.map(&.bases).should eq([8, 7])
    parts.map(&.records).should eq([2, 2])
    outputs[0].should eq(">a first\nACGTAC\n>b\nAC\n")
    outputs[1].should eq(">c second\nGGGGGG\n>d\nT\n")
  end

  it "splits one record per part" do
    split(text, records: 1)[0].map(&.ids).should eq([["a"], ["b"], ["c"], ["d"]])
  end

  it "puts a short last group in its own part" do
    split(text, records: 3)[0].map(&.ids).should eq([["a", "b", "c"], ["d"]])
  end

  it "splits by bases without splitting a record" do
    parts, _ = split(text, bases: 8)
    parts.map(&.ids).should eq([["a", "b"], ["c", "d"]]) # a+b = 8 fills the part; c+d = 7
    parts.map(&.bases).should eq([8, 7])
    split(text, bases: 7)[0].map(&.ids).should eq([["a"], ["b"], ["c", "d"]]) # 6+2 and 2+6 pass 7; 6+1 does not
    long, _ = split(text, bases: 3)
    long.map(&.ids).should eq([["a"], ["b"], ["c"], ["d"]]) # a (6) and c (6) exceed 3 alone
  end

  it "wraps at the chosen width, or not at all" do
    _, wrapped = split(">x\nACGTACGTAC\n", records: 1, width: 4)
    wrapped.first.should eq(">x\nACGT\nACGT\nAC\n")
    _, single = split(">x\nACGTACGTAC\n", records: 1, width: nil)
    single.first.should eq(">x\nACGTACGTAC\n")
  end

  it "makes no part for empty input and one part for a single record" do
    split("", records: 2)[0].should be_empty
    split(">only\nAC\n", records: 2)[0].map(&.ids).should eq([["only"]])
  end

  it "closes each part's IO when the part is done" do
    ios = [] of IO::Memory
    Bio::Fasta::Splitter.split(IO::Memory.new(text), records: 2) do |_|
      ios << IO::Memory.new
      ios.last
    end
    ios.all?(&.closed?).should be_true
  end

  it "needs exactly one positive limit" do
    expect_raises(ArgumentError, /exactly one/) { split(text) }
    expect_raises(ArgumentError, /exactly one/) { split(text, records: 1, bases: 5) }
    expect_raises(ArgumentError, /exactly one/) { split(text, records: 0) }
    expect_raises(ArgumentError, /exactly one/) { split(text, bases: -1) }
  end

  it "reports malformed FASTA, strictly or leniently" do
    expect_raises(Bio::ParseError) { split("ACGT\n>a\nAC\n", records: 2) }
  end

  it "round-trips through the reader" do
    _, outputs = split(text, records: 2)
    outputs.flat_map { |part| Bio::Fasta::Reader.new(IO::Memory.new(part)).to_a.map(&.entry_id) }.should eq(["a", "b", "c", "d"])
  end

  it "writes numbered files" do
    dir = File.join(Dir.tempdir, "bio-split-#{Random.new.hex(4)}")
    Dir.mkdir(dir)
    begin
      source = File.join(dir, "genes.fasta")
      File.write(source, text)
      paths = Bio::Fasta::Splitter.split_file(source, dir, records: 3)
      paths.map { |p| File.basename(p) }.should eq(["genes.part0001.fasta", "genes.part0002.fasta"])
      File.read(paths[1]).should eq(">d\nT\n")
    ensure
      Dir.glob(File.join(dir, "*")).each { |f| File.delete(f) }
      Dir.delete(dir)
    end
  end

  describe ".windows" do
    record = Bio::Sequence.new("ACGTACGTAC", entry_id: "chr", definition: "demo")

    it "cuts a record into windows named by one-based coordinates" do
      windows = Bio::Fasta::Splitter.windows(record, 4)
      windows.map(&.entry_id).should eq(["chr_1-4", "chr_5-8", "chr_9-10"])
      windows.map(&.seq).should eq(["ACGT", "ACGT", "AC"])
      windows.first.definition.should eq("demo")
    end

    it "overlaps windows" do
      windows = Bio::Fasta::Splitter.windows(record, 4, 2)
      windows.map(&.entry_id).should eq(["chr_1-4", "chr_3-6", "chr_5-8", "chr_7-10"])
      windows.last.seq.should eq("GTAC")
    end

    it "returns a short record as it is, and validates the arguments" do
      Bio::Fasta::Splitter.windows(record, 10).should eq([record])
      Bio::Fasta::Splitter.windows(record, 100).first.entry_id.should eq("chr")
      expect_raises(ArgumentError, /size/) { Bio::Fasta::Splitter.windows(record, 0) }
      expect_raises(ArgumentError, /overlap/) { Bio::Fasta::Splitter.windows(record, 4, 4) }
      expect_raises(ArgumentError, /overlap/) { Bio::Fasta::Splitter.windows(record, 4, -1) }
    end
  end
end
