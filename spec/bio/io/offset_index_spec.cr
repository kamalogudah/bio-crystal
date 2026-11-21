require "../../spec_helper"

# Records are invented; no upstream fixture is used.

private def fasta(count : Int32) : String
  String.build do |io|
    count.times { |i| io << ">read_" << i << " sample " << i << "\n" << "ACGT" * (10 + i % 7) << "\n" }
  end
end

private def with_tempdir(& : String ->) : Nil
  dir = File.tempname("bio-offset-index")
  Dir.mkdir(dir)
  begin
    yield dir
  ensure
    FileUtils.rm_rf(dir)
  end
end

private def bgzf_file(dir : String, name : String, content : String) : String
  path = File.join(dir, name)
  Bio::BGZF::Writer.open(path) { |writer| writer << content }
  path
end

describe Bio::OffsetIndex do
  it "indexes a plain file and fetches by ID" do
    with_tempdir do |dir|
      path = File.join(dir, "a.fa")
      File.write(path, fasta(50))
      index = Bio::OffsetIndex.build(path, Bio::FastaFormat)
      index.size.should eq(50)
      index.bgzf?.should be_false
      index.keys.first(2).should eq(%w[read_0 read_1])
      index["read_33"].as(Bio::FastaFormat).seq.should eq("ACGT" * (10 + 33 % 7))
      index.locate("read_1").not_nil!.offset.should eq(fasta(1).bytesize)
      index.raw?("read_2").should eq(">read_2 sample 2\n#{"ACGT" * 12}\n")
      index["read_999"]?.should be_nil
      expect_raises(KeyError) { index["read_999"] }
      index.includes?("read_5").should be_true
    end
  end

  it "detects the format when none is given" do
    with_tempdir do |dir|
      path = File.join(dir, "a.fa")
      File.write(path, fasta(3))
      Bio::OffsetIndex.build(path).size.should eq(3)
    end
  end

  it "indexes a BGZF file with virtual offsets and fetches in any order" do
    with_tempdir do |dir|
      content = fasta(6_000)
      path = bgzf_file(dir, "a.fa.gz", content)
      index = Bio::OffsetIndex.build(path, Bio::FastaFormat)
      index.bgzf?.should be_true
      index.size.should eq(6_000)
      (0...6_000).to_a.shuffle(Random.new(3)).first(150).each do |i|
        index["read_#{i}"].as(Bio::FastaFormat).seq.should eq("ACGT" * (10 + i % 7))
      end
      offsets = [] of Bio::BGZF::VirtualOffset
      index.each_location { |entry| offsets << Bio::BGZF::VirtualOffset.from_u64(entry.offset) }
      offsets.map(&.block_offset).uniq!.size.should be > 3
      offsets.should eq(offsets.sort)
    end
  end

  it "indexes BGZF with entries spanning block boundaries and detects the format" do
    with_tempdir do |dir|
      long = String.build { |io| 5.times { |i| io << ">big_" << i << "\n"; io << ("ACGTTGCA" * 20_000) << "\n" } }
      path = bgzf_file(dir, "big.fa.gz", long)
      index = Bio::OffsetIndex.build(path)
      index.size.should eq(5)
      index["big_3"].as(Bio::FastaFormat).seq.size.should eq(160_000)
    end
  end

  it "refuses plain gzip, pipes, and missing files" do
    with_tempdir do |dir|
      path = File.join(dir, "a.fa.gz")
      File.open(path, "wb") { |file| Compress::Gzip::Writer.open(file) { |gzip| gzip << fasta(2) } }
      expect_raises(Bio::FlatFileIndex::UnseekableSourceError, /bgzip/) { Bio::OffsetIndex.build(path, Bio::FastaFormat) }
      expect_raises(Bio::FlatFileIndex::Error, /No such/) { Bio::OffsetIndex.build(File.join(dir, "none")) }
      expect_raises(Bio::FlatFileIndex::UnseekableSourceError) { Bio::OffsetIndex.build(dir) }
    end
  end

  describe "duplicates" do
    it "raises by default and can keep the first or all" do
      with_tempdir do |dir|
        path = File.join(dir, "d.fa")
        File.write(path, ">x\nAAAA\n>y\nCC\n>x\nGGGG\n")
        expect_raises(Bio::FlatFileIndex::DuplicateKeyError) { Bio::OffsetIndex.build(path, Bio::FastaFormat) }
        first = Bio::OffsetIndex.build(path, Bio::FastaFormat, duplicates: Bio::FlatFileIndex::Duplicates::First)
        first.size.should eq(2)
        first["x"].as(Bio::FastaFormat).seq.should eq("AAAA")
        all = Bio::OffsetIndex.build(path, Bio::FastaFormat, duplicates: Bio::FlatFileIndex::Duplicates::All)
        all.fetch_all("x").map(&.as(Bio::FastaFormat).seq).should eq(%w[AAAA GGGG])
      end
    end
  end

  describe "stale sources" do
    it "raises when the file grows, shrinks, is replaced, or is removed" do
      with_tempdir do |dir|
        path = File.join(dir, "a.fa")
        File.write(path, fasta(5))
        index = Bio::OffsetIndex.build(path, Bio::FastaFormat)
        index.stale?.should be_false
        File.open(path, "a") { |file| file << ">late\nAC\n" }
        index.stale?.should be_true
        expect_raises(Bio::FlatFileIndex::StaleSourceError) { index["read_1"] }
        File.write(path, fasta(5)[0, 20])
        expect_raises(Bio::FlatFileIndex::StaleSourceError) { index["read_1"] }
        File.delete(path)
        index.stale?.should be_true
        expect_raises(Bio::FlatFileIndex::StaleSourceError) { index["read_1"] }
      end
    end

    it "raises when same-size contents moved an entry" do
      with_tempdir do |dir|
        path = File.join(dir, "a.fa")
        File.write(path, ">aa\nACGT\n>bb\nTTTT\n")
        index = Bio::OffsetIndex.build(path, Bio::FastaFormat)
        File.write(path, ">bb\nACGT\n>aa\nTTTT\n") # same size; mtime may match on coarse clocks
        # Force the mtime check to pass by restoring the indexed time.
        File.touch(path, Time.unix_ms((index.source_mtime.to_f * 1000).to_i64))
        expect_raises(Bio::FlatFileIndex::StaleSourceError) { index["aa"] }
      end
    end

    it "raises for a BGZF source rewritten after indexing" do
      with_tempdir do |dir|
        path = bgzf_file(dir, "a.fa.gz", fasta(100))
        index = Bio::OffsetIndex.build(path, Bio::FastaFormat)
        bgzf_file(dir, "a.fa.gz", fasta(10))
        expect_raises(Bio::FlatFileIndex::StaleSourceError) { index["read_50"] }
      end
    end
  end

  it "rejects entries without a usable ID" do
    with_tempdir do |dir|
      path = File.join(dir, "n.fa")
      File.write(path, ">\nACGT\n")
      expect_raises(Bio::FlatFileIndex::Error, /no usable/) { Bio::OffsetIndex.build(path, Bio::FastaFormat) }
    end
  end

  it "accepts a custom Store" do
    store = Bio::OffsetIndex::MemoryStore.new
    with_tempdir do |dir|
      path = File.join(dir, "a.fa")
      File.write(path, fasta(4))
      Bio::OffsetIndex.build(path, Bio::FastaFormat, store: store)
      store.size.should eq(4)
    end
  end

  it "handles an empty file" do
    with_tempdir do |dir|
      path = File.join(dir, "e.fa")
      File.write(path, "")
      Bio::OffsetIndex.build(path, Bio::FastaFormat).size.should eq(0)
      bgz = bgzf_file(dir, "e.fa.gz", "")
      Bio::OffsetIndex.build(bgz, Bio::FastaFormat).size.should eq(0)
    end
  end
end
