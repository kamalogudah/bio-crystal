require "../../../spec_helper"

private def write_all(records : Enumerable(Bio::Sequence), width : Int32? = Bio::Fasta::Writer::DEFAULT_WIDTH) : String
  String.build do |io|
    writer = Bio::Fasta::Writer.new(io, width)
    records.each { |record| writer << record }
  end
end

private def read_all(text : String) : Array(Bio::Sequence)
  Bio::Fasta::Reader.new(IO::Memory.new(text)).to_a
end

describe "FASTA parse → write → parse" do
  {"example1.txt", "example2.txt"}.each do |name|
    it "preserves entry IDs, definitions, and residues of #{name} at any width" do
      parsed = fixture_io("fasta", name) { |io| Bio::Fasta::Reader.new(io).to_a }

      {nil, 1, 60, 70, 80}.each do |width|
        read_all(write_all(parsed, width)).should eq(parsed)
      end
    end
  end

  it "preserves boundary records" do
    parsed = read_all(">\n>empty\n>  pad  \r\nAC GT\r\n>tab\tdef\n\nMK*\n>gap a-b\n--..\n>last")

    write_all(parsed).should eq(">\n>empty\n>pad\nACGT\n>tab\tdef\nMK*\n>gap a-b\n--..\n>last\n")
    read_all(write_all(parsed)).should eq(parsed)
  end

  it "normalizes every layout of a record to the same record" do
    layouts = [
      ">id some text\nACGTACGT\n",
      "\n>id some text  \r\nACG\r\nTAC\r\n\r\nGT",
      ">  id some text\nA C G T\n\tACGT \n\n",
    ]

    records = layouts.map { |text| read_all(text) }
    records.uniq.should eq([[Bio::Sequence.new("ACGTACGT", entry_id: "id", definition: "id some text")]])
    layouts.map { |text| write_all(read_all(text)) }.uniq!.should eq([">id some text\nACGTACGT\n"])
  end

  it "is byte-stable once normalized" do
    normalized = fixture_io("fasta", "example1.txt") { |io| write_all(Bio::Fasta::Reader.new(io)) }

    write_all(read_all(normalized)).should eq(normalized)
  end
end

describe "FASTA read, transform, write workflow" do
  it "streams records from any IO through a transformation and parses the result" do
    input = IO::Memory.new(">r1 first read\nacgtac\ngtac\n>r2 short\nac\n>r3 third\nttgca\n")
    output = IO::Memory.new
    writer = Bio::Fasta::Writer.new(output, width: 4)

    Bio::Fasta::Reader.new(input)
      .reject { |record| record.size < 3 }
      .each { |record| writer << record.upcase.reverse }

    output.to_s.should eq(">r1 first read\nCATG\nCATG\nCA\n>r3 third\nACGT\nT\n")
    output.rewind
    Bio::Fasta::Reader.new(output).to_a.should eq([
      Bio::Sequence.new("CATGCATGCA", entry_id: "r1", definition: "r1 first read"),
      Bio::Sequence.new("ACGTT", entry_id: "r3", definition: "r3 third"),
    ])
  end
end

describe "FASTA streaming memory" do
  it "stays bounded while reading and writing a large multi-record stream" do
    records = 17_000_i64
    length = 4_000
    source = SyntheticFastaIO.new(records: records, length: length)
    sink = File.open(File::NULL, "w")
    writer = Bio::Fasta::Writer.new(sink)

    GC.collect
    baseline = GC.stats.heap_size
    count = 0_i64
    residues = 0_i64
    peak_growth = 0_u64

    Bio::Fasta::Reader.new(source).each do |record|
      count += 1
      residues += record.size
      writer << record.upcase
      if count % 1_000 == 0
        GC.collect
        peak_growth = Math.max(peak_growth, GC.stats.heap_size.to_i64 - baseline.to_i64).to_u64
      end
    end
    sink.close

    count.should eq(records)
    residues.should eq(records * length)
    source.bytes_produced.should be > 64 * 1024 * 1024
    # The whole stream is over 64 MiB; retaining parsed records would grow the
    # heap by about that much. The reader only keeps the current record.
    peak_growth.should be < 8 * 1024 * 1024
  end
end
