require "../../../spec_helper"

private def write_all(records : Enumerable(Bio::Sequence), encoding : Bio::Fastq::Encoding, **options) : String
  String.build do |io|
    writer = Bio::Fastq::Writer.new(io, **options, encoding: encoding)
    records.each { |record| writer << record }
  end
end

private def read_all(text : String, encoding : Bio::Fastq::Encoding) : Array(Bio::Sequence)
  Bio::Fastq::Reader.new(IO::Memory.new(text), encoding: encoding).to_a
end

describe "FASTQ parse → write → parse" do
  {
    "longreads_original_sanger"             => Bio::Fastq::Encoding::Sanger,
    "wrapping_original_sanger"              => Bio::Fastq::Encoding::Sanger,
    "misc_rna_original_sanger"              => Bio::Fastq::Encoding::Sanger,
    "solexa_full_range_original_solexa"     => Bio::Fastq::Encoding::Solexa,
    "illumina_full_range_original_illumina" => Bio::Fastq::Encoding::Illumina13,
  }.each do |name, encoding|
    it "preserves the IDs, definitions, residues, and scores of #{name} at any layout" do
      parsed = Bio::Fastq::Reader.open(fixture_path("fastq", "#{name}.fastq"), encoding: encoding, &.to_a)

      {nil, 1, 60, 80}.each do |width|
        {false, true}.each do |repeat_title|
          read_all(write_all(parsed, encoding, width: width, repeat_title: repeat_title), encoding).should eq(parsed)
        end
      end
    end
  end

  it "preserves records through a variant with the same scale" do
    parsed = Bio::Fastq::Reader.open(fixture_path("fastq", "illumina_full_range_original_illumina.fastq"),
      encoding: :illumina13, &.to_a)

    read_all(write_all(parsed, :sanger), :sanger).should eq(parsed)
  end

  it "preserves boundary records" do
    text = "@\nA\n+\n!\n@empty\n\n+\n\n@  pad  \r\nAC\r\nGT\r\n+\r\nI@\r\n+~\r\n@gap a-b\n--..\n+gap a-b\n####\n@last\nN\n+\n5"
    parsed = read_all(text, :sanger)

    write_all(parsed, :sanger).should eq("@\nA\n+\n!\n@empty\n\n+\n\n@pad\nACGT\n+\nI@+~\n@gap a-b\n--..\n+\n####\n@last\nN\n+\n5\n")
    read_all(write_all(parsed, :sanger), :sanger).should eq(parsed)
  end

  it "normalizes every layout of a record to the same record" do
    layouts = [
      "@id some text\nACGTACGT\n+\nIIII5555\n",
      "\n@id some text  \r\nACG\r\nTAC\r\nGT\r\n+id some text\r\nIIII\r\n5555",
      "@id some text\nACGTACGT\n+  id some text \nI\nI\nII5\n5\n55\n",
    ]

    records = layouts.map { |text| read_all(text, :sanger) }
    records.uniq.should eq([[Bio::Sequence.new("ACGTACGT", entry_id: "id", definition: "id some text",
      quality_scores: [40, 40, 40, 40, 20, 20, 20, 20], quality_score_type: :phred)]])
    layouts.map { |text| write_all(read_all(text, :sanger), :sanger) }.uniq!.should eq(
      ["@id some text\nACGTACGT\n+\nIIII5555\n"])
  end

  it "is byte-stable once normalized" do
    normalized = Bio::Fastq::Reader.open(fixture_path("fastq", "longreads_original_sanger.fastq"), encoding: :sanger) do |reader|
      write_all(reader, :sanger, width: 60)
    end

    write_all(read_all(normalized, :sanger), :sanger, width: 60).should eq(normalized)
  end

  it "keeps scores across a Bio::FlatFile entry, Bio::Sequence, and back" do
    text = "@r1 d\nACGT\n+\nh@;J\n"
    entry = Bio::Fastq.new(text, encoding: :solexa)
    record = entry.to_biosequence

    record.quality_scores.try(&.to_a).should eq([40, 0, -5, 10])
    record.output(:fastq_solexa).should eq(text)
    Bio::Fastq.new(record.output(:fastq_solexa), encoding: :solexa).should eq(entry)
  end
end

describe "FASTQ read, transform, write workflow" do
  it "streams reads from any IO through a filter and parses the result" do
    input = IO::Memory.new("@r1\nACGTAC\n+\nIIII##\n@r2\nAC\n+\n##\n@r3\nTTGCA\n+\n5555I\n")
    output = IO::Memory.new
    writer = Bio::Fastq::Writer.new(output, encoding: :illumina13)

    Bio::Fastq::Reader.new(input, encoding: :sanger)
      .select { |read| (read.quality_scores.try(&.sum) || 0) // read.size >= 20 }
      .each { |read| writer << read.mask_with_quality_score(10, 'N') }

    output.to_s.should eq("@r1\nACGTNN\n+\nhhhhBB\n@r3\nTTGCA\n+\nTTTTh\n")
  end
end

describe "FASTQ streaming memory" do
  it "stays bounded while reading and writing a large multi-record stream" do
    records = 16_500_i64
    length = 2_000
    source = SyntheticFastqIO.new(records: records, length: length)
    sink = File.open(File::NULL, "w")
    writer = Bio::Fastq::Writer.new(sink, encoding: :sanger, width: 60)

    GC.collect
    baseline = GC.stats.heap_size
    count = 0_i64
    residues = 0_i64
    peak_growth = 0_u64

    Bio::Fastq::Reader.new(source, encoding: :sanger).each do |record|
      count += 1
      residues += record.size
      if count == 1 || count == records
        record.quality_scores.try(&.to_a).should eq(SyntheticFastqIO.quality(count - 1, length).bytes.map(&.to_i32.-(33)))
      end
      writer << record
      if count % 1_000 == 0
        GC.collect
        peak_growth = Math.max(peak_growth, GC.stats.heap_size.to_i64 - baseline.to_i64).to_u64
      end
    end
    sink.close

    count.should eq(records)
    residues.should eq(records * length)
    source.bytes_produced.should be > 64 * 1024 * 1024
    # Each record keeps 4 bytes per score as well as its residues, so the
    # stream holds over 64 MiB of input and over 150 MiB of parsed records.
    # The reader keeps only the current one.
    peak_growth.should be < 8 * 1024 * 1024
  end

  it "stays bounded through Bio::FlatFile" do
    source = SyntheticFastqIO.new(records: 6_000_i64, length: 2_000)

    GC.collect
    baseline = GC.stats.heap_size
    peak_growth = 0_u64
    count = 0
    Bio::Fastq.open(source, encoding: :sanger) do |file|
      file.each do |entry|
        count += 1
        entry.to_biosequence
        if count % 1_000 == 0
          GC.collect
          peak_growth = Math.max(peak_growth, GC.stats.heap_size.to_i64 - baseline.to_i64).to_u64
        end
      end
    end

    count.should eq(6_000)
    source.bytes_produced.should be > 20 * 1024 * 1024
    peak_growth.should be < 8 * 1024 * 1024
  end
end
