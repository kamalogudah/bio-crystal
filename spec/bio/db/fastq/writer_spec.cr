require "../../../spec_helper"

private def phred(seq : String, scores : Array(Int32), **options) : Bio::Sequence
  Bio::Sequence.new(seq, **options, quality_scores: scores, quality_score_type: :phred)
end

private def write(record : Bio::Sequence | Bio::DB, encoding : Bio::Fastq::Encoding = :sanger, **options) : String
  String.build { |io| Bio::Fastq::Writer.new(io, **options, encoding: encoding) << record }
end

describe Bio::Fastq::Writer do
  it "writes the four lines of a record" do
    write(phred("ACGT", [40, 40, 20, 2], entry_id: "r1", definition: "r1 first read"))
      .should eq("@r1 first read\nACGT\n+\nII5#\n")
  end

  it "writes titles as the FASTA writer writes headers" do
    write(phred("A", [40], entry_id: "r1", definition: "other words")).should eq("@r1 other words\nA\n+\nI\n")
    write(phred("A", [40], definition: "  only a definition ")).should eq("@only a definition\nA\n+\nI\n")
    write(phred("A", [40])).should eq("@\nA\n+\nI\n")
  end

  it "wraps sequence and quality lines at width" do
    record = phred("ACGTA", [40, 31, 10, 30, 0], entry_id: "r")

    write(record, width: 2).should eq("@r\nAC\nGT\nA\n+\nI@\n+?\n!\n")
    write(record, width: 5).should eq("@r\nACGTA\n+\nI@+?!\n")
    write(record, width: 100).should eq("@r\nACGTA\n+\nI@+?!\n")
  end

  it "repeats the title on the '+' line on request" do
    write(phred("A", [40], entry_id: "r", definition: "r desc"), repeat_title: true).should eq("@r desc\nA\n+r desc\nI\n")
  end

  it "writes a record without residues or scores with empty lines" do
    write(Bio::Sequence.new("", entry_id: "empty")).should eq("@empty\n\n+\n\n")
    write(Bio::Sequence.new("", entry_id: "empty", quality_scores: [] of Int32)).should eq("@empty\n\n+\n\n")
  end

  describe "encodings" do
    it "writes Phred scores with each encoding's offset" do
      record = phred("AAA", [0, 30, 62], entry_id: "r")

      write(record, :sanger).should eq("@r\nAAA\n+\n!?_\n")
      write(record, :illumina13).should eq("@r\nAAA\n+\n@^~\n")
    end

    it "converts between Phred and Solexa scales before encoding" do
      phred_record = phred("AAAA", [0, 1, 10, 40], entry_id: "r")
      solexa_record = Bio::Sequence.new("AAAA", entry_id: "r", quality_scores: [-5, 0, 10, 40], quality_score_type: :solexa)

      # Phred 0 and 1 are below Solexa -5; Phred 10 is Solexa 9.54, rounded.
      write(phred_record, :solexa).should eq("@r\nAAAA\n+\n;;Jh\n")
      # Solexa -5 is Phred 1.19, Solexa 0 is Phred 3.01.
      write(solexa_record, :sanger).should eq("@r\nAAAA\n+\n\"$+I\n")
      write(solexa_record, :solexa).should eq("@r\nAAAA\n+\n;@Jh\n")
    end

    it "clamps scores to the encoding's range" do
      record = phred("AAA", [0, 62, 93], entry_id: "r")

      write(record, :sanger).should eq("@r\nAAA\n+\n!_~\n")
      write(record, :illumina13).should eq("@r\nAAA\n+\n@~~\n")
      write(phred("A", [200], entry_id: "r"), :sanger).should eq("@r\nA\n+\n~\n")
      write(Bio::Sequence.new("A", entry_id: "r", quality_scores: [-40], quality_score_type: :solexa), :solexa)
        .should eq("@r\nA\n+\n;\n")
    end
  end

  describe "records it cannot write" do
    it "raises before writing anything" do
      {
        Bio::Sequence.new("ACGT", entry_id: "r")                                                => /no quality scores/,
        Bio::Sequence.new("AC", entry_id: "r", quality_scores: [1, 2])                          => /no quality_score_type/,
        Bio::Sequence.new("", entry_id: "r", quality_scores: [1, 2])                            => /2 quality scores for 0 residues/,
        phred("AC GT", [1, 2, 3, 4, 5], entry_id: "r")                                          => /invalid residue byte 0x20 at index 2/,
        phred("A1", [1, 2], entry_id: "r")                                                      => /invalid residue '1'/,
        phred("A", [1], entry_id: "two words")                                                  => /entry ID/,
        phred("A", [1], entry_id: "r", definition: "r line\nbreak")                             => /line break/,
        Bio::Sequence.new("A", entry_id: "r", quality_scores: [-1], quality_score_type: :phred) => /negative/,
      }.each do |record, message|
        io = IO::Memory.new
        expect_raises(ArgumentError, message) { Bio::Fastq::Writer.new(io, encoding: :sanger) << record }
        io.size.should eq(0)
      end
    end

    it "rejects a width that is not positive" do
      {0, -1}.each do |width|
        expect_raises(ArgumentError, /width/) { Bio::Fastq::Writer.new(IO::Memory.new, encoding: :sanger, width: width) }
        expect_raises(ArgumentError, /width/) { Bio::Fastq::Formatter.new(encoding: :sanger, width: width) }
      end
    end
  end

  it "writes Bio::DB entries through #to_biosequence" do
    entry = Bio::Fastq.new("@r1 d\nAC\n+\nh@\n", encoding: :illumina13)

    write(entry, :sanger).should eq("@r1 d\nAC\n+\nI!\n")
  end

  it "writes a file by path" do
    path = File.tempname("bio-fastq", ".fastq")
    begin
      Bio::Fastq::Writer.open(path, encoding: :sanger) { |writer| writer << phred("A", [40], entry_id: "r") }
      File.read(path).should eq("@r\nA\n+\nI\n")
    ensure
      File.delete?(path)
    end
  end

  describe "output formats" do
    record = phred("ACG", [40, 9, 0], entry_id: "r1")

    it "registers fastq, fastq_sanger, fastq_solexa, and fastq_illumina" do
      record.output(:fastq).should eq("@r1\nACG\n+\nI*!\n")
      record.output(:fastq_sanger).should eq(record.output(:fastq))
      record.output(:fastq_solexa).should eq("@r1\nACG\n+\nhH;\n")
      record.output(:fastq_illumina).should eq("@r1\nACG\n+\nhI@\n")
      record.list_output_formats.should contain("fastq_illumina")
    end

    it "takes width and repeat_title as typed options" do
      formatter = Bio::Fastq::Formatter.new(encoding: :sanger, width: 2, repeat_title: true)

      record.output(formatter).should eq("@r1\nAC\nG\n+r1\nI*\n!\n")
      record.to_fastq(:sanger, width: 2, repeat_title: true).should eq(record.output(formatter))
    end
  end
end
