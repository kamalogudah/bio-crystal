require "../spec_helper"

private def detection_error(detector : Bio::FormatDetector, input : String) : Bio::FormatDetectionError
  expect_raises(Bio::FormatDetectionError) { detector.detect(input) }
end

# A PIR-like mock format whose records start with ">X1;" (not a real NBRF type,
# which FASTA detection rejects) and look like FASTA to a prefix check.
private def with_pir(detector : Bio::FormatDetector) : Bio::FormatDetector
  detector.register("PIR") { |head| head.size > 3 && head[0] == '>'.ord && head[3] == ';'.ord }
end

describe Bio::FormatDetector do
  describe ".default" do
    it "knows every format loaded by require" do
      Bio::FormatDetector.default.names.should contain("FASTA")
    end

    it "returns independent detectors" do
      detector = with_pir(Bio::FormatDetector.default)

      detector.names.should contain("PIR")
      Bio::FormatDetector.default.names.should_not contain("PIR")
    end
  end

  describe "FASTA" do
    detector = Bio::FormatDetector.default

    it "detects the BioRuby FASTA fixtures" do
      {"example1.txt", "example2.txt"}.each do |name|
        fixture_io("fasta", name) { |io| detector.detect(io).should eq("FASTA") }
      end
    end

    it "detects headers after leading blank lines, empty records, and gaps" do
      detector.detect(">a\nACGT\n").should eq("FASTA")
      detector.detect("\n \r\n>a desc\n").should eq("FASTA")
      detector.detect(">a\n>b\nAC\n").should eq("FASTA")
      detector.detect(">a\n\n--ACGT*\n").should eq("FASTA")
      detector.detect(">header only, no newline").should eq("FASTA")
    end

    it "does not match numeric quality files, which are QUAL" do
      {">sample\n30 21 16 11 8\n6 3 34\n", ">s\n\n-5 0 12\n"}.each do |text|
        Bio::Fasta.detect?(text.to_slice).should be_false
        detector.candidates(text.to_slice).should eq(["QUAL"])
      end
      Bio::Fasta.detect?(">gaps\n-ACGT\n".to_slice).should be_true
    end
  end

  describe "QUAL" do
    detector = Bio::FormatDetector.default

    it "detects numeric quality records, including negative Solexa scores" do
      detector.detect(">CRA3575282.F\n24 15 23\n").should eq("QUAL")
      detector.detect("\n>a desc\r\n\r\n-5 40\n").should eq("QUAL")
    end

    it "leaves records without scores and non-numeric data to FASTA" do
      {">a\n>b\n10 20\n", ">header only", ">a\nACGT\n", ">a\n-ACGT\n", ">a\n- 5\n"}.each do |text|
        Bio::FastaNumericFormat.detect?(text.to_slice).should be_false
      end
    end

    it "uses at most HEAD_SIZE bytes" do
      blank = " " * Bio::FormatDetector::HEAD_SIZE

      expect_raises(Bio::FormatDetectionError, /empty input/) { detector.detect(blank + ">a\nAC\n") }
    end
  end

  describe "FASTQ" do
    detector = Bio::FormatDetector.default

    it "detects every Cock et al. reference file, valid or not" do
      Dir.glob(File.join(FIXTURES_ROOT, "fastq", "*.fastq")).each do |path|
        File.open(path, "rb") { |io| detector.detect(io).should eq("FASTQ") }
      end
    end

    it "detects records after blank lines, empty records, and titles only" do
      detector.detect("@r1\nACGT\n+\nIIII\n").should eq("FASTQ")
      detector.detect("\r\n\n@r1 desc\r\nAC\r\n+\r\nII\r\n").should eq("FASTQ")
      detector.detect("@empty\n\n+\n\n").should eq("FASTQ")
      detector.detect("@r1\n+\n").should eq("FASTQ")
      detector.detect("@title only, no newline").should eq("FASTQ")
    end

    it "does not match SAM headers or other lines starting with '@'" do
      {"@HD\tVN:1.6\n@SQ\tSN:chr1\n", "@r1\n12 30\n", "@r1\n>x\n"}.each do |text|
        Bio::Fastq.detect?(text.to_slice).should be_false
      end
    end

    it "never names a quality encoding" do
      detector.names.none?(&.starts_with?("FASTQ-")).should be_true
    end
  end

  describe "unknown input" do
    detector = Bio::FormatDetector.default

    it "raises with no candidates for unrecognized text" do
      {"ID   X; SV 1; linear\n", "LOCUS       AB000001\n", "@HD\tVN:1.6\n@SQ\tSN:chr1\n", "ACGT\n"}.each do |text|
        error = detection_error(detector, text)

        error.candidates.should be_empty
        error.ambiguous?.should be_false
      end
    end

    it "reports empty or blank input as empty" do
      {"", "\n\n", " \t\r\n"}.each do |text|
        detection_error(detector, text).message.to_s.should contain("empty input")
      end
    end

    it "reports when no formats are registered" do
      detection_error(Bio::FormatDetector.new, ">a\n").message.to_s.should contain("no formats registered")
    end
  end

  describe "ambiguous input" do
    it "raises with every matching format instead of choosing one" do
      error = detection_error(with_pir(Bio::FormatDetector.default), ">X1;CRAB_ANAPL\nALPHA CRYSTALLIN\nMDITIH*\n")

      error.ambiguous?.should be_true
      error.candidates.should eq(["FASTA", "PIR"])
      error.message.to_s.should contain("candidates: FASTA, PIR")
    end

    it "still detects input only one format matches" do
      with_pir(Bio::FormatDetector.default).detect(">a desc\nACGT\n").should eq("FASTA")
    end

    it "replaces a format registered again under the same name" do
      detector = Bio::FormatDetector.default.register("FASTA") { false }

      detector.names.count("FASTA").should eq(1)
      detection_error(detector, ">a\nAC\n").candidates.should be_empty
    end
  end

  describe "detecting from an IO" do
    it "does not consume the bytes it inspects" do
      io = IO::Memory.new(">a desc\nACGT\n")

      Bio::FormatDetector.default.detect(io).should eq("FASTA")
      Bio::Fasta::Reader.new(io).to_a.should eq([Bio::Sequence.new("ACGT", entry_id: "a", definition: "a desc")])
    end

    it "peeks at a file" do
      File.open(fixture_path("fasta", "example1.txt"), "rb") do |file|
        Bio::FormatDetector.default.detect(file).should eq("FASTA")
        Bio::Fasta::Reader.new(file).size.should eq(5)
      end
    end

    it "rejects an IO that cannot peek" do
      expect_raises(ArgumentError, /peek/) do
        Bio::FormatDetector.default.detect(ChunkedIO.new(IO::Memory.new(">a\n")))
      end
    end
  end
end
