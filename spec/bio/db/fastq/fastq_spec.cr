require "../../../spec_helper"
require "compress/gzip"
require "log/spec"

private def entries(text : String, encoding : Bio::Fastq::Encoding? = nil, *, lenient : Bool = false) : Array(Bio::Fastq)
  if encoding
    Bio::Fastq.open(IO::Memory.new(text), encoding: encoding, lenient: lenient, &.to_a)
  else
    Bio::FlatFile.open(Bio::Fastq, IO::Memory.new(text), lenient: lenient, &.to_a)
  end
end

private def raw_entries(text : String, splitter = Bio::Fastq::Splitter.new, *, lenient : Bool = false) : Array(String)
  input = Bio::FlatFile::Buffer.new(IO::Memory.new(text))
  result = [] of String
  while entry = splitter.next_entry(input, lenient)
    result << entry.to_s
  end
  result
end

describe Bio::Fastq do
  describe "entries" do
    it "keeps the fields and quality characters as read" do
      entry = Bio::Fastq.new("@r1 first read\nAC\nGT\n+r1 first read\nII\n5#\n")

      entry.entry_id.should eq("r1")
      entry.definition.should eq("r1 first read")
      entry.seq.should eq("ACGT")
      entry.size.should eq(4)
      entry.quality_string.should eq("II5#")
      entry.encoding.should be_nil
      entry.to_s.should eq("@r1 first read\nACGT\n+\nII5#\n")
    end

    it "decodes scores only with an encoding, which it never guesses" do
      entry = Bio::Fastq.new("@r1\nACGT\n+\nII5#\n")

      expect_raises(ArgumentError, /no quality encoding/) { entry.to_biosequence }
      expect_raises(ArgumentError, /no quality encoding/) { entry.quality_scores }

      sanger = entry.with_encoding(:sanger)
      sanger.quality_scores.to_a.should eq([40, 40, 20, 2])
      sanger.error_probabilities.should eq([0.0001, 0.0001, 0.01, 10.0 ** -0.2])
      sanger.to_biosequence.should eq(Bio::Sequence.new("ACGT", entry_id: "r1", definition: "r1",
        quality_scores: [40, 40, 20, 2], quality_score_type: :phred))
      entry.encoding.should be_nil
    end

    it "rejects an encoding whose range excludes a character, with the record's position" do
      entry = Bio::Fastq.open(IO::Memory.new("@a\nA\n+\nh\n\n@r2\nACGT\n+\nhh:h\n"), encoding: :sanger, &.to_a.last)
      error = expect_raises(Bio::ParseError) { entry.with_encoding(:illumina13) }

      error.message.to_s.should contain("Quality character ':' at index 2 is outside the Illumina 1.3+ range")
      error.line_number.should eq(6)
      error.byte_offset.should eq(10)
      error.entry_id.should eq("r2")
    end

    it "parses a text holding exactly one record" do
      Bio::Fastq.new("\n@r\nA\n+\nI\n\n", encoding: :sanger).quality_scores.to_a.should eq([40])

      expect_raises(Bio::ParseError, "Expected a FASTQ record") { Bio::Fastq.new("\n\n") }
      expect_raises(Bio::ParseError, "Expected one FASTQ record, found more") { Bio::Fastq.new("@a\nA\n+\nI\n@b\nA\n+\nI\n") }
      expect_raises(Bio::ParseError, /outside the Solexa range/) { Bio::Fastq.new("@a\nA\n+\n!\n", encoding: :solexa) }
    end

    it "builds a record from its fields" do
      Bio::Fastq.new("r1 d", "AC", "I!", encoding: :sanger).quality_scores.to_a.should eq([40, 0])

      expect_raises(ArgumentError, "2 quality characters for 1 residues") { Bio::Fastq.new("r", "A", "II") }
      expect_raises(ArgumentError, "Invalid FASTQ residue byte 0x20") { Bio::Fastq.new("r", "A C", "III") }
      expect_raises(ArgumentError, "Invalid quality character byte 0x20 at index 1") { Bio::Fastq.new("r", "AC", "I ") }
      expect_raises(ArgumentError, "at index 0 for Illumina 1.3+") { Bio::Fastq.new("r", "A", "!", encoding: :illumina13) }
    end

    it "compares definition, residues, quality, and encoding" do
      a = Bio::Fastq.new("@r d\nA\n+\nI\n")

      a.should eq(Bio::Fastq.new("@r d\nA\n+r d\nI\n"))
      a.should_not eq(a.with_encoding(:sanger))
      a.with_encoding(:sanger).should eq(Bio::Fastq.new("@r d\nA\n+\nI\n", encoding: :sanger))
    end
  end

  describe "through Bio::FlatFile" do
    text = "@a one\nACG\nT\n+a one\n@+\nII\n\n@b\nGG\n+\n!~\n"

    it "reads entries with the encoding given to .open" do
      read = entries(text, :sanger)

      read.map(&.entry_id).should eq(["a", "b"])
      read.map(&.encoding).uniq!.should eq([Bio::Fastq::Encoding::Sanger])
      read.first.quality_scores.to_a.should eq([31, 10, 40, 40])
      expect_raises(Bio::ParseError, /'\+' is outside the Illumina 1.3\+ range.*line 5, byte 21, entry a/) do
        entries(text, :illumina13)
      end
    end

    it "reads entries without an encoding, and detects FASTQ" do
      entries(text).map(&.quality_string).should eq(["@+II", "!~"])

      Bio::FlatFile.auto(IO::Memory.new(text)) do |file|
        file.format.should eq("FASTQ")
        entry = file.first.as(Bio::Fastq)
        entry.encoding.should be_nil
        entry.with_encoding(:sanger).to_biosequence.seq.should eq("ACGT")
      end
    end

    it "reports positions in the whole input" do
      error = expect_raises(Bio::ParseError) { entries("@a\nA\n+\nI\n\n@b\nA C\n+\nIII\n") }

      error.message.to_s.should contain("Invalid sequence character byte 0x20")
      error.line_number.should eq(7)
      error.byte_offset.should eq(14)
      error.entry_id.should eq("b")
    end

    it "keeps entry positions and raw text" do
      Bio::FlatFile.open(Bio::Fastq, IO::Memory.new(text)) do |file|
        file.next
        file.entry_raw.should eq("@a one\nACG\nT\n+a one\n@+\nII\n")
        file.entry_line_number.should eq(1)
        file.next
        file.entry_start_pos.should eq(text.index("@b"))
        file.entry_line_number.should eq(8)
      end
    end

    it "reads gzip input and files by path" do
      path = File.tempname("bio-fastq", ".fastq.gz")
      begin
        File.open(path, "wb") { |file| Compress::Gzip::Writer.open(file) { |gzip| gzip << text } }

        Bio::Fastq.open(path, encoding: :sanger) { |file| file.map(&.seq).to_a.should eq(["ACGT", "GG"]) }
        Bio::FlatFile.foreach(path, &.should(be_a(Bio::Fastq)))
      ensure
        File.delete?(path)
      end
    end

    it "writes entries read with an encoding in any FASTQ variant" do
      output = String.build do |io|
        writer = Bio::Fastq::Writer.new(io, encoding: :illumina13)
        entries("@r\nAC\n+\nI!\n", :sanger).each { |entry| writer << entry }
      end

      output.should eq("@r\nAC\n+\nh@\n")
    end
  end

  describe Bio::Fastq::Splitter do
    it "cuts records by structure, not by line prefixes" do
      raw_entries("\n@a\nAC\n+\n@@\n\n@b\nG\n+\n+\n").should eq(["@a\nAC\n+\n@@\n", "@b\nG\n+\n+\n"])
    end

    it "does not check characters, which the parser does" do
      raw_entries("@a\nA C\n+\nI I\n").should eq(["@a\nA C\n+\nI I\n"])
    end

    it "raises on structural errors in both modes" do
      {"@a\nAC\n", "@a\nAC\n+\nI", "@a\nAC\n+\nIII\n", "@a\nAC\n@b\n"}.each do |text|
        expect_raises(Bio::ParseError) { raw_entries(text) }
        expect_raises(Bio::ParseError) { raw_entries(text, lenient: true) }
      end
    end

    it "skips lines before a record when lenient" do
      expect_raises(Bio::ParseError, /line 1, byte 0/) { raw_entries("x\n@a\nA\n+\nI\n") }

      Log.capture("bio.fastq") do |logs|
        raw_entries("x\n@a\nA\n+\nI\n", lenient: true).should eq(["@a\nA\n+\nI\n"])
        logs.check(:warn, /Expected '@'.*skipped the line/)
      end
    end

    it "enforces max_entry_size" do
      splitter = Bio::Fastq::Splitter.new(max_entry_size: 16)

      raw_entries("@a\nACGT\n+\nIIII\n", splitter).size.should eq(1)
      expect_raises(Bio::ParseError, /max_entry_size \(16 bytes\)/) do
        raw_entries("@a\nACGTA\n+\nIIIII\n", Bio::Fastq::Splitter.new(max_entry_size: 16))
      end
      expect_raises(Bio::ParseError, /max_entry_size.*line 5, byte 15/) do
        raw_entries("@a\nACGT\n+\nIIII\n@#{"b" * 20}\n", Bio::Fastq::Splitter.new(max_entry_size: 16))
      end
    end
  end
end
