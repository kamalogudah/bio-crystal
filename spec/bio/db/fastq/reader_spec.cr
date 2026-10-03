require "../../../spec_helper"
require "log/spec"

private def read_all(text : String, encoding : Bio::Fastq::Encoding = :sanger, *, lenient : Bool = false) : Array(Bio::Sequence)
  Bio::Fastq::Reader.new(IO::Memory.new(text), encoding: encoding, lenient: lenient).to_a
end

private def read(text : String, encoding : Bio::Fastq::Encoding = :sanger) : Bio::Sequence
  records = read_all(text, encoding)
  records.size.should eq(1)
  records.first
end

private def parse_error(text : String, encoding : Bio::Fastq::Encoding = :sanger, *, lenient : Bool = false) : Bio::ParseError
  expect_raises(Bio::ParseError) { read_all(text, encoding, lenient: lenient) }
end

private def scores(record : Bio::Sequence) : Array(Int32)
  record.quality_scores.try(&.to_a) || raise "no quality scores"
end

describe Bio::Fastq::Reader do
  describe "records" do
    it "reads the four fields of a record" do
      record = read("@r1 first read\nACGT\n+\nII5#\n")

      record.entry_id.should eq("r1")
      record.definition.should eq("r1 first read")
      record.seq.should eq("ACGT")
      scores(record).should eq([40, 40, 20, 2])
      record.quality_score_type.should eq(Bio::Sequence::QualityScoreType::Phred)
      record.topology.linear?.should be_true
    end

    it "reads several records lazily" do
      reader = Bio::Fastq::Reader.new(IO::Memory.new("@a\nA\n+\nI\n@b\nCC\n+b\n!!\n"), encoding: :sanger)

      reader.next.as(Bio::Sequence).entry_id.should eq("a")
      reader.next.as(Bio::Sequence).entry_id.should eq("b")
      reader.next.should be_a(Iterator::Stop)
      reader.next.should be_a(Iterator::Stop)
    end

    it "joins wrapped sequence and quality lines" do
      record = read("@r\nAC\nGT\nA\n+\nII\nII\n5\n")

      record.seq.should eq("ACGTA")
      scores(record).should eq([40, 40, 40, 40, 20])
    end

    it "counts quality lines instead of recognizing them, so they may start with '@' or '+'" do
      records = read_all("@a\nACGT\n+\n@@\n++\n@b\nAC\n+\n+@\n")

      records.map(&.entry_id).should eq(["a", "b"])
      scores(records[0]).should eq([31, 31, 10, 10])
      scores(records[1]).should eq([10, 31])
    end

    it "reads records without residues" do
      records = read_all("@empty\n\n+\n\n@none\n+\n@last\nA\n+\nI\n")

      records.map(&.seq).should eq(["", "", "A"])
      records.map { |record| scores(record) }.should eq([[] of Int32, [] of Int32, [40]])
    end

    it "accepts a bare '@' and a '+' line that repeats the title" do
      read("@\nA\n+\nI\n").entry_id.should be_nil
      read("@  r1  desc  \nA\n+  r1  desc\nI\n").definition.should eq("r1  desc")
    end

    it "accepts CRLF, blank lines between records, and a last line without a newline" do
      records = read_all("\r\n@a\r\nAC\r\n+\r\nII\r\n\r\n\n@b\nG\n+\n5")

      records.map(&.seq).should eq(["AC", "G"])
      records.map { |record| scores(record) }.should eq([[40, 40], [20]])
    end

    it "keeps residue case, gaps, and ambiguity codes" do
      read("@r\nacgtNRY-.*\n+\nIIIIIIIIII\n").seq.should eq("acgtNRY-.*")
    end

    it "reads empty input as no records" do
      read_all("").should be_empty
      read_all("\n \r\n\t\n").should be_empty
    end

    it "gives the same records at every input chunk size" do
      text = "@a one\nACG\nT\n+a one\nI@\n+5\n\n@b\nGGA\n+\n!~I\n"
      expected = read_all(text)

      {1, 2, 3, 7, 64}.each do |chunk|
        Bio::Fastq::Reader.new(ChunkedIO.new(IO::Memory.new(text), chunk), encoding: :sanger).to_a.should eq(expected)
      end
    end

    it "reads lines longer than its buffer" do
      residues = "ACGT" * 5_000
      text = "@long\n#{residues}\n+\n#{"I" * residues.size}\n@next\nA\n+\nI\n"
      records = Bio::Fastq::Reader.new(IO::Memory.new(text), encoding: :sanger, buffer_size: 4096).to_a

      records.map(&.size).should eq([20_000, 1])
      scores(records[0]).uniq.should eq([40])
    end

    it "returns records that own their data after the reader moves on" do
      reader = Bio::Fastq::Reader.new(IO::Memory.new("@a\nAC\n+\nII\n@b\nGT\n+\n!!\n"), encoding: :sanger)
      first = reader.next.as(Bio::Sequence)
      reader.next

      first.seq.should eq("AC")
      scores(first).should eq([40, 40])
      first.quality_scores.try(&.read_only?).should be_true
    end

    it "opens a file by path" do
      Bio::Fastq::Reader.open(fixture_path("fastq", "misc_dna_original_sanger.fastq"), encoding: :sanger) do |reader|
        reader.first.entry_id.should eq("FAKE0007")
      end
    end
  end

  describe "encodings" do
    it "decodes the same characters differently in each encoding, as told" do
      text = "@r\nACG\n+\n@Ih\n"

      scores(read(text, :sanger)).should eq([31, 40, 71])
      scores(read(text, :solexa)).should eq([0, 9, 40])
      scores(read(text, :illumina13)).should eq([0, 9, 40])
      read(text, :solexa).quality_score_type.should eq(Bio::Sequence::QualityScoreType::Solexa)
      read(text, :illumina13).quality_score_type.should eq(Bio::Sequence::QualityScoreType::Phred)
    end

    it "accepts each encoding's full range" do
      scores(read("@r\nAA\n+\n!~\n", :sanger)).should eq([0, 93])
      scores(read("@r\nAA\n+\n;~\n", :solexa)).should eq([-5, 62])
      scores(read("@r\nAA\n+\n@~\n", :illumina13)).should eq([0, 62])
    end

    it "rejects a character below the encoding's range with its position" do
      error = parse_error("@r1\nACGT\n+\nII?I\n", :illumina13)

      error.message.to_s.should contain("Quality character '?' is outside the Illumina 1.3+ range ('@' to '~')")
      error.line_number.should eq(4)
      error.byte_offset.should eq(13)
      error.entry_id.should eq("r1")

      parse_error("@r\nA\n+\n:\n", :solexa).message.to_s.should contain("Solexa range (';' to '~')")
    end

    it "does not infer an encoding from earlier records" do
      # The first record would also be valid as Solexa; the second is only Sanger.
      expect_raises(Bio::ParseError, /line 8/) { read_all("@a\nA\n+\nh\n@b\nA\n+\n!\n", :solexa) }
      read_all("@a\nA\n+\nh\n@b\nA\n+\n!\n", :sanger).size.should eq(2)
    end
  end

  describe "malformed input" do
    it "rejects content before the first record" do
      error = parse_error("junk\n@r\nA\n+\nI\n")

      error.message.to_s.should contain("Expected '@' at the start of a record, found 'j'")
      error.format.should eq("FASTQ")
      error.line_number.should eq(1)
      error.byte_offset.should eq(0)
      error.entry_id.should be_nil
    end

    it "rejects a record that ends before its '+' line" do
      {"@r1\n", "@r1\nACGT\n", "@r1\nACGT"}.each do |text|
        error = parse_error(text)

        error.message.to_s.should contain("Record ends before its '+' line")
        error.entry_id.should eq("r1")
        error.byte_offset.should eq(text.bytesize)
      end
    end

    it "rejects a record that ends before its quality is complete" do
      error = parse_error("@r1\nACGT\n+\nII")

      error.message.to_s.should contain("Record ends with 2 quality characters for 4 residues")
      error.line_number.should eq(4)
      error.byte_offset.should eq(13)
    end

    it "rejects a quality field longer than the sequence at the line that overruns it" do
      error = parse_error("@a\nA\n+\nI\n@r1\nACGT\n+\nIIIII\n")

      error.message.to_s.should contain("5 quality characters for 4 residues")
      error.line_number.should eq(8)
      error.byte_offset.should eq(20)
      error.entry_id.should eq("r1")
    end

    it "takes a missing quality line as the start of a misplaced quality field" do
      error = parse_error("@r1\nACGT\n+\n@r2\nACGT\n+\nIIII\n")

      error.message.to_s.should contain("quality characters for 4 residues")
      error.entry_id.should eq("r1")
    end

    it "rejects a record that starts before the previous one has its '+' line" do
      error = parse_error("@r1\nACGT\n@r2\nACGT\n+\nIIII\n")

      error.message.to_s.should contain("Expected a '+' line before the next record")
      error.line_number.should eq(3)
      error.entry_id.should eq("r1")
    end

    it "rejects whitespace and other invalid bytes in sequence lines at their offset" do
      {"AC GT" => "byte 0x20", "AC\tGT" => "byte 0x09", "AC1GT" => "'1'"}.each do |residues, shown|
        error = parse_error("@r1\n#{residues}\n+\nIIIII\n")

        error.message.to_s.should contain("Invalid sequence character #{shown}")
        error.line_number.should eq(2)
        error.byte_offset.should eq(6)
      end
    end

    it "locates an invalid byte on a wrapped line" do
      error = parse_error("@r1\nACG\nT!A\n+\nIIIIII\n")

      error.line_number.should eq(3)
      error.byte_offset.should eq(9)

      error = parse_error("@r1\nACGTAC\n+\nIII\nI I\n")
      error.message.to_s.should contain("Invalid quality character byte 0x20")
      error.line_number.should eq(5)
      error.byte_offset.should eq(18)
    end

    it "rejects quality bytes outside '!' to '~'" do
      {0x00, 0x09, 0x0b, 0x1b, 0x1f, 0x20, 0x7f, 0xff}.each do |byte|
        text = String.build { |io| io << "@r\nACG\n+\nI"; io.write_byte(byte.to_u8); io << "I\n" }

        expect_raises(Bio::ParseError, "Invalid quality character") { read_all(text, :sanger) }
      end
    end

    it "rejects a '+' line with a different title" do
      error = parse_error("@r1 desc\nA\n+r2\nI\n")

      error.message.to_s.should contain(%('+' line "r2" does not repeat the title))
      error.line_number.should eq(3)
      error.byte_offset.should eq(11)
      error.entry_id.should eq("r1")
    end

    it "rejects a title that is not valid UTF-8" do
      error = parse_error("@r\xFF1\nA\n+\nI\n")

      error.message.to_s.should contain("Title is not valid UTF-8")
      error.line_number.should eq(1)
    end

    it "reports positions in a larger input" do
      reader = Bio::Fastq::Reader.new(IO::Memory.new("@r\nA\n+\nII\n"), encoding: :sanger,
        line_number: 100_i64, byte_offset: 5_000_i64)
      error = expect_raises(Bio::ParseError) { reader.to_a }

      error.line_number.should eq(103)
      error.byte_offset.should eq(5_007)
    end
  end

  describe "lenient mode" do
    it "skips lines before a record and logs a warning" do
      Log.capture("bio.fastq") do |logs|
        read_all("junk\n@r\nA\n+\nI\n", lenient: true).map(&.seq).should eq(["A"])

        logs.check(:warn, /Expected '@' at the start of a record.*line 1.*skipped the line/)
        logs.entry.exception.should be_a(Bio::ParseError)
      end
    end

    it "ignores a '+' line with a different title" do
      Log.capture("bio.fastq") do |logs|
        read_all("@r1\nA\n+r2\nI\n", lenient: true).first.definition.should eq("r1")
        logs.check(:warn, /does not repeat the title.*ignored it/)
      end
    end

    it "replaces invalid UTF-8 in a title" do
      Log.capture("bio.fastq") do |logs|
        read_all("@r\xFF1\nA\n+\nI\n", lenient: true).first.definition.should eq("r\uFFFD1")
        logs.check(:warn, /not valid UTF-8.*U\+FFFD/)
      end
    end

    it "raises quality characters below the encoding's range to its lowest, warning once per record" do
      Log.capture("bio.fastq") do |logs|
        record = read_all("@r\nACGT\n+\n!h:;\n", :solexa, lenient: true).first

        scores(record).should eq([-5, 40, -5, -5])
        logs.check(:warn, /Quality character '!'.*line 4, byte 10.*raised 2 to ';'/)
        logs.empty
      end
    end

    it "still raises when a record's length or end is unknown" do
      {"@r\nAC GT\n+\nIIIII\n", "@r\nACGT\n+\nIII I\n", "@r\nACGT\n+\nIII\n", "@r\nACGT\n"}.each do |text|
        Log.capture("bio.fastq") do
          parse_error(text, lenient: true)
        end
      end
    end
  end
end
