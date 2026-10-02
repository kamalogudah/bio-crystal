require "compress/gzip"
require "log/spec"
require "../../../spec_helper"

private def gzip(text : String) : Bytes
  io = IO::Memory.new
  Compress::Gzip::Writer.open(io) { |writer| writer << text }
  io.to_slice
end

private def qual(text : String, *, lenient : Bool = false) : Array(Bio::FastaNumericFormat)
  Bio::FlatFile.open(Bio::FastaNumericFormat, IO::Memory.new(text), lenient: lenient, &.to_a)
end

describe Bio::FastaNumericFormat do
  # Behaviors checked by BioRuby's test/unit/bio/db/test_qual.rb, restated
  # with original data. See LICENSES/coverage.md.
  describe "BioRuby QUAL semantics" do
    entry = Bio::FastaNumericFormat.new(">RD0001.b1 \n30 28 22 9 14 35 40 40 38 12  \n7 7 21\n")

    it "takes the header's first word as the entry ID and the header as the definition" do
      entry.should be_a(Bio::DB)
      entry.entry_id.should eq("RD0001.b1")
      entry.definition.should eq("RD0001.b1")
    end

    it "joins the numbers of every data line" do
      entry.data.to_a.should eq([30, 28, 22, 9, 14, 35, 40, 40, 38, 12, 7, 7, 21])
      entry.size.should eq(13)
      entry[0].should eq(30)
      entry[-1].should eq(21)
      entry[13]?.should be_nil
      expect_raises(IndexError) { entry[13] }

      seen = [] of Int32
      entry.each { |score| seen << score }
      seen.should eq(entry.data.to_a)
    end

    it "converts to a record with scores but no residues and no scale" do
      record = entry.to_biosequence

      record.seq.should eq("")
      record.entry_id.should eq("RD0001.b1")
      record.quality_scores.try(&.to_a).should eq(entry.data.to_a)
      record.quality_score_type.should be_nil
      record.quality_scores.try(&.read_only?).should be_true
    end
  end

  describe "format policy" do
    it "accepts negative scores, tabs, CRLF, blank lines, and no final newline" do
      entry = Bio::FastaNumericFormat.new("\n>s1 solexa read\r\n-5\t0 12\r\n\r\n  40\n-2147483648 2147483647")

      entry.definition.should eq("s1 solexa read")
      entry.data.to_a.should eq([-5, 0, 12, 40, Int32::MIN, Int32::MAX])
    end

    it "reads a header with no data, and a bare >, as records without scores" do
      records = qual(">empty\n>\n>last")

      records.map(&.entry_id).should eq(["empty", nil, "last"])
      records.map(&.size).should eq([0, 0, 0])
      records[1].definition.should be_nil
      records[0].to_biosequence.quality_scores.try(&.to_a).should eq([] of Int32)
    end

    it "reads long records wrapped at any width" do
      scores = Array.new(50_000) { |i| (i * 7919) % 94 - 5 }
      [1, 17, 60, 50_000].each do |per_line|
        text = ">long wrapped\n" + scores.each_slice(per_line).join { |line| line.join(' ') + "\n" } + ">next\n1\n"

        records = qual(text)
        records.size.should eq(2)
        records[0].data.to_a.should eq(scores)
        records[1].data.to_a.should eq([1])
      end
    end

    it "rejects tokens that are not Int32 integers, at their position in the input" do
      {
        "3.5"         => "\"3.5\"",
        "x1"          => "\"x1\"",
        "--1"         => "\"--1\"",
        "-"           => "\"-\"",
        "+4"          => "\"+4\"",
        "1-2"         => "\"1-2\"",
        "2147483648"  => "\"2147483648\"",
        "-2147483649" => "\"-2147483649\"",
      }.each do |token, shown|
        error = expect_raises(Bio::ParseError) { qual(">a\n>b x\n10 20\n30 #{token} 40\n") }

        error.message.should eq("Invalid quality score #{shown} (format QUAL, line 4, byte 17, entry b)")
        error.line_number.should eq(4)
        error.byte_offset.should eq(17)
        error.entry_id.should eq("b")
      end
    end

    it "reports errors at their position in the whole input" do
      raw = Bio::FlatFile::RawEntry.new(">q\n1 2\n3 ?\n", line_number: 41_i64, byte_offset: 1000_i64)
      error = expect_raises(Bio::ParseError) { Bio::FastaNumericFormat.from_flat_file(raw) }

      error.message.to_s.should eq("Invalid quality score \"?\" (format QUAL, line 43, byte 1009, entry q)")
    end

    it "rejects text before the first header and text without exactly one record" do
      expect_raises(Bio::ParseError, /Expected ">" at the start of an entry/) { qual("10 20\n>a\n1\n") }
      expect_raises(Bio::ParseError, /Expected '>' at the start of a record, found '1'/) do
        Bio::FastaNumericFormat.new("10\n>a\n1\n")
      end
      expect_raises(Bio::ParseError, /Expected a QUAL record/) { Bio::FastaNumericFormat.new("\n \n") }
      expect_raises(Bio::ParseError, /Expected one QUAL record, found more \(format QUAL, line 1, byte 0, entry a\)/) do
        Bio::FastaNumericFormat.new(">a\n1\n>b\n2\n")
      end
    end

    it "rejects a header that is not valid UTF-8" do
      raw = Bio::FlatFile::RawEntry.new(Bytes[0x3e, 0x61, 0xff, 0x0a, 0x31, 0x0a])

      expect_raises(Bio::ParseError, /Header is not valid UTF-8 \(format QUAL, line 1, byte 0\)/) do
        Bio::FastaNumericFormat.from_flat_file(raw)
      end
    end

    it "skips malformed tokens and lines in lenient mode, logging to bio.qual" do
      Log.capture("bio.qual") do |logs|
        records = qual("junk line\n>a\n10 x 20\n2147483648 30\n", lenient: true)

        records.size.should eq(1)
        records[0].data.to_a.should eq([10, 20, 30])
        logs.check(:warn, /Expected ">" at the start of an entry/)
        logs.check(:warn, /Invalid quality score "x" \(format QUAL, line 3, byte 16, entry a\); skipped it/)
        logs.check(:warn, /Invalid quality score "2147483648"/)
      end
    end

    it "replaces invalid UTF-8 in the header in lenient mode" do
      raw = Bio::FlatFile::RawEntry.new(Bytes[0x3e, 0x61, 0xff, 0x0a, 0x31, 0x0a])

      Log.capture("bio.qual") do |logs|
        Bio::FastaNumericFormat.from_flat_file(raw, lenient: true).definition.should eq("a�")
        logs.check(:warn, /Header is not valid UTF-8/)
      end
    end
  end

  describe "FlatFile integration" do
    text = ">r1 first\n40 40 30\n12\n>r2\n8 9\n"

    it "streams records with their positions" do
      Bio::FlatFile.open(Bio::FastaNumericFormat, IO::Memory.new(text)) do |reader|
        reader.format.should eq("QUAL")
        first = reader.next.as(Bio::FastaNumericFormat)
        first.data.to_a.should eq([40, 40, 30, 12])
        reader.entry_line_number.should eq(1)
        reader.next.as(Bio::FastaNumericFormat).entry_id.should eq("r2")
        reader.entry_start_pos.should eq(22)
        reader.next.should be_a(Iterator::Stop)
      end
    end

    it "is detected and read by FlatFile.auto, also from gzip input" do
      [IO::Memory.new(text), IO::Memory.new(gzip(text)), ChunkedIO.new(IO::Memory.new(gzip(text)), 3)].each do |io|
        Bio::FlatFile.auto(io) do |reader|
          reader.format.should eq("QUAL")
          entries = reader.to_a
          entries.map(&.class).uniq!.should eq([Bio::FastaNumericFormat])
          entries.map(&.entry_id).should eq(["r1", "r2"])
        end
      end
      Bio::FlatFile.detect(IO::Memory.new(text)).should eq("QUAL")
    end

    it "parses each entry into data it owns" do
      entries = Bio::FlatFile.open(Bio::FastaNumericFormat, ChunkedIO.new(IO::Memory.new(text), 2), &.to_a)

      entries.map(&.data.to_a).should eq([[40, 40, 30, 12], [8, 9]])
    end
  end

  describe "identifiers" do
    entry = Bio::FastaNumericFormat.new(">gi|42|gb|AB000003.1| example read\n20 30\n")

    it "parses the header like Bio::FastaFormat" do
      entry.entry_id.should eq("gi|42|gb|AB000003.1|")
      entry.gi.should eq("42")
      entry.acc_version.should eq("AB000003.1")
      entry.accession.should eq("AB000003")
      entry.identifiers.description.should eq("example read")
    end

    it "adds accessions and the GI number to the record" do
      record = entry.to_biosequence

      record.primary_accession.should eq("AB000003")
      record.other_seqids.should eq(Slice[Bio::Sequence::DBLink.new("GI", "42")])
      record.entry_id.should eq("gi|42|gb|AB000003.1|")
    end
  end

  describe "#apply_to" do
    scores = Bio::FastaNumericFormat.new(">r1\n40 40 30 12\n")

    it "gives the scores to the matching FASTA record on the given scale" do
      read = Bio::FastaFormat.new(">r1 first read\nACGT\n").to_biosequence
      paired = scores.apply_to(read, :phred)

      paired.seq.should eq("ACGT")
      paired.definition.should eq("r1 first read")
      paired.quality_scores.try(&.to_a).should eq([40, 40, 30, 12])
      paired.quality_score_type.should eq(Bio::Sequence::QualityScoreType::Phred)
      paired.mask_with_quality_score(20, 'N').seq.should eq("ACGN")
      scores.apply_to(read).quality_score_type.should be_nil
    end

    it "rejects a record with another entry ID or length" do
      expect_raises(ArgumentError, /QUAL record "r1" does not match sequence "r2"/) do
        scores.apply_to(Bio::Sequence.new("ACGT", entry_id: "r2"))
      end
      expect_raises(ArgumentError, /4 quality scores for 3 residues/) do
        scores.apply_to(Bio::Sequence.new("ACG", entry_id: "r1"))
      end
      scores.apply_to(Bio::Sequence.new("ACGT")).quality_scores.try(&.size).should eq(4)
    end
  end

  it "compares by definition and scores" do
    Bio::FastaNumericFormat.new(">a x\n1 2\n").should eq(Bio::FastaNumericFormat.new(">a x\n1\n2"))
    Bio::FastaNumericFormat.new(">a x\n1 2\n").should_not eq(Bio::FastaNumericFormat.new(">a y\n1 2\n"))
    Bio::FastaNumericFormat.new(">a\n1 2\n").should_not eq(Bio::FastaNumericFormat.new(">a\n1 3\n"))
    Bio::FastaNumericFormat.new("a x", [1, 2]).should eq(Bio::FastaNumericFormat.new(">a x\n1 2\n"))
  end

  it "writes itself back as QUAL" do
    Bio::FastaNumericFormat.new(">a x\n1\n  2\n").to_s.should eq(">a x\n1 2\n")
  end
end
