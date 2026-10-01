require "compress/gzip"
require "log/spec"
require "../../../spec_helper"

private def parse(text : String, buffer_size = Bio::Fasta::Reader::BUFFER_SIZE) : Array(Bio::Sequence)
  Bio::Fasta::Reader.new(IO::Memory.new(text), buffer_size).to_a
end

private def parse_error(text : String) : Bio::ParseError
  expect_raises(Bio::ParseError) { parse(text) }
end

private def parse_lenient(text : String, buffer_size = Bio::Fasta::Reader::BUFFER_SIZE) : Array(Bio::Sequence)
  Bio::Fasta::Reader.new(IO::Memory.new(text), buffer_size, lenient: true).to_a
end

# Read-only `IO` that overwrites the bytes it handed out in its previous `read`
# before serving the next one, to prove that parsed records never alias the
# reader's input buffer.
private class ScribblingIO < IO
  @previous : Bytes? = nil

  def initialize(@source : IO, @chunk_size : Int32)
  end

  def read(slice : Bytes) : Int32
    @previous.try &.fill('#'.ord.to_u8)
    count = @source.read(slice[0, Math.min(slice.size, @chunk_size)])
    @previous = slice[0, count]
    count
  end

  def write(slice : Bytes) : NoReturn
    raise IO::Error.new("ScribblingIO is read-only")
  end
end

describe Bio::Fasta::Reader do
  describe "with the BioRuby fixtures" do
    it "reads every record of a wrapped multi-record file" do
      records = fixture_io("fasta", "example1.txt") { |io| Bio::Fasta::Reader.new(io).to_a }

      records.map(&.entry_id).should eq(["At1g02580", "At1g65300:", "At1g65300:", "At1g65300:", "At1g02580"])
      records.map(&.definition).should eq([
        "At1g02580 mRNA (2291 bp) UTR's and CDS",
        "At1g65300: mRNA 837bp",
        "At1g65300: mRNA 837bp (shortened at end)",
        "At1g65300: mRNA 837bp (shortened from start)",
        "At1g02580 - shortened for test - inserted cutpoint",
      ])
      records.map(&.size).should eq([2291, 837, 624, 352, 380])
    end

    it "joins wrapped lines and drops spaces inside sequence lines" do
      first = fixture_io("fasta", "example1.txt") { |io| Bio::Fasta::Reader.new(io).first }

      first.seq.should start_with("aggcgagtggttaatggagaaggaaaaccatgagg")
      first.seq.should contain("gatccagatctttgtcgg")
      first.seq.should end_with("tttcaatttaaaaacaatgtttatgttgtt")
      first.seq.each_char.all?(&.ascii_letter?).should be_true
    end

    it "preserves residue case" do
      record = fixture_io("fasta", "example2.txt") { |io| Bio::Fasta::Reader.new(io).first }

      record.entry_id.should eq("At1g11545.1")
      record.definition.to_s.should start_with("At1g11545.1 68414.m01326 xyloglucan")
      record.size.should eq(1131)
      record.seq.should start_with("actcacggaacaagtg")
      record.seq.should contain("caaccaATGGAGACGG")
      record.seq.should end_with("tttagtcggctat")
    end

    it "yields identical records regardless of how the input is chunked" do
      expected = fixture_io("fasta", "example1.txt") { |io| Bio::Fasta::Reader.new(io).to_a }

      {1, 2, 7, 61, 4096}.each do |chunk_size|
        fixture_io("fasta", "example1.txt") do |io|
          Bio::Fasta::Reader.new(ChunkedIO.new(io, chunk_size)).to_a.should eq(expected)
        end
      end
      {1, 3, 77}.each do |buffer_size|
        fixture_io("fasta", "example1.txt") do |io|
          Bio::Fasta::Reader.new(io, buffer_size).to_a.should eq(expected)
        end
      end
    end
  end

  describe "record boundaries and layout" do
    it "reads nothing from empty or blank input" do
      parse("").should be_empty
      parse("\n\n  \t\r\n").should be_empty
    end

    it "reads a header without sequence lines as an empty sequence" do
      parse(">empty\n>next\nAC\n>last").should eq([
        Bio::Sequence.new("", entry_id: "empty", definition: "empty"),
        Bio::Sequence.new("AC", entry_id: "next", definition: "next"),
        Bio::Sequence.new("", entry_id: "last", definition: "last"),
      ])
    end

    it "reads a bare '>' as a record without ID or definition" do
      parse(">\nACGT\n").should eq([Bio::Sequence.new("ACGT")])
      parse(">   \n").should eq([Bio::Sequence.new("")])
    end

    it "accepts a final line without a newline" do
      parse(">a\nAC\nGT").should eq([Bio::Sequence.new("ACGT", entry_id: "a", definition: "a")])
      parse(">a desc").should eq([Bio::Sequence.new("", entry_id: "a", definition: "a desc")])
    end

    it "accepts CRLF line endings" do
      parse(">a desc\r\nAC\r\nGT\r\n>b\r\nTT\r\n").should eq([
        Bio::Sequence.new("ACGT", entry_id: "a", definition: "a desc"),
        Bio::Sequence.new("TT", entry_id: "b", definition: "b"),
      ])
    end

    it "ignores blank lines before, between, and inside records" do
      parse("\n\n>a\nAC\n\n  \nGT\n\n\n>b\n\nTT\n\n").map(&.seq).should eq(["ACGT", "TT"])
    end

    it "accepts gap and stop symbols" do
      parse(">p\nMK-L.Q*\n").first.seq.should eq("MK-L.Q*")
    end

    it "reads a single line longer than the buffer" do
      residues = "ACGT" * 50_000
      parse(">long\n#{residues}\n", buffer_size: 1024).first.seq.should eq(residues)
    end
  end

  describe "headers" do
    it "takes the first whitespace-delimited word as the entry ID" do
      record = parse(">sp|P1|X_HUMAN  two  spaces\tand tab\nM\n").first

      record.entry_id.should eq("sp|P1|X_HUMAN")
      record.definition.should eq("sp|P1|X_HUMAN  two  spaces\tand tab")
    end

    it "strips whitespace around the definition" do
      record = parse(">  \tid desc \t \nM\n").first

      record.entry_id.should eq("id")
      record.definition.should eq("id desc")
    end

    it "keeps '>' and UTF-8 text after the first header character" do
      record = parse(">id a>b café\nM\n").first

      record.definition.should eq("id a>b café")
    end
  end

  describe "errors" do
    it "rejects content before the first header" do
      error = parse_error("\nACGT\n>a\nAC\n")

      error.message.to_s.should contain("Expected '>'")
      error.format.should eq("FASTA")
      error.line_number.should eq(2)
      error.byte_offset.should eq(1)
      error.entry_id.should be_nil
    end

    it "rejects invalid sequence characters with line, offset, and entry ID" do
      error = parse_error(">a\nAC\n>b second\nACGT\nAC1GT\n")

      error.message.to_s.should contain("Invalid sequence character '1'")
      error.line_number.should eq(5)
      error.byte_offset.should eq(23)
      error.entry_id.should eq("b")
    end

    it "rejects a '>' that does not start a line" do
      error = parse_error(">a\nAC >b\n")

      error.message.to_s.should contain("'>'")
      error.line_number.should eq(2)
      error.byte_offset.should eq(6)
    end

    it "rejects control and non-ASCII bytes in sequence lines" do
      parse_error(">a\nAC\0GT\n").message.to_s.should contain("byte 0x00")
      parse_error(">a\nACé\n").message.to_s.should contain("byte 0xC3")
    end

    it "rejects a ';' comment line" do
      parse_error(">a\n;comment\nAC\n").line_number.should eq(2)
    end

    it "rejects a header that is not valid UTF-8" do
      error = parse_error(">a\nAC\n>b \xFF\nAC\n")

      error.message.to_s.should contain("UTF-8")
      error.line_number.should eq(3)
      error.byte_offset.should eq(6)
      error.entry_id.should eq("b")
    end

    it "leaves the entry ID out when it is not valid UTF-8 either" do
      parse_error(">\xFFid desc\nAC\n").entry_id.should be_nil
    end

    it "includes format, line, offset, and entry ID in the message" do
      parse_error(">a\nAC\n>b x\nA!\n").message.should eq(
        "Invalid sequence character '!' (format FASTA, line 4, byte 12, entry b)")
    end

    it "reports offsets beyond the first buffer" do
      error = Bio::ParseError.new("unused")
      begin
        Bio::Fasta::Reader.new(IO::Memory.new(">a\n#{"A" * 100}\n#{"C" * 10}!\n"), 16).to_a
      rescue ex : Bio::ParseError
        error = ex
      end

      error.line_number.should eq(3)
      error.byte_offset.should eq(3 + 101 + 10)
    end

    it "yields the records before a malformed one" do
      reader = Bio::Fasta::Reader.new(IO::Memory.new(">ok\nAC\n>bad\nA#C\n"))

      reader.next.should eq(Bio::Sequence.new("AC", entry_id: "ok", definition: "ok"))
      expect_raises(Bio::ParseError, /entry bad/) { reader.next }
    end
  end

  describe "lenient mode" do
    it "is off by default" do
      Bio::Fasta::Reader.new(IO::Memory.new).lenient?.should be_false
      Bio::Fasta::Reader.new(IO::Memory.new, lenient: true).lenient?.should be_true
    end

    it "parses well-formed input exactly like strict mode" do
      strict = fixture_io("fasta", "example1.txt") { |io| Bio::Fasta::Reader.new(io).to_a }

      Log.capture("bio.fasta") do |logs|
        fixture_io("fasta", "example1.txt") { |io| Bio::Fasta::Reader.new(io, lenient: true).to_a }.should eq(strict)
        logs.empty
      end
    end

    it "drops invalid sequence bytes and warns once per line with context" do
      Log.capture("bio.fasta") do |logs|
        parse_lenient(">a\nAC1G2T\nGG\n>b x\nA!\n").should eq([
          Bio::Sequence.new("ACGTGG", entry_id: "a", definition: "a"),
          Bio::Sequence.new("A", entry_id: "b", definition: "b x"),
        ])

        logs.check(:warn, "Invalid sequence character '1' (format FASTA, line 2, byte 5, entry a); dropped 2 invalid bytes on this line")
        error = logs.entry.exception.as(Bio::ParseError)
        error.line_number.should eq(2)
        error.byte_offset.should eq(5)
        error.entry_id.should eq("a")
        logs.next(:warn, /line 5, byte 19, entry b\); dropped 1 invalid byte on this line$/)
        logs.empty
      end
    end

    it "drops a '>' that does not start a line" do
      Log.capture("bio.fasta") do |logs|
        parse_lenient(">a\nAC >b\n").should eq([Bio::Sequence.new("ACb", entry_id: "a", definition: "a")])
        logs.check(:warn, /'>'/)
      end
    end

    it "reports invalid bytes on a line longer than the buffer once" do
      Log.capture("bio.fasta") do |logs|
        parse_lenient(">a\n#{"A1" * 100}\n", buffer_size: 7).first.seq.should eq("A" * 100)
        logs.check(:warn, /line 2, byte 4, .*dropped 100 invalid bytes/)
        logs.empty
      end
    end

    it "reports an invalid final line without a newline" do
      Log.capture("bio.fasta") do |logs|
        parse_lenient(">a\nAC#").first.seq.should eq("AC")
        logs.check(:warn, /'#'.*line 2/)
      end
    end

    it "skips lines before the first header" do
      Log.capture("bio.fasta") do |logs|
        parse_lenient("# comment\nACGT\n\n>a\nAC\n").should eq([Bio::Sequence.new("AC", entry_id: "a", definition: "a")])
        logs.check(:warn, /Expected '>'.*found '#' \(format FASTA, line 1, byte 0\); skipped the line/)
        logs.next(:warn, /line 2, byte 10\); skipped the line/)
        logs.empty
      end
    end

    it "reads nothing from input with no header" do
      Log.capture("bio.fasta") do |logs|
        parse_lenient("ACGT\nTT").should be_empty
        logs.check(:warn, /line 1/)
        logs.next(:warn, /line 2/)
      end
    end

    it "replaces invalid UTF-8 in headers" do
      Log.capture("bio.fasta") do |logs|
        record = parse_lenient(">b caf\xE9\nAC\n").first

        record.entry_id.should eq("b")
        record.definition.should eq("b caf\uFFFD")
        record.definition.to_s.valid_encoding?.should be_true
        logs.check(:warn, /not valid UTF-8 \(format FASTA, line 1, byte 0, entry b\); replaced invalid bytes/)
      end
    end

    it "opens a file by path in lenient mode" do
      Bio::Fasta::Reader.open(fixture_path("fasta", "example2.txt"), lenient: true, &.lenient?).should be_true
    end
  end

  describe "buffer reuse and ownership" do
    it "returns records that do not change when the reader refills its buffer" do
      text = ">a one\nACGT\nAC\n>b two\nGGCC\n>c\nT\n"
      expected = parse(text)

      {1, 3, 8}.each do |size|
        reader = Bio::Fasta::Reader.new(ScribblingIO.new(IO::Memory.new(text), size), size)
        reader.to_a.should eq(expected)
      end
    end

    it "keeps earlier records intact while later ones are parsed" do
      reader = Bio::Fasta::Reader.new(SyntheticFastaIO.new(records: 50, length: 300), 64)
      first = reader.next.as(Bio::Sequence)
      first_seq = first.seq.dup

      rest = reader.to_a

      rest.size.should eq(49)
      first.seq.should eq(first_seq)
      first.seq.should eq(SyntheticFastaIO.residues(0, 300))
      rest.map(&.seq).uniq!.size.should eq(4)
      rest.none?(&.seq.same?(first.seq)).should be_true
    end
  end

  describe "streaming" do
    it "parses lazily from an endless stream" do
      source = SyntheticFastaIO.new(length: 500)
      reader = Bio::Fasta::Reader.new(source)

      first = reader.next.as(Bio::Sequence)
      second = reader.next.as(Bio::Sequence)

      first.entry_id.should eq("synthetic-0")
      first.seq.should eq(SyntheticFastaIO.residues(0, 500))
      second.definition.should eq("synthetic-1 record 1")
      source.bytes_produced.should be <= 2 * Bio::Fasta::Reader::BUFFER_SIZE
    end

    it "works with Iterator methods" do
      reader = Bio::Fasta::Reader.new(SyntheticFastaIO.new(records: 10, length: 5))

      reader.select(&.entry_id.to_s.ends_with?('3')).map(&.seq).first.should eq("TACGT")
    end

    it "reads from a decompressing IO" do
      compressed = IO::Memory.new
      Compress::Gzip::Writer.open(compressed) { |gzip| gzip << ">z gzipped\nACGT\nAC\n" }
      compressed.rewind

      Compress::Gzip::Reader.open(compressed) do |gzip|
        Bio::Fasta::Reader.new(gzip).to_a.should eq([Bio::Sequence.new("ACGTAC", entry_id: "z", definition: "z gzipped")])
      end
    end

    it "opens a file by path and closes it" do
      count = Bio::Fasta::Reader.open(fixture_path("fasta", "example1.txt"), &.size)

      count.should eq(5)
    end

    it "rejects a non-positive buffer size" do
      expect_raises(ArgumentError) { Bio::Fasta::Reader.new(IO::Memory.new, 0) }
    end
  end

  # Behaviors checked by BioRuby's test/unit/bio/db/test_fasta.rb (TestFastaFirstName,
  # entry_id/definition/seq/length cases) and fasta/test_fasta_to_biosequence.rb
  # (no-accession and locus-style headers), restated with original data. See
  # LICENSES/coverage.md.
  describe "BioRuby header and sequence semantics" do
    {
      ">abc def\nATGC"               => "abc",
      ">abc\nATGC"                   => "abc",
      ">gabc\tdef\nATGC"             => "gabc",
      "> gabcds\tdef\nATGC"          => "gabcds",
      ">db|123|ref|XP_1.2| d\nATGC"  => "db|123|ref|XP_1.2|",
      ">org:GENE1  NAME1; desc\nATG" => "org:GENE1",
    }.each do |text, entry_id|
      it "takes #{entry_id.inspect} as the entry ID of #{text.lines.first.inspect}" do
        parse(text).first.entry_id.should eq(entry_id)
      end
    end

    it "keeps the whole header as the definition" do
      parse(">org:GENE1  NAME1; kinase [EC:1.2.3.4]\nMS\n").first.definition
        .should eq("org:GENE1  NAME1; kinase [EC:1.2.3.4]")
      parse(">localname only description\nMS\n").first.definition.should eq("localname only description")
    end

    it "gives no entry ID for an empty header (BioRuby: empty string)" do
      parse(">\nATGC").first.entry_id.should be_nil
    end

    it "joins wrapped lines into the sequence and counts its length" do
      record = parse(">x\n#{"MKV" * 20}\n#{"LLA" * 20}\nQ\n").first

      record.seq.should eq("MKV" * 20 + "LLA" * 20 + "Q")
      record.size.should eq(121)
    end

    it "gives the residues as NA or AA (naseq, nalen, aaseq, aalen)" do
      nucleotide = parse(">eco:b0001 thrL\nATGAAACGCATTAGC\naccacc\n").first
      nucleotide.na.should be_a(Bio::Sequence::NA)
      nucleotide.na.seq.should eq("atgaaacgcattagcaccacc")
      nucleotide.na.size.should eq(21)

      protein = parse(">sp|P1\nmftinlliy\nIIPIL\n").first
      protein.aa.should be_a(Bio::Sequence::AA)
      protein.aa.seq.should eq("MFTINLLIYIIPIL")
      protein.aa.size.should eq(14)
    end
  end
end
