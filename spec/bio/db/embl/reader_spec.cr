require "compress/gzip"
require "log/spec"
require "../../../spec_helper"

# Original test records; not upstream data.

# A complete entry whose fields wrap over several lines. Line numbers in the
# error specs below count from its ID line.
private WRAPPED = <<-TEXT
  ID   DEMO0001; SV 4; circular; genomic DNA; STD; SYN; 70 BP.
  XX
  AC   DEMO0001; DEMO0002;
  AC   DEMO0003;
  XX
  PR   Project:PRJEB0001;
  XX
  DT   01-JAN-2026 (Rel. 150, Created)
  DT   01-OCT-2026 (Rel. 160, Last updated, Version 7)
  XX
  DE   Synthetic construct with every field wrapped over more than one line,
  DE   for parser tests.
  XX
  KW   first keyword; second
  KW   keyword; third.
  XX
  OS   Synthetic construct with a very long organism name that needs two
  OS   lines (demo)
  OC   other sequences; artificial
  OC   sequences.
  OG   Plasmid pDemo1
  XX
  RN   [1]
  RC   A comment on the reference that is long enough to wrap onto a second
  RC   line.
  RP   1-10, 20-70
  RX   DOI; 10.1000/demo.1.
  RX   PUBMED; 12345678.
  RG   Demo Consortium
  RA   Doe J., van der Berg A.B., Roe R.;
  RT   "A title that is long enough to wrap onto a second line of the
  RT   reference block";
  RL   J. Demo 12(3):45-67(2026).
  XX
  RN   [2]
  RA   Doe J.;
  RT   ;
  RL   Submitted (01-OCT-2026) to the INSDC.
  XX
  DR   MD5; 0123456789abcdef0123456789abcdef.
  DR   BioSample; SAMEA0000001.
  DR   RFAM; RF00001; 5S_rRNA; extra field.
  XX
  CC   First comment line.
  CC     Indented second line.
  CC
  CC   Fourth line after an empty one.
  XX
  FH   Key             Location/Qualifiers
  FH
  FT   source          1..70
  FT                   /organism="synthetic construct"
  FT                   /mol_type="other DNA"
  FT   gene            join(1..10,20..30,
  FT                   40..50)
  FT                   /gene="demo"
  FT                   /pseudo
  FT   CDS             complement(join(<1..10,
  FT                   20..>30))
  FT                   /codon_start=1
  FT                   /note="a note that is long enough to wrap onto a second line
  FT                   of the feature table"
  FT                   /note="a ""quoted"" word"
  FT                   /translation="MKVLAAGIVGLLLLGSTSAQAAPAAQPAPAAEAPKAEAPAAAP
  FT                   KA"
  FT   misc_feature    70^1
  FT                   /note="crosses the origin"
  XX
  SQ   Sequence 70 BP; 18 A; 17 C; 17 G; 17 T; 1 other;
       acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt        60
       acgtacgtan                                                               70
  //

  TEXT

private def minimal(body : String = "", length : Int32 = 4, residues : String = "acgt", count : String? = nil) : String
  "ID   MIN1; SV 1; linear; genomic DNA; STD; SYN; #{length} BP.\nXX\n#{body}" \
  "SQ   Sequence #{length} BP; 1 A; 1 C; 1 G; 1 T; 0 other;\n" \
  "     #{residues.ljust(66)}#{(count || residues.size.to_s).rjust(9)}\n//\n"
end

private def features(table : String) : String
  minimal("FH   Key             Location/Qualifiers\nFH\n#{table}XX\n")
end

# Parses *text* strictly and returns the error.
private def parse_error(text : String) : Bio::ParseError
  expect_raises(Bio::ParseError) { Bio::EMBL.new(text) }
end

private def gzip(text : String) : IO::Memory
  io = IO::Memory.new
  Compress::Gzip::Writer.open(io) { |writer| writer << text }
  io.rewind
end

describe Bio::EMBL do
  describe "multiline fields" do
    entry = Bio::EMBL.new(WRAPPED)

    it "reads the ID line and its topology" do
      entry.id_line.should eq(Bio::EMBL::IdLine.new("DEMO0001", sequence_version: 4, circular: "circular",
        molecule_type: "genomic DNA", data_class: "STD", division: "SYN", length: 70))
      entry.topology.should eq(Bio::Topology::Circular)
    end

    it "joins AC, DE, KW, OS, and OC lines" do
      entry.accessions.to_a.should eq(["DEMO0001", "DEMO0002", "DEMO0003"])
      entry.secondary_accessions.to_a.should eq(["DEMO0002", "DEMO0003"])
      entry.definition.should eq("Synthetic construct with every field wrapped over more than one line, for parser tests.")
      entry.keywords.to_a.should eq(["first keyword", "second keyword", "third"])
      entry.species.should eq("Synthetic construct with a very long organism name that needs two lines (demo)")
      entry.os.should eq(Bio::EMBLDB::Common::Organism.new(
        "Synthetic construct with a very long organism name that needs two lines", Bio.read_only(["demo"])))
      entry.classification.to_a.should eq(["other sequences", "artificial sequences"])
      entry.organelle.should eq("Plasmid pDemo1")
      entry.project.should eq(["PRJEB0001"])
    end

    it "reads DT releases and versions" do
      {entry.date_created, entry.release_created}.should eq({"01-JAN-2026", "150"})
      {entry.date_modified, entry.release_modified, entry.entry_version}.should eq({"01-OCT-2026", "160", 7})
    end

    it "reads every reference line and joins wrapped ones" do
      first, second = entry.references.to_a
      first.should eq(Bio::Reference.new(authors: ["Doe, J.", "van der Berg, A.B.", "Roe, R.", "Demo Consortium"],
        title: "A title that is long enough to wrap onto a second line of the reference block",
        journal: "J. Demo", volume: "12", issue: "3", pages: "45-67", year: 2026, doi: "10.1000/demo.1",
        pubmed: "12345678", embl_gb_record_number: 1, sequence_position: "1-10, 20-70",
        comments: ["A comment on the reference that is long enough to wrap onto a second line."]))
      second.title.should be_nil
      second.journal.should eq("Submitted (01-OCT-2026) to the INSDC.")
    end

    it "reads DR lines with the secondary text as one identifier" do
      entry.dblinks.to_a.should eq([Bio::Sequence::DBLink.new("MD5", "0123456789abcdef0123456789abcdef"),
                                    Bio::Sequence::DBLink.new("BioSample", "SAMEA0000001"),
                                    Bio::Sequence::DBLink.new("RFAM", "RF00001", ["5S_rRNA; extra field"])])
      entry.dr["RFAM"].should eq([["RF00001", "5S_rRNA; extra field"]])
    end

    it "keeps CC line breaks, indentation, and empty lines" do
      entry.comment.should eq("First comment line.\n  Indented second line.\n\nFourth line after an empty one.")
    end

    it "reads the feature table as GenBank's" do
      source, gene, cds, origin = entry.features.to_a
      source["organism"].should eq("synthetic construct")
      gene.position.should eq("join(1..10,20..30,40..50)")
      gene.qualifiers.last.value.should be_nil
      cds.position.should eq("complement(join(<1..10,20..>30))")
      cds.values("note").should eq(["a note that is long enough to wrap onto a second line of the feature table",
                                    %(a "quoted" word)])
      cds["translation"].should eq("MKVLAAGIVGLLLLGSTSAQAAPAAQPAPAAEAPKAEAPAAAPKA")
      origin.position.should eq("70^1")
    end

    it "reads the residues and checks them against both lengths" do
      entry.seq.should eq("acgt" * 15 + "acgtacgtan")
      entry.sq.should eq({"ntlen" => 70, "a" => 18, "c" => 17, "g" => 17, "t" => 17, "other" => 1})
    end

    it "converts everything it read" do
      seq = entry.to_biosequence
      seq.topology.should eq(Bio::Topology::Circular)
      seq.organelle.should eq("Plasmid pDemo1")
      seq.comments.should eq(entry.comment)
      seq.references.should eq(entry.references)
      seq.features.should eq(entry.features)
      seq.dblinks.should eq(entry.dblinks)
      seq.entry_version.should eq(7)
    end
  end

  describe "ID lines" do
    it "reads the earlier layout, circular molecules, and XXX placeholders" do
      Bio::EMBL::IdLine.parse("ID   X64011   standard; circular DNA; PRO; 756 BP.")
        .should eq(Bio::EMBL::IdLine.new("X64011", circular: "circular", molecule_type: "DNA", data_class: "standard",
          division: "PRO", length: 756))
      Bio::EMBL::IdLine.parse("ID   XXX; XXX; linear; XXX; XXX; XXX; 10 BP.")
        .should eq(Bio::EMBL::IdLine.new(nil, circular: "linear", length: 10))
    end

    it "accepts a length longer than Int32" do
      Bio::EMBL::IdLine.parse("ID   BIG1; SV 1; linear; genomic DNA; CON; HUM; 3000000000 BP.").length.should eq(3_000_000_000)
    end

    it "rejects a missing length, a wrong field count, a bad SV, or an unknown topology" do
      expect_raises(ArgumentError, /Expected the sequence length/) { Bio::EMBL::IdLine.parse("ID   X; SV 1; linear; DNA; STD; PRO; 10.") }
      expect_raises(ArgumentError, /Expected 'ID   accession; SV version/) { Bio::EMBL::IdLine.parse("ID   X; DNA; 10 BP.") }
      expect_raises(ArgumentError, /Expected 'SV' and a version number/) { Bio::EMBL::IdLine.parse("ID   X; SV one; linear; DNA; STD; PRO; 10 BP.") }
      expect_raises(ArgumentError, /Expected the topology/) { Bio::EMBL::IdLine.parse("ID   X; SV 1; round; DNA; STD; PRO; 10 BP.") }
      expect_raises(ArgumentError, /Expected an ID line/) { Bio::EMBL::IdLine.parse("AC   X;") }
    end
  end

  describe "malformed feature tables" do
    it "raises at a misplaced line with the FT line's position" do
      text = features("FT   gene            1..4\nFT          /gene=\"x\"\n")
      error = parse_error(text)
      error.message.to_s.should contain("Expected a feature key at column 6")
      error.line_number.should eq(6)
      error.byte_offset.should eq(text.index!("FT          /gene"))
      error.entry_id.should eq("MIN1")
    end

    it "raises at an unclosed quoted value and a feature without a location" do
      parse_error(features("FT   gene            1..4\nFT                   /note=\"open\n")).message.to_s
        .should contain("Unterminated quoted value of /note")
      parse_error(features("FT   gene\n")).message.to_s.should contain("Feature gene has no location")
    end
  end

  describe "other malformed fields" do
    it "raises for a missing or second ID line" do
      error = parse_error("AC   X;\nXX\nSQ   Sequence 0 BP; 0 A; 0 C; 0 G; 0 T; 0 other;\n//\n")
      error.message.to_s.should contain("Expected an ID line")
      error.line_number.should eq(1)

      parse_error("AC   X;\n#{minimal}").message.to_s.should contain("Expected the entry to start with its ID line")

      error = expect_raises(Bio::ParseError, /Expected one EMBL record, found more/) do
        Bio::EMBL.new(minimal + minimal, lenient: true)
      end
      error.line_number.should eq(6)
    end

    it "raises at a malformed ID line with the name it could read" do
      error = parse_error("ID   X; linear; 4 BP.\n//\n")
      error.message.to_s.should contain("Expected 'ID   accession; SV version")
      error.entry_id.should eq("X")
    end

    it "raises at a DT line without a date" do
      error = parse_error(minimal("DT   yesterday (Created)\nXX\n"))
      error.message.to_s.should contain(%(Expected 'DT   dd-MMM-yyyy (...)', found "yesterday (Created)"))
      error.line_number.should eq(3)
    end

    it "raises for references without RN, with an unnumbered RN, or with an unknown code" do
      parse_error(minimal("RA   Doe J.;\nXX\n")).message.to_s.should contain("Expected a reference to start with its RN line")
      parse_error(minimal("RN   1\nXX\n")).message.to_s.should contain(%(Expected a reference number in brackets, found "1"))
      error = parse_error(minimal("RN   [1]\nRZ   ?\nXX\n"))
      error.message.to_s.should contain(%(Unknown reference line code "RZ"))
      error.line_number.should eq(4)
    end

    it "raises for a DR line without an identifier" do
      text = minimal("DR   MD5.\nXX\n")
      error = parse_error(text)
      error.message.to_s.should contain(%(Expected 'database; identifier' in DR, found "MD5."))
      error.byte_offset.should eq(text.index!("DR   MD5"))
    end

    it "raises at a sequence line whose residue count is wrong or missing" do
      text = minimal(length: 8, residues: "acgt", count: "5").sub("//\n", "") +
             "     acgt                                                                    8\n//\n"
      error = parse_error(text)
      error.message.to_s.should contain("Sequence line ends at 5, expected 4")
      error.line_number.should eq(4)
      error.byte_offset.should eq(text.index!("        5\n") + 8)

      parse_error(minimal(count: "")).message.to_s.should contain("Expected the number of residues so far")
      parse_error(minimal(count: "x4")).message.to_s.should contain("Expected the number of residues so far")
    end

    it "raises at an invalid sequence byte with its offset" do
      text = minimal(residues: "ac1t", count: "3")
      error = parse_error(text)
      error.message.to_s.should contain("Invalid sequence character '1'")
      error.byte_offset.should eq(text.index!("ac1t") + 2)
      error.line_number.should eq(4)
    end

    it "raises for a malformed or repeated SQ line" do
      parse_error(minimal.sub("0 other;", "0 others;")).message.to_s.should contain("Expected 'SQ   Sequence n BP;")
      error = parse_error(minimal.sub("//\n", "SQ   Sequence 4 BP; 1 A; 1 C; 1 G; 1 T; 0 other;\n//\n"))
      error.message.to_s.should contain("Expected one SQ line")
      error.line_number.should eq(5)
    end

    it "raises when the residues differ from the ID or SQ length" do
      error = parse_error(minimal(length: 5))
      error.message.to_s.should contain("SQ length 5 differs from the 4 residues after SQ")
      error.line_number.should eq(3)
      error = parse_error(minimal.sub("4 BP.", "5 BP."))
      error.message.to_s.should contain("ID length 5 differs from the 4 residues after SQ")
      error.line_number.should eq(1)
    end

    it "does not check the length of a CON entry without SQ" do
      Bio::EMBL.new("ID   ASM1; SV 1; linear; genomic DNA; CON; HUM; 5000 BP.\nXX\nCO   join(A1.1:1..5000)\n//\n")
        .seq.should eq("")
    end

    it "keeps evidence-like braces in EMBL text" do
      Bio::EMBL.new(minimal("KW   one {ECO:1}; two.\nXX\n")).keywords.to_a.should eq(["one {ECO:1}", "two"])
    end

    it "counts CRLF line endings in byte offsets" do
      text = minimal(residues: "ac1t", count: "3").gsub("\n", "\r\n")
      parse_error(text).byte_offset.should eq(text.index!("ac1t") + 2)
      Bio::EMBL.new(WRAPPED.gsub("\n", "\r\n")).to_biosequence.should eq(Bio::EMBL.new(WRAPPED).to_biosequence)
    end
  end

  describe "lenient mode" do
    it "logs each problem and recovers as documented" do
      text = "ID   LEN1; SV 1; round; genomic DNA; STD; SYN; 5 BP.\n" \
             "DT   yesterday\n" \
             "RN   one\n" \
             "RZ   x\n" \
             "DR   MD5.\n" \
             "FT                   /orphan=\"x\"\n" \
             "FT   gene            1..4\n" \
             "SQ   Sequence 5 BP; 1 A; 1 C; 1 G; 1 T; 0 others;\n" \
             "     ac1t                                                                  3\n" \
             "     g\n" \
             "//\n"

      Log.capture("bio.embl") do |logs|
        entry = Bio::EMBL.new(text, lenient: true)

        entry.entry_id.should eq("LEN1")
        entry.topology.should eq(Bio::Topology::Linear)
        entry.references.first.embl_gb_record_number.should be_nil
        entry.dblinks.should be_empty
        entry.features.map(&.feature).to_a.should eq(["gene"])
        entry.seq.should eq("actg")
        entry.sq.should be_empty

        [
          /\AExpected the topology 'linear' or 'circular', found "round" \(format EMBL, line 1, byte 0, entry LEN1\); kept the fields/,
          /\AExpected a reference number in brackets, found "one" .*line 3,.*; ignored the number/,
          /\AUnknown reference line code "RZ" .*line 4,.*; ignored the line/,
          /\AExpected 'database; identifier' in DR, found "MD5." .*line 5,.*; skipped it/,
          /\ALocation or qualifier before the first feature key .*line 6,.*; skipped the line/,
          /\AExpected 'DT   dd-MMM-yyyy \(\.\.\.\)', found "yesterday" .*line 2,.*; ignored the line/,
          /\AInvalid sequence character '1' .*line 9,.*; dropped the byte/,
          /\AExpected the number of residues so far .*line 10,.*; read the line without it/,
          /\AExpected 'SQ   Sequence n BP; .*line 8,.*; ignored the counts/,
          /\AID length 5 differs from the 4 residues after SQ .*line 1,.*; kept the residues/,
        ].each do |pattern|
          logs.next(:warn, pattern)
          logs.entry.exception.should be_a(Bio::ParseError)
        end
        logs.empty
      end
    end

    it "parses well-formed input as strict mode does" do
      Bio::EMBL.new(WRAPPED, lenient: true).to_biosequence.should eq(Bio::EMBL.new(WRAPPED).to_biosequence)
    end
  end

  describe "boundary coordinates" do
    record = Bio::EMBL.new(WRAPPED).to_biosequence

    it "reads features at the first and last residue and across the origin of a circular record" do
      source, gene, cds, origin = record.features.to_a
      record.locations_of(source).spans.map(&.to_range).should eq([0...70])
      record.locations_of(gene).spans.map(&.to_range).should eq([0...10, 19...30, 39...50])
      record.locations_of(cds).spans.map(&.to_range).should eq([19...30, 0...10])
      site = record.locations_of(origin).spans.first
      {site.start, site.stop}.should eq({70, 70})
    end
  end

  describe "streaming" do
    it "reads multi-record input one entry at a time through Bio::FlatFile" do
      rel89 = File.read(fixture_path("embl", "AB090716.embl.rel89"))
      input = IO::Memory.new(WRAPPED + "\n" + rel89 + minimal)
      Bio::FlatFile.open(Bio::EMBL, input) do |file|
        entries = file.to_a
        entries.map(&.entry_id).should eq(["DEMO0001", "AB090716", "MIN1"])
        entries[1].line_number.should eq(WRAPPED.count('\n') + 2)
        entries[1].byte_offset.should eq(WRAPPED.bytesize + 1)
      end
    end

    it "reports errors with positions in the whole input" do
      bad = minimal(residues: "ac1t", count: "3")
      error = expect_raises(Bio::ParseError) { Bio::FlatFile.open(Bio::EMBL, IO::Memory.new(WRAPPED + bad), &.to_a) }
      error.line_number.should eq(WRAPPED.count('\n') + 4)
      error.byte_offset.should eq(WRAPPED.bytesize + bad.index!("ac1t") + 2)
    end

    it "gives the same entries at every input chunk size" do
      text = WRAPPED + File.read(fixture_path("embl", "AB090716.embl"))
      expected = Bio::FlatFile.open(Bio::EMBL, IO::Memory.new(text), &.map(&.to_biosequence).to_a)
      [1, 7, 80, 4096].each do |chunk|
        Bio::FlatFile.open(Bio::EMBL, ChunkedIO.new(IO::Memory.new(text), chunk), &.map(&.to_biosequence).to_a)
          .should eq(expected)
      end
    end

    it "reads gzip input and an entry with no newline after //" do
      Bio::FlatFile.open(Bio::EMBL, gzip(minimal + minimal.chomp)) { |file| file.map(&.seq).to_a.should eq(["acgt", "acgt"]) }
    end

    it "raises when an entry ends without its terminator, unless lenient" do
      expect_raises(Bio::ParseError, /Entry ends without its terminator/) do
        Bio::FlatFile.open(Bio::EMBL, IO::Memory.new(minimal.rchop("//\n")), &.to_a)
      end
      Bio::FlatFile.open(Bio::EMBL, IO::Memory.new(minimal.rchop("//\n")), lenient: true, &.to_a.size).should eq(1)
    end

    it "keeps memory bounded by max_entry_size" do
      splitter = Bio::FlatFile::Delimited.new("EMBL", header: "ID ", terminator: "//", max_entry_size: 200)
      reader = Bio::FlatFile::Reader(Bio::EMBL).new(IO::Memory.new(minimal + WRAPPED), splitter) do |raw, lenient|
        Bio::EMBL.from_flat_file(raw, lenient: lenient)
      end
      reader.next.should be_a(Bio::EMBL)
      expect_raises(Bio::ParseError, /exceeds max_entry_size \(200 bytes\)/) { reader.next }
    end

    it "reads the fixture files by path" do
      Bio::EMBL.open(fixture_path("embl", "AB090716.embl"), &.first.accession).should eq("AB090716")
    end
  end

  describe "detection" do
    it "detects EMBL and UniProtKB from the ID unit" do
      detector = Bio::FormatDetector.default
      detector.detect(WRAPPED).should eq("EMBL")
      detector.detect("\n\n" + File.read(fixture_path("embl", "AB090716.embl"))).should eq("EMBL")
      detector.detect(File.read(fixture_path("uniprot", "P03589.uniprot"))).should eq("UniProtKB")
      expect_raises(Bio::FormatDetectionError) { detector.detect("ID   X\n") }
      expect_raises(Bio::FormatDetectionError) { detector.detect("AC   X;\nID   X; 10 BP.\n") }
    end

    it "reads detected input with the matching class" do
      Bio::FlatFile.auto(gzip(File.read(fixture_path("embl", "AB090716.embl.rel89")))) do |file|
        file.first.should be_a(Bio::EMBL)
      end
      Bio::FlatFile.detect(fixture_path("embl", "AB090716.embl")).should eq("EMBL")
    end
  end
end
