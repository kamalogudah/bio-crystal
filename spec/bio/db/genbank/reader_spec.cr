require "compress/gzip"
require "log/spec"
require "../../../spec_helper"

# Original test records; not upstream data.

# A complete entry whose fields wrap over several lines. Line numbers in the
# error specs below count from its LOCUS line.
private WRAPPED = <<-TEXT
  LOCUS       DEMO0001                  70 bp    ds-DNA  circular SYN 01-OCT-2026
  DEFINITION  Synthetic construct with every field wrapped over more than one
              line, for parser tests.
  ACCESSION   DEMO0001 DEMO0002
              DEMO0003
  VERSION     DEMO0001.4
  DBLINK      BioProject: PRJNA000001
              Sequence Read Archive: SRR0000001, SRR0000002,
              SRR0000003
  KEYWORDS    first keyword; second
              keyword; third.
  SOURCE      synthetic construct (demo)
    ORGANISM  Synthetic construct with a very long organism name that needs
              two lines
              other sequences; artificial
              sequences.
  REFERENCE   1  (bases 1 to 10; 20 to 70)
    AUTHORS   Doe,J., van der Berg,A.B. and Roe,R.
    TITLE     A title that is long enough to wrap onto a second line of the
              reference block
    JOURNAL   J. Demo 12 (3), 45-67 (2026)
    MEDLINE   99999999
     PUBMED   12345678
    REMARK    First remark.
    REMARK    Second remark that wraps over more than one line of the reference
              block.
  REFERENCE   2  (sites)
    CONSRTM   Demo Consortium
    JOURNAL   Unpublished
  COMMENT     First comment line.
                Indented second line.
              Third line.
  FEATURES             Location/Qualifiers
       source          1..70
                       /organism="synthetic construct"
                       /mol_type="other DNA"
       gene            join(1..10,20..30,
                       40..50)
                       /gene="demo"
                       /pseudo
       CDS             complement(join(<1..10,
                       20..>30))
                       /codon_start=1
                       /transl_except=(pos:complement(1..3),
                       aa:TERM)
                       /note="a note that is long enough to wrap onto a second line
                       of the feature table"
                       /note="a ""quoted"" word"
                       /note=""
                       /experiment="text with a
                       /slash at the start of a continuation line"
                       /translation="MKVLAAGIVGLLLLGSTSAQAAPAAQPAPAAEAPKAEAPAAAP
                       KA"
       misc_feature    70^1
                       /note="crosses the origin"
  ORIGIN
          1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
         61 acgtacgtac
  //

  TEXT

private def minimal(body : String = "", length : Int32 = 4, residues : String = "acgt") : String
  "LOCUS       MIN1                       #{length} bp    DNA     linear   SYN 01-OCT-2026\n" \
  "#{body}ORIGIN\n        1 #{residues}\n//\n"
end

private def features(table : String) : String
  minimal("FEATURES             Location/Qualifiers\n#{table}")
end

# Parses *text* strictly and returns the error.
private def parse_error(text : String) : Bio::ParseError
  expect_raises(Bio::ParseError) { Bio::GenBank.new(text) }
end

private def gzip(text : String) : IO::Memory
  io = IO::Memory.new
  Compress::Gzip::Writer.open(io) { |writer| writer << text }
  io.rewind
end

describe Bio::GenBank do
  describe "multiline fields" do
    entry = Bio::GenBank.new(WRAPPED)

    it "reads LOCUS strandedness, molecule type, and topology" do
      entry.locus.should eq(Bio::GenBank::Locus.new("DEMO0001", 70, "bp", strand: "ds-", natype: "DNA",
        circular: "circular", division: "SYN", date: "01-OCT-2026"))
      entry.strandedness.should eq(Bio::Sequence::Strandedness::Double)
      entry.topology.should eq(Bio::Topology::Circular)
    end

    it "joins DEFINITION, ACCESSION, and KEYWORDS lines" do
      entry.definition.should eq("Synthetic construct with every field wrapped over more than one line, for parser tests.")
      entry.accessions.to_a.should eq(%w[DEMO0001 DEMO0002 DEMO0003])
      entry.to_biosequence.secondary_accessions.to_a.should eq(%w[DEMO0002 DEMO0003])
      entry.version.should eq(4)
      entry.keywords.to_a.should eq(["first keyword", "second keyword", "third"])
    end

    it "continues a DBLINK item on the line after a trailing comma" do
      entry.dblink.should eq({"BioProject" => ["PRJNA000001"], "Sequence Read Archive" => %w[SRR0000001 SRR0000002 SRR0000003]})
    end

    it "continues a long ORGANISM name until the lineage starts" do
      entry.organism.should eq("Synthetic construct with a very long organism name that needs two lines")
      entry.classification.to_a.should eq(["other sequences", "artificial sequences"])
      entry.common_name.should eq("synthetic construct (demo)")
    end

    it "reads every REFERENCE subfield and joins wrapped ones" do
      first, second = entry.references.to_a
      first.authors.to_a.should eq(["Doe, J.", "van der Berg, A.B.", "Roe, R."])
      first.title.should eq("A title that is long enough to wrap onto a second line of the reference block")
      {first.journal, first.volume, first.issue, first.pages, first.year}.should eq({"J. Demo", "12", "3", "45-67", 2026})
      {first.medline, first.pubmed}.should eq({"99999999", "12345678"})
      first.sequence_position.should eq("1-10, 20-70")
      first.comments.to_a.should eq(["First remark.", "Second remark that wraps over more than one line of the reference block."])

      second.embl_gb_record_number.should eq(2)
      second.sequence_position.should be_nil
      second.authors.should be_empty
      second.journal.should eq("Unpublished")
    end

    it "keeps COMMENT line breaks and indentation" do
      entry.comment.should eq("First comment line.\n  Indented second line.\nThird line.")
    end

    it "joins wrapped locations without whitespace" do
      entry.features.map(&.position).to_a.should eq(["1..70", "join(1..10,20..30,40..50)",
                                                     "complement(join(<1..10,20..>30))", "70^1"])
    end

    it "reads flags, unquoted values, and quoted values" do
      gene = entry.features[1]
      gene.qualifiers.to_a.should eq([Bio::Feature::Qualifier.new("gene", "demo"), Bio::Feature::Qualifier.new("pseudo")])
      gene.qualifiers[1].flag?.should be_true

      cds = entry.features[2]
      cds.qualifiers.map { |qualifier| {qualifier.qualifier, qualifier.value, qualifier.quoted?} }.to_a.should eq([
        {"codon_start", "1", false},
        {"transl_except", "(pos:complement(1..3),aa:TERM)", false},
        {"note", "a note that is long enough to wrap onto a second line of the feature table", true},
        {"note", %(a "quoted" word), true},
        {"note", "", true},
        {"experiment", "text with a /slash at the start of a continuation line", true},
        {"translation", "MKVLAAGIVGLLLLGSTSAQAAPAAQPAPAAEAPKAEAPAAAPKA", true},
      ])
    end

    it "reads the residues and checks them against the LOCUS length" do
      entry.seq.should eq("acgt" * 17 + "ac")
      entry.seq.bytesize.should eq(entry.length)
      entry.origin.should eq("")
    end

    it "converts everything it read" do
      record = entry.to_biosequence
      record.molecule_type.should eq("DNA")
      record.dblinks.size.should eq(4)
      record.references.size.should eq(2)
      record.features.size.should eq(4)
      record.comments.should eq(entry.comment)
      record.species.should eq(entry.organism)
      record.id_namespace.should eq("GenBank")
    end
  end

  describe "LOCUS lines" do
    it "accepts optional fields and long names" do
      Bio::GenBank::Locus.parse("LOCUS       NZ_CP000000000001_LONG_NAME 1234567 bp DNA linear BCT 01-JAN-2020")
        .should eq(Bio::GenBank::Locus.new("NZ_CP000000000001_LONG_NAME", 1234567, "bp", natype: "DNA",
          circular: "linear", division: "BCT", date: "01-JAN-2020"))
      Bio::GenBank::Locus.parse("LOCUS       X 10 bp").should eq(Bio::GenBank::Locus.new("X", 10, "bp"))
      Bio::GenBank::Locus.parse("LOCUS       X 10 bp ss-RNA 01-JAN-2020")
        .should eq(Bio::GenBank::Locus.new("X", 10, "bp", strand: "ss-", natype: "RNA", date: "01-JAN-2020"))
      Bio::GenBank::Locus.parse("LOCUS       X 10 bp mRNA circular").circular.should eq("circular")
      Bio::GenBank::Locus.parse("LOCUS       X 0 rc").unit.should eq("rc")
    end

    it "accepts a length longer than Int32" do
      Bio::GenBank::Locus.parse("LOCUS       BIG 3000000000 bp DNA").length.should eq(3_000_000_000_i64)
    end

    it "rejects a missing length or unit and unexpected words" do
      expect_raises(ArgumentError, /Expected 'LOCUS name length bp\|aa\|rc'/) { Bio::GenBank::Locus.parse("LOCUS       X") }
      expect_raises(ArgumentError, /Expected 'LOCUS name/) { Bio::GenBank::Locus.parse("LOCUS       X ten bp") }
      expect_raises(ArgumentError, /Expected 'LOCUS name/) { Bio::GenBank::Locus.parse("LOCUS       X 10 kb") }
      expect_raises(ArgumentError, /Unexpected word "PROTEIN"/) { Bio::GenBank::Locus.parse("LOCUS       X 10 bp PROTEIN") }
      expect_raises(ArgumentError, /Unexpected word "2020-01-01"/) do
        Bio::GenBank::Locus.parse("LOCUS       X 10 bp DNA linear PLN 2020-01-01")
      end
    end
  end

  describe "malformed feature tables" do
    it "raises at a line indented between the key and qualifier columns" do
      error = parse_error(features("     gene            1..4\n          /gene=\"x\"\n"))
      error.message.to_s.should contain("Expected a feature key at column 6 or a location or qualifier at column 22")
      error.line_number.should eq(4)
      error.byte_offset.should eq(minimal.index!("ORIGIN") + 42 + 25)
      error.entry_id.should eq("MIN1")
      error.format.should eq("GenBank")
    end

    it "raises at a qualifier before the first feature key" do
      error = parse_error(features("                     /gene=\"x\"\n"))
      error.message.to_s.should contain("Location or qualifier before the first feature key")
      error.line_number.should eq(3)
    end

    it "raises for a feature without a location" do
      error = parse_error(features("     gene\n                     /gene=\"x\"\n"))
      error.message.to_s.should contain("Feature gene has no location")
      error.line_number.should eq(3)
    end

    it "raises for an invalid qualifier name" do
      parse_error(features("     gene            1..4\n                     /=\"x\"\n")).message.to_s
        .should contain(%(Invalid qualifier name ""))
      parse_error(features("     gene            1..4\n                     /my gene=\"x\"\n")).message.to_s
        .should contain(%(Invalid qualifier name "my gene"))
    end

    it "raises at the qualifier whose quoted value is never closed" do
      error = parse_error(features("     gene            1..4\n                     /note=\"open\n" \
                                   "                     more text\n     CDS             1..4\n"))
      error.message.to_s.should contain("Unterminated quoted value of /note")
      error.line_number.should eq(4)

      at_end = parse_error(features("     gene            1..4\n                     /note=\"open\n"))
      at_end.message.to_s.should contain("Unterminated quoted value of /note")
    end

    it "raises for text after a closing quote" do
      error = parse_error(features("     gene            1..4\n                     /note=\"x\" y\n"))
      error.message.to_s.should contain("Unexpected text after the closing quote of /note")
      error.line_number.should eq(4)
    end

    it "raises for a line that is not a qualifier after a closed value" do
      parse_error(features("     gene            1..4\n                     /gene=\"x\"\n                     stray\n"))
        .message.to_s.should contain("Expected a qualifier starting with '/'")
      parse_error(features("     gene            1..4\n                     /pseudo\n                     stray\n"))
        .message.to_s.should contain("Expected a qualifier starting with '/'")
    end

    it "keeps location text the location parser does not support" do
      entry = Bio::GenBank.new(features("     gene            one-of(1,2)..4\n"))
      entry.features.first.position.should eq("one-of(1,2)..4")
      expect_raises(Bio::LocationError) { entry.features.first.locations }
    end

    it "accepts an empty feature table and a key longer than 15 characters" do
      Bio::GenBank.new(features("")).features.should be_empty
      long = Bio::GenBank.new(features("     a_very_long_feature_key 1..4\n")).features.first
      {long.feature, long.position}.should eq({"a_very_long_feature_key", "1..4"})
    end
  end

  describe "other malformed fields" do
    it "raises for a missing or second LOCUS line" do
      error = parse_error("DEFINITION  x\nORIGIN\n//\n")
      error.message.to_s.should contain("Expected a LOCUS line")
      error.line_number.should eq(1)

      error = parse_error("DEFINITION  x\n#{minimal}")
      error.message.to_s.should contain("Expected the entry to start with its LOCUS line")

      error = expect_raises(Bio::ParseError, /Expected one GenBank record, found more/) do
        Bio::GenBank.new(minimal + minimal, lenient: true)
      end
      error.line_number.should eq(5)
    end

    it "raises at a malformed LOCUS line" do
      error = parse_error("LOCUS       X\n//\n")
      error.message.to_s.should contain("Expected 'LOCUS name length bp|aa|rc'")
      error.line_number.should eq(1)
      error.entry_id.should eq("X")
    end

    it "raises for an unreadable REFERENCE line" do
      parse_error(minimal("REFERENCE   one\n")).message.to_s.should contain("Expected a reference number")
      parse_error(minimal("REFERENCE   1  (chapters 1 to 2)\n")).message.to_s
        .should contain(%(Unexpected reference position "chapters 1 to 2"))
    end

    it "raises for a DBLINK item without a database" do
      error = parse_error(minimal("DBLINK      PRJNA1\n"))
      error.message.to_s.should contain(%(Expected 'database: identifier' in DBLINK, found "PRJNA1"))
      error.line_number.should eq(2)
      error.byte_offset.should eq(minimal.index!("ORIGIN"))
    end

    it "raises at a sequence line whose position is wrong or missing" do
      text = minimal(length: 8, residues: "acgt\n        4 acgt")
      error = parse_error(text)
      error.message.to_s.should contain("Sequence line starts at 4, expected 5")
      error.line_number.should eq(4)
      error.byte_offset.should eq(text.index!("        4 acgt") + 8)

      parse_error(minimal(residues: "acgt").sub("        1 acgt", "   acgt")).message.to_s
        .should contain("Expected the position of the first residue")
    end

    it "raises at an invalid sequence byte with its offset" do
      text = minimal(residues: "ac1t")
      error = parse_error(text)
      error.message.to_s.should contain("Invalid sequence character '1'")
      error.byte_offset.should eq(text.index!("ac1t") + 2)
      error.line_number.should eq(3)
    end

    it "raises when the residues do not match the LOCUS length" do
      error = parse_error(minimal(length: 5))
      error.message.to_s.should contain("LOCUS length 5 differs from the 4 residues after ORIGIN")
      error.line_number.should eq(1)
    end

    it "does not check the length of an entry without ORIGIN" do
      Bio::GenBank.new("LOCUS       ASM1                  5000 bp    DNA     linear   CON 01-OCT-2026\n" \
                       "CONTIG      join(A1.1:1..5000)\n//\n").seq.should eq("")
    end

    it "counts CRLF line endings in byte offsets" do
      text = minimal(residues: "ac1t").gsub("\n", "\r\n")
      error = parse_error(text)
      error.byte_offset.should eq(text.index!("ac1t") + 2)
      Bio::GenBank.new(WRAPPED.gsub("\n", "\r\n")).to_biosequence.should eq(Bio::GenBank.new(WRAPPED).to_biosequence)
    end
  end

  describe "lenient mode" do
    it "logs each problem and recovers as documented" do
      text = "LOCUS       LEN1                       5 bp    DNA     linear   SYN 01-OCT-2026 extra\n" \
             "REFERENCE   one\n" \
             "DBLINK      PRJNA1\n" \
             "FEATURES             Location/Qualifiers\n" \
             "                     /orphan=\"x\"\n" \
             "     gene            1..4\n" \
             "          /gene=\"a\"\n" \
             "                     /my gene=\"b\"\n" \
             "                     more of the skipped value\n" \
             "                     /note=\"x\" y\n" \
             "     nolocation\n" \
             "     CDS             1..4\n" \
             "                     /note=\"open\n" \
             "ORIGIN\n" \
             "        1 ac1t\n" \
             "        9 g\n" \
             "//\n"

      Log.capture("bio.genbank") do |logs|
        entry = Bio::GenBank.new(text, lenient: true)

        entry.locus.entry_id.should eq("LEN1")
        entry.locus.date.should eq("01-OCT-2026")
        entry.references.first.embl_gb_record_number.should be_nil
        entry.dblinks.should be_empty
        entry.features.map(&.feature).to_a.should eq(["gene", "CDS"])
        entry.features[0].qualifiers.to_a.should eq([Bio::Feature::Qualifier.new("gene", "a"), Bio::Feature::Qualifier.new("note", "x")])
        entry.features[1]["note"].should eq("open")
        entry.seq.should eq("actg")

        [
          /\AUnexpected word "extra" on the LOCUS line \(format GenBank, line 1, byte 0, entry LEN1\); kept the fields/,
          /\AExpected a reference number .*line 2,.*; ignored the reference line/,
          /\AExpected 'database: identifier' in DBLINK, found "PRJNA1" .*line 3,.*; skipped it/,
          /\ALocation or qualifier before the first feature key .*line 5,.*; skipped the line/,
          /\AExpected a feature key at column 6 .*line 7,.*; read the line as a continuation/,
          /\AInvalid qualifier name "my gene" .*line 8,.*; skipped the qualifier/,
          /\AUnexpected text after the closing quote of \/note .*line 10,.*; ignored the text/,
          /\AFeature nolocation has no location .*line 11,.*; skipped the feature/,
          /\AUnterminated quoted value of \/note .*line 13,.*; ended the value at the end of its feature/,
          /\AInvalid sequence character '1' .*line 15,.*; dropped the byte/,
          /\ASequence line starts at 9, expected 4 .*line 16,.*; ignored the position/,
          /\ALOCUS length 5 differs from the 4 residues after ORIGIN .*line 1,.*; kept the residues/,
        ].each do |pattern|
          logs.next(:warn, pattern)
          logs.entry.exception.should be_a(Bio::ParseError)
        end
        logs.empty
      end
    end

    it "parses well-formed input as strict mode does" do
      Bio::GenBank.new(WRAPPED, lenient: true).to_biosequence.should eq(Bio::GenBank.new(WRAPPED).to_biosequence)
    end
  end

  describe "boundary coordinates" do
    record = Bio::GenBank.new(WRAPPED).to_biosequence

    it "reads features at the first and last residue and across the origin of a circular record" do
      source, gene, cds, origin = record.features.to_a
      record.locations_of(source).spans.map(&.to_range).should eq([0...70])
      record.locations_of(gene).spans.map(&.to_range).should eq([0...10, 19...30, 39...50])
      record.locations_of(cds).spans.map(&.to_range).should eq([19...30, 0...10])
      span = record.locations_of(cds).spans.first
      {span.strand, span.stop_fuzziness}.should eq({Bio::Strand::Reverse, Bio::Span::Fuzziness::After})
      site = record.locations_of(origin).spans.first
      {site.start, site.stop}.should eq({70, 70})
      record.splice(gene).seq.size.should eq(32)
    end

    it "rejects positions past the end of the record" do
      past = Bio::GenBank.new(features("     gene            1..5\n")).to_biosequence
      past.features.first.position.should eq("1..5")
      expect_raises(Bio::LocationError) { past.locations_of(past.features.first) }
    end
  end

  describe "streaming" do
    it "reads multi-record input one entry at a time through Bio::FlatFile" do
      input = IO::Memory.new(WRAPPED + "\n" + File.read(fixture_path("genbank", "SCU49845.gb")) + minimal)
      Bio::FlatFile.open(Bio::GenBank, input) do |file|
        entries = file.to_a
        entries.map(&.entry_id).should eq(["DEMO0001", "SCU49845", "MIN1"])
        entries[1].line_number.should eq(WRAPPED.count('\n') + 2)
        entries[1].byte_offset.should eq(WRAPPED.bytesize + 1)
      end
    end

    it "reports errors with positions in the whole input" do
      bad = minimal(residues: "ac1t")
      input = IO::Memory.new(WRAPPED + bad)
      error = expect_raises(Bio::ParseError) { Bio::FlatFile.open(Bio::GenBank, input, &.to_a) }
      error.line_number.should eq(WRAPPED.count('\n') + 3)
      error.byte_offset.should eq(WRAPPED.bytesize + bad.index!("ac1t") + 2)
    end

    it "gives the same entries at every input chunk size" do
      text = WRAPPED + File.read(fixture_path("genbank", "SCU49845.gb"))
      expected = Bio::FlatFile.open(Bio::GenBank, IO::Memory.new(text), &.map(&.to_biosequence).to_a)
      [1, 7, 80, 4096].each do |chunk|
        Bio::FlatFile.open(Bio::GenBank, ChunkedIO.new(IO::Memory.new(text), chunk), &.map(&.to_biosequence).to_a)
          .should eq(expected)
      end
    end

    it "reads gzip input and an entry with no newline after //" do
      Bio::FlatFile.open(Bio::GenBank, gzip(minimal + minimal.chomp)) do |file|
        file.map(&.seq).to_a.should eq(["acgt", "acgt"])
      end
    end

    it "raises when an entry ends without its terminator, unless lenient" do
      expect_raises(Bio::ParseError, /Entry ends without its terminator/) do
        Bio::FlatFile.open(Bio::GenBank, IO::Memory.new(minimal.rchop("//\n")), &.to_a)
      end
      Bio::FlatFile.open(Bio::GenBank, IO::Memory.new(minimal.rchop("//\n")), lenient: true, &.to_a.size).should eq(1)
    end

    it "reads GenPept files and the fixture files by path" do
      Bio::FlatFile.open(Bio::GenPept, fixture_path("genbank", "CAA35997.gp"), &.map(&.entry_id).to_a)
        .should eq(["CAA35997"])
      Bio::GenBank.open(fixture_path("genbank", "SCU49845.gb"), &.first.accession).should eq("U49845")
    end
  end

  describe "detection" do
    it "detects GenBank and GenPept from the LOCUS unit" do
      detector = Bio::FormatDetector.default
      detector.detect(WRAPPED).should eq("GenBank")
      detector.detect("\n\n" + minimal).should eq("GenBank")
      detector.detect(File.read(fixture_path("genbank", "CAA35997.gp"))).should eq("GenPept")
      detector.detect("LOCUS       ASM1  5000 rc\n").should eq("GenBank")
      expect_raises(Bio::FormatDetectionError) { detector.detect("LOCUS       X\n") }
      expect_raises(Bio::FormatDetectionError) { detector.detect("DEFINITION  x\nLOCUS       X 10 bp\n") }
    end

    it "reads detected input with the matching class" do
      Bio::FlatFile.auto(fixture_path("genbank", "SCU49845.gb")) do |file|
        entry = file.first
        entry.should be_a(Bio::GenBank)
        entry.to_biosequence.entry_id.should eq("SCU49845")
      end
      Bio::FlatFile.auto(gzip(File.read(fixture_path("genbank", "CAA35997.gp")))) do |file|
        file.first.should be_a(Bio::GenPept)
      end
      Bio::FlatFile.detect(fixture_path("genbank", "CAA35997.gp")).should eq("GenPept")
    end
  end
end
