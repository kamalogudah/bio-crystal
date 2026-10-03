require "compress/gzip"
require "log/spec"
require "../../../spec_helper"

# Original test records; not upstream data.

private HEADER = "##gff-version 3\n"

# Reads every record of *text*, a GFF3 body without the version line.
private def records(body : String, *, lenient : Bool = false) : Array(Bio::GFF3::Record)
  Bio::GFF3::Reader.new(IO::Memory.new(HEADER + body), lenient: lenient).to_a
end

private def one_record(line : String, *, lenient : Bool = false) : Bio::GFF3::Record
  records(line + "\n", lenient: lenient).first
end

# Returns the error raised reading *body* strictly.
private def gff_error(body : String) : Bio::ParseError
  expect_raises(Bio::ParseError) { records(body) }
end

private def row(*columns) : String
  columns.join('\t')
end

describe Bio::GFF3::Reader do
  describe "columns" do
    it "reads the nine columns, converting coordinates to zero-based, half-open" do
      line = row("chr1", "maker", "gene", 1000, 9000, "0.5", "+", ".", "ID=g1;Name=demo")
      gene = one_record(line)

      gene.seqid.should eq("chr1")
      gene.source.should eq("maker")
      gene.type.should eq("gene")
      gene.span.should eq(Bio::Span.from_one_based(1000, 9000))
      gene.span.to_range.should eq(999...9000)
      gene.span.to_one_based.should eq({1000, 9000})
      gene.start.should eq(999)
      gene.stop.should eq(9000)
      gene.size.should eq(8001)
      gene.score.should eq(0.5)
      gene.strand.should eq(Bio::Strand::Forward)
      gene.phase.should be_nil
      gene.attributes.to_a.should eq([Bio::GFF3::Attribute.new("ID", "g1"), Bio::GFF3::Attribute.new("Name", "demo")])
      gene.id.should eq("g1")
      gene.name.should eq("demo")
      gene.line_number.should eq(2)
      gene.byte_offset.should eq(HEADER.bytesize)
    end

    it "reads '.' as an empty source, score, phase, and attribute column" do
      empty = one_record(row("c", ".", "region", 1, 1, ".", ".", ".", "."))

      empty.source.should be_nil
      empty.score.should be_nil
      empty.phase.should be_nil
      empty.attributes.should be_empty
      empty.id.should be_nil
      empty.span.to_range.should eq(0...1)
    end

    it "reads an empty attribute column as no attributes" do
      one_record(row("c", ".", "gene", 1, 2, ".", "+", ".", "")).attributes.should be_empty
    end

    it "reads every strand symbol" do
      {"+" => Bio::Strand::Forward, "-" => Bio::Strand::Reverse,
       "." => Bio::Strand::Unstranded, "?" => Bio::Strand::Unknown}.each do |symbol, strand|
        one_record(row("c", ".", "gene", 1, 2, ".", symbol, ".", ".")).span.strand.should eq(strand)
      end
    end

    it "reads phases 0, 1, and 2, and requires one on a CDS" do
      (0..2).each do |phase|
        one_record(row("c", ".", "CDS", 1, 9, ".", "+", phase, ".")).phase.should eq(phase)
      end
      error = gff_error(row("c", ".", "CDS", 1, 9, ".", "+", ".", "ID=cds1") + "\n")
      error.message.should eq("CDS without a phase (format GFF3, line 2, byte #{HEADER.bytesize + 16}, entry cds1)")
    end

    it "reads scores in any floating-point notation" do
      {"1e-10" => 1e-10, "-3" => -3.0, "42" => 42.0, "0.25" => 0.25, "1.5E+3" => 1500.0}.each do |text, value|
        one_record(row("c", ".", "match", 1, 2, text, "+", ".", ".")).score.should eq(value)
      end
    end

    it "reads coordinates beyond Int32" do
      big = one_record(row("chrUn", ".", "region", 3_000_000_000, 3_000_000_001, ".", "+", ".", "."))
      big.span.to_range.should eq(2_999_999_999_i64...3_000_000_001_i64)
    end

    it "reads a one-base feature" do
      snp = one_record(row("c", ".", "SNV", 7, 7, ".", "+", ".", "."))
      snp.span.size.should eq(1)
      snp.to_feature.position.should eq("7")
    end
  end

  describe "attributes" do
    it "keeps tags in order, repeats included, and splits values at commas" do
      exon = one_record(row("c", ".", "exon", 1, 9, ".", "+", ".", "ID=e1;Parent=t1,t2;Note=a;Parent=t3;Note=b"))

      exon.attributes.map(&.tag).to_a.should eq(%w[ID Parent Note Parent Note])
      exon.attributes[1].values.to_a.should eq(%w[t1 t2])
      exon.parent_ids.should eq(%w[t1 t2 t3])
      exon.values("Note").should eq(%w[a b])
      exon["Note"]?.should eq("a")
      exon["Note"].should eq("a")
      exon["Missing"]?.should be_nil
      expect_raises(KeyError) { exon["Missing"] }
      exon.has_attribute?("Parent").should be_true
      exon.has_attribute?("Alias").should be_false
      exon.to_h.should eq({"ID" => ["e1"], "Parent" => %w[t1 t2 t3], "Note" => %w[a b]})
    end

    it "reads an attribute with an empty value, and skips empty pairs from extra ';'" do
      gene = one_record(row("c", ".", "gene", 1, 9, ".", "+", ".", "ID=g1;;Note=;"))
      gene.attributes.to_a.should eq([Bio::GFF3::Attribute.new("ID", "g1"), Bio::GFF3::Attribute.new("Note", "")])
    end

    it "keeps spaces and '=' inside values" do
      gene = one_record(row("c", ".", "gene", 1, 9, ".", "+", ".", "Note=a = b;Alias= padded "))
      gene["Note"].should eq("a = b")
      gene["Alias"].should eq(" padded ")
    end

    it "reads the reserved attributes" do
      line = row("c", ".", "region", 1, 90, ".", "+", ".",
        "ID=r1;Name=n;Alias=a1,a2;Derives_from=r0;Is_circular=true;Dbxref=EMBL:AA816246,NCBI_gi:10727410;" \
        "Ontology_term=GO:0046703;Gap=M8 D3 M6")
      region = one_record(line)

      region.derives_from_ids.should eq(["r0"])
      region.circular?.should be_true
      region.values("Alias").should eq(%w[a1 a2])
      region.values("Dbxref").should eq(%w[EMBL:AA816246 NCBI_gi:10727410])
      region["Gap"].should eq("M8 D3 M6")
      one_record(row("c", ".", "region", 1, 90, ".", "+", ".", "Is_circular=false")).circular?.should be_false
    end

    it "parses Target values into spans" do
      line = row("c", ".", "match", 1, 9, ".", "+", ".", "Target=EST%2023 5 13 -,prot 1 3")
      match = one_record(line)

      match.values("Target").should eq(["EST 23 5 13 -", "prot 1 3"])
      match.targets.size.should eq(2)
      match.targets[0].target_id.should eq("EST 23")
      match.targets[0].span.should eq(Bio::Span.from_one_based(5, 13, strand: Bio::Strand::Reverse))
      match.targets[1].target_id.should eq("prot")
      match.targets[1].span.should eq(Bio::Span.from_one_based(1, 3, strand: Bio::Strand::Unstranded))
    end
  end

  describe "escaping" do
    it "unescapes every column after splitting it" do
      line = row("chr%3B1", "my%09source", "gene%2Clike", 1, 9, ".", "+", ".",
        "ID=g%3D1;Note%3Dkey=a%2Cb,c%3Bd;Name=100%25%20sure;Alias=%e2%9c%93")
      gene = one_record(line)

      gene.seqid.should eq("chr;1")
      gene.source.should eq("my\tsource")
      gene.type.should eq("gene,like")
      gene.id.should eq("g=1")
      gene.attributes[1].tag.should eq("Note=key")
      gene.attributes[1].values.to_a.should eq(["a,b", "c;d"])
      gene.name.should eq("100% sure")
      gene["Alias"].should eq("✓")
    end

    it "unescapes text with Bio::GFF3.unescape" do
      Bio::GFF3.unescape("A%3EB%09C%3D100%25%3Bd%3De%2Cf%2Cg%20h").should eq("A>B\tC=100%;d=e,f,g h")
      Bio::GFF3.unescape("no escapes").should eq("no escapes")
      expect_raises(ArgumentError, /Invalid escape "%2"/) { Bio::GFF3.unescape("50%2") }
      expect_raises(ArgumentError, /Invalid escape "%zz"/) { Bio::GFF3.unescape("%zz") }
      expect_raises(ArgumentError, /valid UTF-8/) { Bio::GFF3.unescape("%FF") }
    end
  end

  describe "directives and comments" do
    it "keeps the version, sequence regions, and other directives" do
      text = "##gff-version 3.1.26\n" \
             "##sequence-region chr%201 1 5000\n" \
             "##feature-ontology https://example.org/so.obo\n" \
             "# a comment\n" \
             "#!genome-build demo 1.0\n" \
             "##sequence-region chr2 10 20\n" \
             "##\n" \
             "##species https://example.org/taxon?id=6239\n" +
             row("chr2", ".", "gene", 10, 20, ".", "+", ".", "ID=g1") + "\n"
      reader = Bio::GFF3::Reader.new(IO::Memory.new(text))

      reader.version.should be_nil
      reader.to_a.map(&.id).should eq(["g1"])
      reader.version.should eq("3.1.26")
      reader.sequence_regions.should eq([
        Bio::GFF3::SequenceRegion.new("chr 1", Bio::Span.from_one_based(1, 5000)),
        Bio::GFF3::SequenceRegion.new("chr2", Bio::Span.new(9, 20)),
      ])
      reader.directives.should eq([
        Bio::GFF3::Directive.new("feature-ontology", "https://example.org/so.obo"),
        Bio::GFF3::Directive.new("species", "https://example.org/taxon?id=6239"),
      ])
      reader.annotation_done?.should be_true
    end

    it "keeps directives read so far while streaming" do
      text = HEADER + "##sequence-region a 1 9\n" + row("a", ".", "gene", 1, 9, ".", "+", ".", ".") + "\n" +
             "##sequence-region b 1 9\n" + row("b", ".", "gene", 1, 9, ".", "+", ".", ".") + "\n"
      reader = Bio::GFF3::Reader.new(IO::Memory.new(text))

      reader.next.as(Bio::GFF3::Record).seqid.should eq("a")
      reader.sequence_regions.map(&.seqid).should eq(["a"])
      reader.next.as(Bio::GFF3::Record).seqid.should eq("b")
      reader.sequence_regions.map(&.seqid).should eq(["a", "b"])
    end

    it "skips blank lines, comments, and ### between records" do
      body = "\n# note\n" + row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=a") + "\n###\n  \n" +
             row("c", ".", "gene", 3, 4, ".", "+", ".", "ID=b") + "\n###\n"
      records(body).map(&.id).should eq(["a", "b"])
    end

    it "reads nothing from empty or blank input" do
      Bio::GFF3::Reader.new(IO::Memory.new("")).to_a.should be_empty
      Bio::GFF3::Reader.new(IO::Memory.new("\n \n")).to_a.should be_empty
      Bio::GFF3::Reader.new(IO::Memory.new(HEADER)).to_a.should be_empty
    end
  end

  describe "line endings and buffering" do
    it "accepts CRLF and a last line without a line break" do
      first = row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=a") + "\r\n"
      text = "##gff-version 3\r\n" + first + row("c", ".", "gene", 3, 4, ".", "-", ".", "ID=b")
      genes = Bio::GFF3::Reader.new(IO::Memory.new(text)).to_a

      genes.map(&.id).should eq(["a", "b"])
      genes.map(&.line_number).should eq([2, 3])
      genes.map(&.byte_offset).should eq([17, 17 + first.bytesize])
      genes[1].strand.should eq(Bio::Strand::Reverse)
    end

    it "reads the same records at every input chunk size" do
      text = HEADER + "##sequence-region c 1 99\n" +
             (1..20).join { |index| row("c", "src", "exon", index, index + 9, ".", "+", ".", "ID=e#{index};Note=x%3By") + "\n" } +
             "##FASTA\n>c\n#{"ACGT" * 30}\n"
      expected = Bio::GFF3::Reader.new(IO::Memory.new(text)).to_a

      [1, 2, 3, 7, 64].each do |size|
        reader = Bio::GFF3::Reader.new(ChunkedIO.new(IO::Memory.new(text), size))
        found = reader.to_a
        found.should eq(expected)
        found.map(&.byte_offset).should eq(expected.map(&.byte_offset))
        reader.sequences.to_a.map(&.seq).should eq(["ACGT" * 30])
      end
    end

    it "keeps records valid after the reader moves on" do
      reader = Bio::GFF3::Reader.new(IO::Memory.new(HEADER + row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=first") + "\n" +
                                                    row("d", ".", "mRNA", 5, 9, ".", "-", ".", "ID=second") + "\n"))
      first = reader.next.as(Bio::GFF3::Record)
      reader.next
      first.seqid.should eq("c")
      first.id.should eq("first")
      expect_raises(Exception) { first.attributes[0] = Bio::GFF3::Attribute.new("x", "y") }
    end

    it "reads gzip input, and opens paths" do
      text = HEADER + row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=z") + "\n"
      compressed = IO::Memory.new
      Compress::Gzip::Writer.open(compressed) { |gzip| gzip << text }
      Bio::GFF3::Reader.new(IO::Memory.new(compressed.to_slice)).to_a.map(&.id).should eq(["z"])

      File.tempfile("demo", ".gff3.gz") do |file|
        file.write(compressed.to_slice)
        file.close
        Bio::GFF3::Reader.open(file.path) { |reader| reader.to_a.map(&.id) }.should eq(["z"])
      ensure
        file.delete
      end
    end

    it "closes only what it owns" do
      io = IO::Memory.new(HEADER)
      reader = Bio::GFF3::Reader.new(io)
      reader.close
      reader.closed?.should be_true
      io.closed?.should be_false
      expect_raises(IO::Error, /Closed/) { reader.next }

      Bio::GFF3::Reader.new(io, sync_close: true).close
      io.closed?.should be_true
    end

    it "limits the length of one line" do
      text = HEADER + row("c", ".", "gene", 1, 2, ".", "+", ".", "Note=#{"x" * 200}") + "\n"
      {false, true}.each do |lenient|
        reader = Bio::GFF3::Reader.new(IO::Memory.new(text), lenient: lenient, max_line_size: 100)
        error = expect_raises(Bio::ParseError) { reader.to_a }
        error.message.should eq("Line exceeds max_line_size (100 bytes) (format GFF3, line 2, byte 16)")
      end
      expect_raises(ArgumentError) { Bio::GFF3::Reader.new(IO::Memory.new(text), max_line_size: 0) }
    end
  end

  describe "errors" do
    it "requires ##gff-version 3 first" do
      error = expect_raises(Bio::ParseError) do
        Bio::GFF3::Reader.new(IO::Memory.new(row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=a") + "\n")).to_a
      end
      error.message.should eq("Expected ##gff-version 3 as the first line (format GFF3, line 1, byte 0, entry a)")
    end

    it "rejects other GFF versions in both modes" do
      {false, true}.each do |lenient|
        error = expect_raises(Bio::ParseError) do
          Bio::GFF3::Reader.new(IO::Memory.new("##gff-version 2\nc\t.\tgene\t1\t2\t.\t+\t.\tID a\n"), lenient: lenient).to_a
        end
        error.message.should eq(%(Unsupported GFF version "2": only GFF3 is read (GFF2 and GTF are not supported) ) +
                                "(format GFF3, line 1, byte 2)")
      end
    end

    it "reports each malformed column at its line, byte, and entry ID" do
      base = HEADER.bytesize
      {
        row("c", ".", "gene", 1, 2, ".", "+", ".")                          => "Expected 9 tab-separated columns, found 8 (format GFF3, line 2, byte #{base + 18})",
        row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=a", "extra")         => "Expected 9 tab-separated columns, found 10 (format GFF3, line 2, byte #{base + 24}, entry a)",
        "c gene 1 2"                                                        => "Expected 9 tab-separated columns, found 1 (format GFF3, line 2, byte #{base + 10})",
        row(".", ".", "gene", 1, 2, ".", "+", ".", "ID=a")                  => "Missing seqid (format GFF3, line 2, byte #{base}, entry a)",
        row("c", ".", "", 1, 2, ".", "+", ".", "ID=a")                      => "Missing type (format GFF3, line 2, byte #{base + 4}, entry a)",
        row("c", ".", "gene", 0, 2, ".", "+", ".", "ID=a")                  => %(Invalid start "0": expected a positive integer (format GFF3, line 2, byte #{base + 9}, entry a)),
        row("c", ".", "gene", 1, "2x", ".", "+", ".", "ID=a")               => %(Invalid end "2x": expected a positive integer (format GFF3, line 2, byte #{base + 11}, entry a)),
        row("c", ".", "gene", 1, "99999999999999999999", ".", "+", ".", "") => %(Invalid end "99999999999999999999": expected a positive integer (format GFF3, line 2, byte #{base + 11})),
        row("c", ".", "gene", 5, 2, ".", "+", ".", "ID=a")                  => "Start 5 is after end 2 (format GFF3, line 2, byte #{base + 9}, entry a)",
        row("c", ".", "gene", 1, 2, "high", "+", ".", "ID=a")               => %(Invalid score "high" (format GFF3, line 2, byte #{base + 13}, entry a)),
        row("c", ".", "gene", 1, 2, "nan", "+", ".", "ID=a")                => %(Invalid score "nan" (format GFF3, line 2, byte #{base + 13}, entry a)),
        row("c", ".", "gene", 1, 2, ".", "x", ".", "ID=a")                  => %(Invalid strand "x": expected +, -, ., or ? (format GFF3, line 2, byte #{base + 15}, entry a)),
        row("c", ".", "CDS", 1, 2, ".", "+", "3", "ID=a")                   => %(Invalid phase "3": expected 0, 1, 2, or . (format GFF3, line 2, byte #{base + 16}, entry a)),
        row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=a;Note")             => %(Attribute "Note" has no '=' (format GFF3, line 2, byte #{base + 24}, entry a)),
        row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=a;=x")               => "Attribute without a tag (format GFF3, line 2, byte #{base + 24}, entry a)",
        row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=a;Note=50%")         => %(Invalid escape "%" (format GFF3, line 2, byte #{base + 31}, entry a)),
        row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=a;Note=%C3%28")      => "Text is not valid UTF-8 (format GFF3, line 2, byte #{base + 29}, entry a)",
        row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=a,b")                => "Feature has 2 IDs; GFF3 allows one (format GFF3, line 2, byte #{base + 19}, entry a)",
        row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=a;ID=b")             => "Feature has 2 IDs; GFF3 allows one (format GFF3, line 2, byte #{base + 19}, entry a)",
        row("c", ".", "match", 1, 2, ".", "+", ".", "ID=a;Target=x 5")      => %(Malformed Target "x 5": expected "target_id start end [strand]" (format GFF3, line 2, byte #{base + 20}, entry a)),
        row("c", ".", "match", 1, 2, ".", "+", ".", "ID=a;Target=x 9 5")    => %(Malformed Target "x 9 5": expected "target_id start end [strand]" (format GFF3, line 2, byte #{base + 20}, entry a)),
      }.each do |line, message|
        gff_error(line + "\n").message.should eq(message)
      end
    end

    it "reports invalid UTF-8 in other columns" do
      error = gff_error("c\xFF\t.\tgene\t1\t2\t.\t+\t.\tID=a\n")
      error.message.should eq("Text is not valid UTF-8 (format GFF3, line 2, byte 16, entry a)")
    end

    it "reports malformed sequence regions" do
      ["##sequence-region", "##sequence-region c 1", "##sequence-region c one 9", "##sequence-region c 9 1"].each do |line|
        error = gff_error(line + "\n")
        error.line_number.should eq(2)
        error.byte_offset.should eq(HEADER.bytesize + 2)
        error.format.should eq("GFF3")
      end
    end

    it "gives the line in the whole input after many records" do
      body = (1..50).join { |index| row("c", ".", "gene", index, index, ".", "+", ".", "ID=g#{index}") + "\n" } +
             row("c", ".", "gene", 1, 2, ".", "*", ".", "ID=bad") + "\n"
      error = gff_error(body)
      error.line_number.should eq(52)
      error.entry_id.should eq("bad")
    end
  end

  describe "lenient mode" do
    it "logs each recovery and reads what it can" do
      body = [
        row("c", ".", "gene", 1, 2, ".", "+", "."),
        row("c", ".", "gene", 1, 2, ".", "+", ".", "ID=a", "x"),
        row(".", ".", "gene", 1, 2, ".", "+", ".", "ID=b"),
        row("c", ".", "gene", 5, 2, ".", "+", ".", "ID=c"),
        row("c", ".", "gene", 1, 2, "high", "x", "7", "ID=d;Note;=v;Name=50%;ID=e;Alias=%FF"),
        row("c", ".", "CDS", 1, 2, ".", "-", ".", "ID=f;Target=t 9"),
        "##sequence-region c 9 1",
      ].join('\n') + "\n"

      Log.capture("bio.gff3") do |logs|
        reader = Bio::GFF3::Reader.new(IO::Memory.new(body), lenient: true)
        found = reader.to_a

        found.size.should eq(3)
        found[0].attributes.should be_empty
        found[1].score.should be_nil
        found[1].strand.should eq(Bio::Strand::Unknown)
        found[1].phase.should be_nil
        found[1].attributes.map(&.tag).to_a.should eq(%w[ID Name ID Alias])
        found[1].name.should eq("50%")
        found[1].id.should eq("d")
        found[1]["Alias"].should eq("�")
        found[2].phase.should be_nil
        found[2]["Target"].should eq("t 9")
        found[2].targets.should be_empty
        reader.sequence_regions.should be_empty

        [
          /\AExpected ##gff-version 3 as the first line \(format GFF3, line 1, byte 0\); read on as GFF3/,
          /\AExpected 9 tab-separated columns, found 8 .*line 1,.*; read the line without attributes/,
          /\AExpected 9 tab-separated columns, found 10 .*line 2,.*entry a\); skipped the line/,
          /\AMissing seqid .*line 3,.*; skipped the line/,
          /\AStart 5 is after end 2 .*line 4,.*; skipped the line/,
          /\AInvalid score "high" .*line 5,.*entry d\); read it as '.'/,
          /\AInvalid strand "x": .*; read it as '\?'/,
          /\AInvalid phase "7": .*; read it as '.'/,
          /\AAttribute "Note" has no '=' .*; skipped the attribute/,
          /\AAttribute without a tag .*; skipped the attribute/,
          /\AInvalid escape "%" .*; kept the text as written/,
          /\AText is not valid UTF-8 .*; replaced invalid bytes with U\+FFFD/,
          /\AFeature has 2 IDs; GFF3 allows one .*; kept them; id is the first/,
          /\ACDS without a phase .*line 6,.*entry f\); read it as '.'/,
          /\AMalformed Target "t 9": .*; left it out of targets/,
          /\ASequence region "##sequence-region c 9 1" starts after it ends .*line 7,.*; skipped the directive/,
        ].each do |pattern|
          logs.next(:warn, pattern)
          logs.entry.exception.should be_a(Bio::ParseError)
        end
        logs.empty
      end
    end

    it "reads well-formed input as strict mode does" do
      body = row("c", "s", "CDS", 1, 9, "2.5", "-", "1", "ID=x;Target=t%201 1 9 +;Note=a%3Bb") + "\n###\n"
      records(body, lenient: true).should eq(records(body))
    end
  end

  describe "detection" do
    it "detects GFF3 by its version line" do
      detector = Bio::FormatDetector.default
      detector.detect(HEADER + row("c", ".", "gene", 1, 2, ".", "+", ".", ".")).should eq("GFF3")
      detector.detect("\n##gff-version\t3.1.26\n").should eq("GFF3")
      detector.detect("##gff-version 3").should eq("GFF3")
      expect_raises(Bio::FormatDetectionError) { detector.detect("##gff-version 2\n") }
      expect_raises(Bio::FormatDetectionError) { detector.detect("##gff-version 30\n") }
      expect_raises(Bio::FormatDetectionError) { detector.detect("##gff-version3\n") }
      expect_raises(Bio::FormatDetectionError) { detector.detect("c\t.\tgene\t1\t2\t.\t+\t.\t.\n") }
    end

    it "has no FlatFile entry class" do
      error = expect_raises(Bio::FormatDetectionError) { Bio::FlatFile.auto(IO::Memory.new(HEADER)) }
      error.candidates.should eq(["GFF3"])
    end
  end

  it "streams a large input in bounded memory" do
    records = 300_000_i64
    source = SyntheticGFF3IO.new(records: records)

    GC.collect
    baseline = GC.stats.heap_size
    peak_growth = 0_u64
    count = 0
    reader = Bio::GFF3::Reader.new(source)
    reader.each do |record|
      record.id.should eq("exon#{count}") if count % 50_000 == 0
      count += 1
      if count % 20_000 == 0
        GC.collect
        peak_growth = Math.max(peak_growth, GC.stats.heap_size.to_i64 - baseline.to_i64).to_u64
      end
    end

    count.should eq(records)
    source.bytes_produced.should be > 24 * 1024 * 1024
    peak_growth.should be < 8 * 1024 * 1024
  end
end
