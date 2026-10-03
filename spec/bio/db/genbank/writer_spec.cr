require "../../../spec_helper"

private alias Qualifier = Bio::Feature::Qualifier

private def write(record : Bio::Sequence) : String
  io = IO::Memory.new
  Bio::GenBank::Writer.new(io) << record
  io.to_s
end

private def reread(record : Bio::Sequence) : Bio::Sequence
  text = write(record)
  (record.molecule_type == "protein" ? Bio::GenPept.new(text) : Bio::GenBank.new(text)).to_biosequence
end

private def demo(**fields) : Bio::Sequence
  Bio::Sequence.new("acgtacgtac", entry_id: "DEMO1").copy_with(**fields)
end

private def with_feature(feature : Bio::Feature) : Bio::Sequence
  demo(features: [feature])
end

private def lines_of(text : String, key : String) : Array(String)
  text.lines.skip_while { |line| !line.starts_with?("     #{key}") }.skip(1)
    .take_while(&.starts_with?(" " * 21))
end

describe Bio::GenBank::Writer do
  it "writes every field in GenBank layout" do
    record = Bio::Sequence.new("acgtacgtac" * 7, entry_id: "DEMO1",
      definition: "Synthetic construct for writer tests.", topology: :circular, molecule_type: "DNA",
      strandedness: :double, division: "SYN", date_modified: "01-OCT-2026", primary_accession: "DEMO1",
      secondary_accessions: ["DEMO2"], sequence_version: 3,
      other_seqids: [Bio::Sequence::DBLink.new("GI", "123")],
      dblinks: [Bio::Sequence::DBLink.new("BioProject", "PRJNA1"),
                Bio::Sequence::DBLink.new("Sequence Read Archive", "SRR1"),
                Bio::Sequence::DBLink.new("Sequence Read Archive", "SRR2")],
      keywords: ["alpha", "beta"], species: "synthetic construct",
      classification: ["other sequences", "artificial sequences"],
      references: [Bio::Reference.new(authors: ["Doe, J.", "Roe, R."], title: "A title",
        journal: "J. Demo", volume: "1", issue: "2", pages: "3-4", year: 2026, medline: "11", pubmed: "22",
        embl_gb_record_number: 1, sequence_position: "1-70", comments: ["A remark."])],
      comments: "First line.\n  Indented line.",
      features: [Bio::Feature.new("source", "1..70", [Qualifier.new("organism", "synthetic construct")]),
                 Bio::Feature.new("gene", "complement(1..9)", [Qualifier.new("gene", "x"), Qualifier.new("pseudo")])])

    write(record).should eq(<<-TEXT)
      LOCUS       DEMO1                     70 bp ds-DNA     circular SYN 01-OCT-2026
      DEFINITION  Synthetic construct for writer tests.
      ACCESSION   DEMO1 DEMO2
      VERSION     DEMO1.3  GI:123
      DBLINK      BioProject: PRJNA1
                  Sequence Read Archive: SRR1, SRR2
      KEYWORDS    alpha; beta.
      SOURCE      synthetic construct
        ORGANISM  synthetic construct
                  other sequences; artificial sequences.
      REFERENCE   1  (bases 1 to 70)
        AUTHORS   Doe,J. and Roe,R.
        TITLE     A title
        JOURNAL   J. Demo 1 (2), 3-4 (2026)
        MEDLINE   11
         PUBMED   22
        REMARK    A remark.
      COMMENT     First line.
                    Indented line.
      FEATURES             Location/Qualifiers
           source          1..70
                           /organism="synthetic construct"
           gene            complement(1..9)
                           /gene="x"
                           /pseudo
      ORIGIN
              1 acgtacgtac acgtacgtac acgtacgtac acgtacgtac acgtacgtac acgtacgtac
             61 acgtacgtac
      //

      TEXT
  end

  it "writes a minimal record" do
    write(Bio::Sequence.new("", entry_id: "E")).should eq(<<-TEXT)
      LOCUS       E                          0 bp            linear
      KEYWORDS    .
      FEATURES             Location/Qualifiers
      ORIGIN
      //

      TEXT
  end

  it "writes a protein record as GenPept" do
    text = write(Bio::Sequence.new("MKV", entry_id: "P1", molecule_type: "protein", primary_accession: "P1",
      references: [Bio::Reference.new(journal: "Unpublished", sequence_position: "1-3")]))
    text.lines.first.should eq("LOCUS       P1                         3 aa            linear")
    text.should contain("REFERENCE   1  (residues 1 to 3)\n")
    Bio::FormatDetector.default.detect(text).should eq("GenPept")
    Bio::GenPept.new(text).to_biosequence.molecule_type.should eq("protein")
  end

  it "keeps lines within 79 columns and wraps text fields at spaces" do
    record = demo(definition: "word " * 40, keywords: ["keyword number 1"] * 12,
      classification: ["group"] * 30, species: "x",
      references: [Bio::Reference.new(authors: ["Author1, A."] * 20, title: "title " * 30)])
    text = write(record)
    text.lines.max_of(&.size).should be <= 79
    reread(record).definition.should eq(("word " * 40).strip)
    reread(record).should eq(Bio::GenBank.new(text).to_biosequence)
  end

  describe "qualifier wrapping" do
    it "wraps quoted text at single spaces" do
      note = "alpha beta  gamma " * 6 + "end"
      text = write(with_feature(Bio::Feature.new("gene", "1..9", [Qualifier.new("note", note)])))
      lines = lines_of(text, "gene")
      lines.size.should be > 1
      lines.all? { |line| line.size <= 79 }.should be_true
      lines.none? { |line| line.ends_with?(' ') || line[21] == ' ' }.should be_true
      Bio::GenBank.new(text).features.first["note"].should eq(note)
    end

    it "writes a word longer than a line whole, so it reads back unchanged" do
      url = "https://example.org/" + "a" * 80
      text = write(with_feature(Bio::Feature.new("gene", "1..9", [Qualifier.new("note", "see #{url} here")])))
      lines_of(text, "gene").should eq([%(                     /note="see), "                     #{url}",
                                        %(                     here")])
      Bio::GenBank.new(text).features.first["note"].should eq("see #{url} here")
    end

    it "breaks /translation at the line width" do
      protein = "MKV" * 40
      text = write(with_feature(Bio::Feature.new("CDS", "1..9", [Qualifier.new("translation", protein)])))
      lines = lines_of(text, "CDS")
      lines.map(&.size).should eq([79, 79, 21 + 120 - 44 - 58 + 1])
      Bio::GenBank.new(text).features.first["translation"].should eq(protein)
    end

    it "breaks unquoted values after a comma and never before a '/'" do
      value = "(pos:complement(1000..1002),aa:TERM)," * 3 + "x/y/z/" * 10
      text = write(with_feature(Bio::Feature.new("CDS", "1..9", [Qualifier.new("transl_except", value)])))
      lines = lines_of(text, "CDS")
      lines.first.should end_with(",")
      lines.skip(1).none?(&.lstrip.starts_with?('/')).should be_true
      Bio::GenBank.new(text).features.first.qualifiers.first.should eq(Qualifier.new("transl_except", value))
    end

    it "keeps a long qualifier name on its first line" do
      name = "n" * 70
      text = write(with_feature(Bio::Feature.new("gene", "1..9", [Qualifier.new(name, "v", quoted: false)])))
      Bio::GenBank.new(text).features.first.qualifiers.first.should eq(Qualifier.new(name, "v", quoted: false))
    end

    it "wraps locations after commas" do
      position = "join(" + (0...20).map { |index| "#{index * 10 + 1}..#{index * 10 + 5}" }.join(",") + ")"
      text = write(with_feature(Bio::Feature.new("CDS", position)))
      text.lines.find!(&.starts_with?("     CDS")).should end_with(",")
      Bio::GenBank.new(text).features.first.position.should eq(position)
    end

    it "removes spaces from a position, as a reader does" do
      text = write(with_feature(Bio::Feature.new("CDS", "join(1..2, 4..5)")))
      Bio::GenBank.new(text).features.first.position.should eq("join(1..2,4..5)")
    end
  end

  describe "other fields" do
    it "maps molecule types that are not a LOCUS word as BioRuby does" do
      reread(demo(molecule_type: "genomic DNA")).molecule_type.should eq("DNA")
      reread(demo(molecule_type: "transcribed rna")).molecule_type.should eq("RNA")
      reread(demo(molecule_type: "other")).molecule_type.should eq("NA")
      reread(demo(molecule_type: "mRNA")).molecule_type.should eq("mRNA")
    end

    it "wraps a long DBLINK item after its commas" do
      links = (1..30).map { |index| Bio::Sequence::DBLink.new("Sequence Read Archive", "SRR#{index.to_s.rjust(8, '0')}") }
      text = write(demo(dblinks: links))
      text.lines.count(&.starts_with?("            SRR")).should be > 0
      reread(demo(dblinks: links)).dblinks.to_a.should eq(links)
    end

    it "numbers references without a number by position" do
      reread(demo(references: [Bio::Reference.new(title: "a"), Bio::Reference.new(title: "b")]))
        .references.map(&.embl_gb_record_number).to_a.should eq([1, 2])
    end

    it "writes the classification of a species without one as ." do
      text = write(demo(species: "x"))
      text.should contain("  ORGANISM  x\n            .\n")
      reread(demo(species: "x")).classification.should be_empty
    end
  end

  describe "records that cannot be written" do
    {
      "no entry_id"                    => Bio::Sequence.new("acgt"),
      "an entry_id with whitespace"    => demo(entry_id: "a b"),
      "a residue that is not a letter" => demo(seq: "ac1t"),
      "a bad division"                 => demo(division: "plant"),
      "a bad date"                     => demo(date_modified: "2026-10-01"),
      "secondary accessions only"      => demo(secondary_accessions: ["X2"]),
      "a GI without an accession"      => demo(other_seqids: [Bio::Sequence::DBLink.new("GI", "1")]),
      "an accession with whitespace"   => demo(primary_accession: "X 1"),
      "an empty keyword"               => demo(keywords: [""]),
      "a keyword with ';'"             => demo(keywords: ["a;b"]),
      "a classification only"          => demo(classification: ["x"]),
      "a classification group with ;"  => demo(species: "x", classification: ["a;b"]),
      "a DBLINK database with ':'"     => demo(dblinks: [Bio::Sequence::DBLink.new("a:b", "1")]),
      "a DBLINK id with ','"           => demo(dblinks: [Bio::Sequence::DBLink.new("a", "1,2")]),
      "a reference position with ';'"  => demo(references: [Bio::Reference.new(sequence_position: "1-2; 3-4")]),
      "an empty feature key"           => with_feature(Bio::Feature.new("", "1..2")),
      "a feature key over 15"          => with_feature(Bio::Feature.new("k" * 16, "1..2")),
      "a feature key with whitespace"  => with_feature(Bio::Feature.new("a b", "1..2")),
      "an empty position"              => with_feature(Bio::Feature.new("gene", " ")),
      "a position with a line break"   => with_feature(Bio::Feature.new("gene", "join(1..2,\n3..4)")),
      "an empty qualifier name"        => with_feature(Bio::Feature.new("gene", "1..2", [Qualifier.new("", "x")])),
      "a qualifier name with '='"      => with_feature(Bio::Feature.new("gene", "1..2", [Qualifier.new("a=b", "x")])),
      "a qualifier name with '/'"      => with_feature(Bio::Feature.new("gene", "1..2", [Qualifier.new("a/b", "x")])),
      "an unquoted value with a space" => with_feature(Bio::Feature.new("gene", "1..2", [Qualifier.new("a", "x y", quoted: false)])),
      "an unquoted value with '\"'"    => with_feature(Bio::Feature.new("gene", "1..2", [Qualifier.new("a", %(x"), quoted: false)])),
      "a value with a line break"      => with_feature(Bio::Feature.new("gene", "1..2", [Qualifier.new("note", "a\nb")])),
      "a value with a control char"    => with_feature(Bio::Feature.new("gene", "1..2", [Qualifier.new("note", "a\u0007b")])),
      "a /translation with a space"    => with_feature(Bio::Feature.new("CDS", "1..2", [Qualifier.new("translation", "M K")])),
    }.each do |description, record|
      it "raises ArgumentError for #{description}, writing nothing" do
        io = IO::Memory.new
        expect_raises(ArgumentError, /Cannot write GenBank record/) { Bio::GenBank::Writer.new(io) << record }
        io.size.should eq(0)
        expect_raises(ArgumentError) { record.output(:genbank) }
      end
    end
  end

  describe "output format" do
    it "writes the same bytes as the writer" do
      record = Bio::GenBank.new(File.read(fixture_path("genbank", "SCU49845.gb"))).to_biosequence
      record.output(:genbank).should eq(write(record))
      record.output(Bio::GenBank::Formatter.new).should eq(write(record))
      record.to_genbank.should eq(write(record))
      Bio::Sequence::Format.names.should contain("genbank")
    end

    it "converts a Bio::DB entry" do
      entry = Bio::GenBank.new(File.read(fixture_path("genbank", "SCU49845.gb")))
      io = IO::Memory.new
      Bio::GenBank::Writer.new(io) << entry
      io.to_s.should eq(write(entry.to_biosequence))
      entry.output(:genbank).should eq(io.to_s)
    end

    it "writes files by path" do
      path = File.tempname("genbank", ".gb")
      begin
        Bio::GenBank::Writer.open(path) { |writer| writer << demo << demo(entry_id: "DEMO2") }
        Bio::FlatFile.open(Bio::GenBank, path, &.map(&.entry_id).to_a).should eq(["DEMO1", "DEMO2"])
      ensure
        File.delete?(path)
      end
    end
  end
end
