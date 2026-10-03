require "../../../spec_helper"

private alias Qualifier = Bio::Feature::Qualifier

private def write(record : Bio::Sequence) : String
  io = IO::Memory.new
  Bio::EMBL::Writer.new(io) << record
  io.to_s
end

private def reread(record : Bio::Sequence) : Bio::Sequence
  Bio::EMBL.new(write(record)).to_biosequence
end

private def demo(**fields) : Bio::Sequence
  Bio::Sequence.new("acgtacgtac", entry_id: "DEMO1").copy_with(**fields)
end

describe Bio::EMBL::Writer do
  it "writes every field in EMBL layout" do
    record = Bio::Sequence.new("acgtacgtac" * 7, entry_id: "DEMO1",
      definition: "Synthetic construct for writer tests.", topology: :circular, molecule_type: "genomic DNA",
      data_class: "STD", division: "SYN", date_created: "01-JAN-2026", release_created: "150",
      date_modified: "01-OCT-2026", release_modified: "160", entry_version: 7, primary_accession: "DEMO1",
      secondary_accessions: ["DEMO2"], sequence_version: 3, keywords: ["alpha", "beta"],
      species: "synthetic construct", classification: ["other sequences", "artificial sequences"],
      organelle: "Plasmid pDemo1", comments: "Line one.\n  Indented.\n\nAfter an empty line.",
      dblinks: [Bio::Sequence::DBLink.new("MD5", "0123"), Bio::Sequence::DBLink.new("RFAM", "RF1", ["5S", "x"])],
      references: [Bio::Reference.new(authors: ["Doe, J.", "van der Berg, A. B.", "Demo Consortium"],
        title: "A title", journal: "J. Demo", volume: "12", issue: "3", pages: "45-67", year: 2026,
        doi: "10.1000/demo", pubmed: "123", medline: "456", embl_gb_record_number: 4,
        sequence_position: "1-70", comments: ["A remark."])],
      features: [Bio::Feature.new("source", "1..70", [Qualifier.new("organism", "synthetic construct")]),
                 Bio::Feature.new("CDS", "1..9", [Qualifier.new("codon_start", "1"), Qualifier.new("pseudo")])])

    write(record).should eq(<<-TEXT)
      ID   DEMO1; SV 3; circular; genomic DNA; STD; SYN; 70 BP.
      XX
      AC   DEMO1; DEMO2;
      XX
      DT   01-JAN-2026 (Rel. 150, Created)
      DT   01-OCT-2026 (Rel. 160, Last updated, Version 7)
      XX
      DE   Synthetic construct for writer tests.
      XX
      KW   alpha; beta.
      XX
      OS   synthetic construct
      OC   other sequences; artificial sequences.
      OG   Plasmid pDemo1
      XX
      RN   [4]
      RC   A remark.
      RP   1-70
      RX   DOI; 10.1000/demo.
      RX   PUBMED; 123.
      RX   MEDLINE; 456.
      RG   Demo Consortium
      RA   Doe J., van der Berg A.B.;
      RT   "A title";
      RL   J. Demo 12(3):45-67(2026).
      XX
      DR   MD5; 0123.
      DR   RFAM; RF1; 5S; x.
      XX
      CC   Line one.
      CC     Indented.
      CC
      CC   After an empty line.
      XX
      FH   Key             Location/Qualifiers
      FH
      FT   source          1..70
      FT                   /organism="synthetic construct"
      FT   CDS             1..9
      FT                   /codon_start=1
      FT                   /pseudo
      XX
      SQ   Sequence 70 BP; 21 A; 21 C; 14 G; 14 T; 0 other;
           acgtacgtac acgtacgtac acgtacgtac acgtacgtac acgtacgtac acgtacgtac        60
           acgtacgtac                                                               70
      //

      TEXT
  end

  it "writes XXX for unknown ID fields and leaves out empty groups" do
    write(Bio::Sequence.new("", entry_id: "E1")).should eq(<<-TEXT)
      ID   E1; XXX; linear; XXX; XXX; XXX; 0 BP.
      XX
      KW   .
      XX
      SQ   Sequence 0 BP; 0 A; 0 C; 0 G; 0 T; 0 other;
      //

      TEXT
    reread(Bio::Sequence.new("", entry_id: "E1")).should eq(Bio::Sequence.new("", entry_id: "E1", id_namespace: "EMBL"))
  end

  it "counts u as T, other symbols as other, and keeps the residue case" do
    text = write(demo(seq: "ACGUNacgu*-"))
    text.should contain("SQ   Sequence 11 BP; 2 A; 2 C; 2 G; 2 T; 3 other;\n     ACGUNacgu* -")
    reread(demo(seq: "ACGUNacgu*-")).seq.should eq("ACGUNacgu*-")
  end

  it "writes DT lines without a release or version" do
    text = write(demo(date_created: "01-JAN-2026", date_modified: "02-JAN-2026"))
    text.should contain("DT   01-JAN-2026 (Created)\nDT   02-JAN-2026 (Last updated)\n")
    write(demo(date_modified: "02-JAN-2026", entry_version: 2)).should contain("DT   02-JAN-2026 (Last updated, Version 2)\n")
  end

  it "wraps text at spaces within 80 columns and keeps long words whole" do
    record = demo(definition: ("word " * 40).strip, keywords: ["k" * 30, "l" * 30, "m" * 30],
      classification: ["group"] * 30, species: "species",
      features: [Bio::Feature.new("misc_feature", "1..10", [Qualifier.new("note", ("note " * 30).strip),
                                                            Qualifier.new("note", "u" * 100)])])
    text = write(record)
    text.lines.reject(&.includes?("u" * 100)).max_of(&.size).should be <= 80
    text.lines.count(&.starts_with?("DE   ")).should eq(3)
    text.should contain("FT                   /note=\"#{"u" * 100}\"")
    reread(record).features.should eq(record.features)
    reread(record).definition.should eq(record.definition)
  end

  it "writes consortia at the end of the author list as RG lines" do
    authors = ["Doe, J.", "Anonymous", "Roe, R.", "First Consortium", "Second Consortium"]
    text = write(demo(references: [Bio::Reference.new(authors: authors)]))
    text.should contain("RG   First Consortium\nRG   Second Consortium\nRA   Doe J., Anonymous, Roe R.;\nRT   ;\n")
    reread(demo(references: [Bio::Reference.new(authors: authors)])).references.first.authors.to_a.should eq(authors)
  end

  it "numbers references without a number by position" do
    text = write(demo(references: [Bio::Reference.new(journal: "A"), Bio::Reference.new(journal: "B")]))
    text.should contain("RN   [1]\nRT   ;\nRL   A\nXX\nRN   [2]\n")
  end

  it "matches the registered output format and Bio::Sequence#to_embl" do
    record = demo(definition: "x")
    record.output(:embl).should eq(write(record))
    record.to_embl.should eq(write(record))
    Bio::Sequence::Format.names.should contain("embl")
  end

  it "writes parsed entries through Bio::DB" do
    entry = Bio::EMBL.new(File.read(fixture_path("embl", "AB090716.embl.rel89")))
    String.build { |io| Bio::EMBL::Writer.new(io) << entry }.should eq(entry.to_biosequence.to_embl)
  end

  describe "records that cannot be written" do
    {
      "no entry_id"                          => Bio::Sequence.new("acgt"),
      "an entry_id with a space"             => demo(entry_id: "A B"),
      "an entry_id with ';'"                 => demo(entry_id: "A;B"),
      "an invalid residue"                   => demo(seq: "ac1t"),
      "a molecule_type with ';'"             => demo(molecule_type: "DNA; RNA"),
      "a padded molecule_type"               => demo(molecule_type: " DNA"),
      "a data_class with a space"            => demo(data_class: "S TD"),
      "a division with ';'"                  => demo(division: "P;RO"),
      "a malformed date_created"             => demo(date_created: "2026-01-01"),
      "a release with a comma"               => demo(date_created: "01-JAN-2026", release_created: "1,2"),
      "a release_created without its date"   => demo(release_created: "1"),
      "a release_modified without its date"  => demo(release_modified: "1"),
      "an entry_version without its date"    => demo(entry_version: 1),
      "secondary accessions without primary" => demo(secondary_accessions: ["X"]),
      "an accession with ';'"                => demo(primary_accession: "A;B"),
      "a keyword with ';'"                   => demo(keywords: ["a;b"]),
      "an empty classification group"        => demo(classification: [""]),
      "a DR identifier with ';'"             => demo(dblinks: [Bio::Sequence::DBLink.new("DB", "a;b")]),
      "a DR secondary with a line break"     => demo(dblinks: [Bio::Sequence::DBLink.new("DB", "a", ["x\ny"])]),
      "an author with ';'"                   => demo(references: [Bio::Reference.new(authors: ["Doe; J.", "Roe, R."])]),
      "a spaced author before a person"      => demo(references: [Bio::Reference.new(authors: ["A Consortium", "Doe, J."])]),
      "an author with two commas"            => demo(references: [Bio::Reference.new(authors: ["Doe, Jr, J."])]),
      "a DOI ending in '.'"                  => demo(references: [Bio::Reference.new(doi: "10.1/x.")]),
      "a PubMed ID with a space"             => demo(references: [Bio::Reference.new(pubmed: "1 2")]),
      "a feature key with a space"           => demo(features: [Bio::Feature.new("my key", "1..2")]),
      "an unquoted value with a space"       => demo(features: [Bio::Feature.new("gene", "1..2", [Qualifier.new("x", "a b", quoted: false)])]),
      "a location with a line break"         => demo(features: [Bio::Feature.new("gene", "1..\n2")]),
    }.each do |reason, record|
      it "raises for #{reason} before writing anything" do
        io = IO::Memory.new
        expect_raises(ArgumentError, /Cannot write EMBL record/) { Bio::EMBL::Writer.new(io) << record }
        io.size.should eq(0)
      end
    end
  end
end
