require "../../../spec_helper"

private alias Qualifier = Bio::Feature::Qualifier

private def round_trip(record : Bio::Sequence) : Bio::Sequence
  Bio::EMBL.new(record.to_embl).to_biosequence
end

# A record holding every field the writer preserves, with values that test
# the wrapping and quoting rules.
private def full_record : Bio::Sequence
  Bio::Sequence.new("acgtn" * 30, entry_id: "FULL1", definition: ("A definition " * 8).strip,
    topology: :circular, molecule_type: "genomic RNA", data_class: "STD", division: "SYN",
    date_created: "01-JAN-2026", release_created: "150", date_modified: "01-OCT-2026",
    release_modified: "160", entry_version: 12, primary_accession: "FULL1",
    secondary_accessions: ["FULL2", "FULL3"], sequence_version: 7, id_namespace: "EMBL",
    dblinks: [Bio::Sequence::DBLink.new("MD5", "0123456789abcdef"), Bio::Sequence::DBLink.new("BioSample", "SAMEA1"),
              Bio::Sequence::DBLink.new("RFAM", "RF00001", ["5S_rRNA"])],
    keywords: ["one", "two words", "ends with a dot."], species: "Synthetic construct (demo)",
    classification: ["other sequences", "artificial sequences"], organelle: "Plasmid pDemo1",
    comments: "Line one.\n    Indented line two.\n\n##Structured-START##\nKey :: Value",
    references: [
      Bio::Reference.new(authors: ["Doe, J.", "van der Berg, A.B.", "Roe, R.", "Demo Consortium"],
        title: ("Title " * 15).strip, journal: "J. Demo", volume: "12", issue: "3", pages: "45-67", year: 2026,
        doi: "10.1000/demo.1", medline: "1", pubmed: "2", embl_gb_record_number: 1,
        sequence_position: "1-10, 20-150", comments: [("Remark " * 30).strip]),
      Bio::Reference.new(authors: ["Anonymous"], journal: ("Submitted (01-OCT-2026) Somewhere " * 3).strip,
        embl_gb_record_number: 5),
      Bio::Reference.new(journal: "J. Demo", volume: "1", pages: "7", year: 2025, embl_gb_record_number: 6),
    ],
    features: [
      Bio::Feature.new("source", "1..150", [Qualifier.new("organism", "Synthetic construct"),
                                            Qualifier.new("mol_type", "genomic RNA")]),
      Bio::Feature.new("CDS", "join(" + (1..25).map { |index| "#{index * 5}..#{index * 5 + 2}" }.join(",") + ")", [
        Qualifier.new("codon_start", "2"),
        Qualifier.new("transl_except", "(pos:complement(1..3),aa:TERM)," * 4 + "(pos:4..6,aa:Sec)"),
        Qualifier.new("note", %(He said "hello" and "goodbye" ) * 5),
        Qualifier.new("note", "double  spaces   kept " * 4),
        Qualifier.new("note", " leading and trailing spaces "),
        Qualifier.new("note", ""),
        Qualifier.new("note", "/starts with a slash and " + "/continues " * 8),
        Qualifier.new("note", "x" * 150),
        Qualifier.new("experiment", "unquoted_by_choice", quoted: false),
        Qualifier.new("pseudo"),
        Qualifier.new("translation", "MKV*" * 50),
      ]),
      Bio::Feature.new("misc_feature", "complement(<1..>150)"),
      Bio::Feature.new("misc_feature", "150^1"),
      Bio::Feature.new("misc_feature", "J00194.1:100..202"),
      Bio::Feature.new("misc_feature", "one-of(1,2)..9"),
    ])
end

private def check_fixture_round_trip(name : String) : Nil
  record = Bio::FlatFile.open(Bio::EMBL, fixture_path("embl", name), &.first).to_biosequence
  text = record.to_embl
  again = Bio::EMBL.new(text)

  again.to_biosequence.should eq(record)
  again.to_biosequence.to_embl.should eq(text)
  text.lines.max_of(&.size).should be <= 80
end

describe "EMBL round trips" do
  it "keeps every preserved field of a record" do
    record = full_record
    round_trip(record).should eq(record)
  end

  it "keeps every field read from the fixtures, and writes them stably" do
    check_fixture_round_trip("AB090716.embl")
    check_fixture_round_trip("AB090716.embl.rel89")
  end

  it "keeps feature tables element by element" do
    record = full_record
    back = round_trip(record)
    back.features.size.should eq(record.features.size)
    record.features.zip(back.features) do |written, read|
      read.feature.should eq(written.feature)
      read.position.should eq(written.position)
      read.qualifiers.map { |qualifier| {qualifier.qualifier, qualifier.value, qualifier.quoted?} }
        .should eq(written.qualifiers.map { |qualifier| {qualifier.qualifier, qualifier.value, qualifier.quoted?} })
    end
  end

  it "keeps boundary coordinates parseable after a round trip" do
    back = round_trip(full_record)
    back.locations_of(back.features[2]).spans.map(&.to_range).should eq([0...150])
    site = back.locations_of(back.features[3]).spans.first
    {site.start, site.stop}.should eq({150, 150})
    back.features[4].locations.spans.first.accession.should eq("J00194.1")
  end

  it "joins several DR secondary identifiers and several reference comments into one" do
    record = Bio::Sequence.new("acgt", entry_id: "X1",
      dblinks: [Bio::Sequence::DBLink.new("RFAM", "RF1", ["a", "b"])],
      references: [Bio::Reference.new(journal: "J", comments: ["one", "two"])])
    back = round_trip(record)
    back.dblinks.first.secondary_ids.to_a.should eq(["a; b"])
    back.references.first.comments.to_a.should eq(["one two"])
  end

  it "converts GenBank records to EMBL and back" do
    genbank = Bio::GenBank.new(File.read(fixture_path("genbank", "SCU49845.gb"))).to_biosequence
    embl = round_trip(genbank)
    {embl.seq, embl.entry_id, embl.definition, embl.molecule_type, embl.division, embl.date_modified,
     embl.primary_accession, embl.sequence_version, embl.keywords, embl.species, embl.classification,
     embl.comments, embl.features, embl.references}
      .should eq({genbank.seq, genbank.entry_id, genbank.definition, genbank.molecule_type, genbank.division,
                  genbank.date_modified, genbank.primary_accession, genbank.sequence_version, genbank.keywords,
                  genbank.species, genbank.classification, genbank.comments, genbank.features, genbank.references})
    Bio::GenBank.new(embl.to_genbank).to_biosequence.features.should eq(genbank.features)
  end

  it "keeps records written in sequence through Bio::FlatFile" do
    records = [full_record, full_record.copy_with(entry_id: "FULL9", features: [] of Bio::Feature),
               Bio::Sequence.new("", entry_id: "EMPTY", id_namespace: "EMBL")]
    io = IO::Memory.new
    writer = Bio::EMBL::Writer.new(io)
    records.each { |record| writer << record }
    io.rewind
    Bio::FlatFile.open(Bio::EMBL, io, &.map(&.to_biosequence).to_a).should eq(records)
  end

  it "normalizes layout: rewrapped input reads back as the same record" do
    original = Bio::EMBL.new(File.read(fixture_path("embl", "AB090716.embl.rel89"))).to_biosequence
    narrow = original.to_embl.gsub(/^(DE|OC|RA|RT|RL)   (\S+) /m) { "#{$1}   #{$2}\n#{$1}   " }
    narrow.should_not eq(original.to_embl)
    Bio::EMBL.new(narrow).to_biosequence.should eq(original)
  end

  it "stays bounded while reading and writing a large multi-record stream" do
    records = 5_000_i64
    length = 5_000
    source = SyntheticEMBLIO.new(records: records, length: length)
    sink = File.open(File::NULL, "w")
    writer = Bio::EMBL::Writer.new(sink)

    GC.collect
    baseline = GC.stats.heap_size
    count = 0_i64
    peak_growth = 0_u64
    Bio::FlatFile.open(Bio::EMBL, source) do |file|
      file.each do |entry|
        record = entry.to_biosequence
        if count == 0 || count == records - 1
          record.entry_id.should eq(SyntheticGenBankIO.name(count))
          record.seq.should eq(SyntheticFastaIO.residues(count, length).downcase)
          record.features[1]["note"].should eq("entry #{count} with a note that wraps onto a second line")
        end
        writer << record
        count += 1
        if count % 500 == 0
          GC.collect
          peak_growth = Math.max(peak_growth, GC.stats.heap_size.to_i64 - baseline.to_i64).to_u64
        end
      end
    end
    sink.close

    count.should eq(records)
    source.bytes_produced.should be > 32 * 1024 * 1024
    # The input is over 32 MiB; only the current entry and its record are held.
    peak_growth.should be < 8 * 1024 * 1024
  end
end
