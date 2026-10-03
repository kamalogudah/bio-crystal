require "../../../spec_helper"

private alias Qualifier = Bio::Feature::Qualifier

private def round_trip(record : Bio::Sequence) : Bio::Sequence
  Bio::GenBank.new(record.to_genbank).to_biosequence
end

# A record holding every field the writer preserves, with values that test
# the wrapping and quoting rules.
private def full_record : Bio::Sequence
  Bio::Sequence.new("acgtn" * 30, entry_id: "FULL1", definition: ("A definition " * 8).strip,
    topology: :circular, molecule_type: "mRNA", strandedness: :single, division: "SYN",
    date_modified: "01-OCT-2026", primary_accession: "FULL1", secondary_accessions: ["FULL2", "FULL3"],
    sequence_version: 7, other_seqids: [Bio::Sequence::DBLink.new("GI", "42")], id_namespace: "GenBank",
    dblinks: [Bio::Sequence::DBLink.new("BioProject", "PRJNA1"), Bio::Sequence::DBLink.new("BioSample", "SAMN1"),
              Bio::Sequence::DBLink.new("BioProject", "PRJNA2")],
    keywords: ["one", "two words", "ends with a dot."], species: "Synthetic construct",
    classification: ["other sequences", "artificial sequences"],
    comments: "Line one.\n    Indented line two.\n##Structured-START##\nKey :: Value",
    references: [
      Bio::Reference.new(authors: ["Doe, J.", "van der Berg, A.B.", "Roe, R."], title: ("Title " * 15).strip,
        journal: "J. Demo", volume: "12", issue: "3", pages: "45-67", year: 2026, medline: "1", pubmed: "2",
        embl_gb_record_number: 1, sequence_position: "1-10, 20-150", comments: ["R1.", ("R2 " * 30).strip]),
      Bio::Reference.new(authors: ["Anonymous"], journal: ("Submitted (01-OCT-2026) Somewhere " * 3).strip,
        embl_gb_record_number: 5),
    ],
    features: [
      Bio::Feature.new("source", "1..150", [Qualifier.new("organism", "Synthetic construct"),
                                            Qualifier.new("mol_type", "mRNA")]),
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

# Reads a fixture with *klass*, writes its record, and reads that back.
private def check_fixture_round_trip(klass : T.class, name : String) : Nil forall T
  entry = Bio::FlatFile.open(klass, fixture_path("genbank", name), &.first)
  record = entry.to_biosequence
  text = record.to_genbank
  again = klass.new(text)

  again.to_biosequence.should eq(record)
  again.to_biosequence.to_genbank.should eq(text)
  text.lines.max_of(&.size).should be <= 79
end

describe "GenBank round trips" do
  it "keeps every preserved field of a record" do
    record = full_record
    round_trip(record).should eq(record)
  end

  it "keeps every field read from the fixtures, and writes them stably" do
    check_fixture_round_trip(Bio::GenBank, "SCU49845.gb")
    check_fixture_round_trip(Bio::GenPept, "CAA35997.gp")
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

  it "keeps records written in sequence through Bio::FlatFile" do
    records = [full_record, full_record.copy_with(entry_id: "FULL9", features: [] of Bio::Feature),
               Bio::Sequence.new("", entry_id: "EMPTY")]
    io = IO::Memory.new
    writer = Bio::GenBank::Writer.new(io)
    records.each { |record| writer << record }
    io.rewind
    Bio::FlatFile.open(Bio::GenBank, io, &.map(&.to_biosequence).to_a).should eq(records)
  end

  it "normalizes layout: rewrapped input reads back as the same record" do
    original = Bio::GenBank.new(File.read(fixture_path("genbank", "SCU49845.gb"))).to_biosequence
    narrow = original.to_genbank.gsub(/\n {12}/, " \n            ")
    Bio::GenBank.new(narrow).to_biosequence.should eq(original)
  end

  it "stays bounded while reading and writing a large multi-record stream" do
    records = 5_000_i64
    length = 5_000
    source = SyntheticGenBankIO.new(records: records, length: length)
    sink = File.open(File::NULL, "w")
    writer = Bio::GenBank::Writer.new(sink)

    GC.collect
    baseline = GC.stats.heap_size
    count = 0_i64
    peak_growth = 0_u64
    Bio::FlatFile.open(Bio::GenBank, source) do |file|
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
