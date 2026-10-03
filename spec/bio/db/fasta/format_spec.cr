require "log/spec"
require "../../../spec_helper"

describe Bio::FastaFormat do
  it "parses one record as a Bio::DB entry" do
    entry = Bio::FastaFormat.new(">sp|P1|X demo protein\nMKV\nLA\n")

    entry.should be_a(Bio::DB)
    entry.entry_id.should eq("sp|P1|X")
    entry.definition.should eq("sp|P1|X demo protein")
    entry.seq.should eq("MKVLA")
    entry.size.should eq(5)
    entry.record.should eq(Bio::Sequence.new("MKVLA", entry_id: "sp|P1|X", definition: "sp|P1|X demo protein"))
    entry.to_biosequence.should eq(entry.record.copy_with(primary_accession: "P1"))
    entry.to_s.should eq(">sp|P1|X demo protein\nMKVLA\n")
    entry.output(:fasta).should eq(entry.to_s)
  end

  it "reads the BioRuby fixtures like Bio::Fasta::Reader" do
    {"example1.txt", "example2.txt"}.each do |name|
      expected = Bio::Fasta::Reader.open(fixture_path("fasta", name), &.to_a)
      Bio::FlatFile.open(Bio::FastaFormat, fixture_path("fasta", name)) do |reader|
        reader.map(&.to_biosequence).to_a.should eq(expected)
      end
    end
  end

  it "accepts a bare header and an empty sequence" do
    Bio::FastaFormat.new(">\n").entry_id.should be_nil
    Bio::FastaFormat.new(">a").seq.should eq("")
  end

  it "rejects text without exactly one record" do
    expect_raises(Bio::ParseError, /Expected a FASTA record/) { Bio::FastaFormat.new("\n") }
    expect_raises(Bio::ParseError, /Expected one FASTA record, found more \(format FASTA, line 1, byte 0, entry a\)/) do
      Bio::FastaFormat.new(">a\n>b\n")
    end
  end

  it "reports errors at their position in the whole input" do
    raw = Bio::FlatFile::RawEntry.new(">a\nAC\nG?T\n", line_number: 41_i64, byte_offset: 1000_i64)
    error = expect_raises(Bio::ParseError) { Bio::FastaFormat.from_flat_file(raw) }

    error.message.to_s.should eq("Invalid sequence character '?' (format FASTA, line 43, byte 1007, entry a)")
  end

  it "recovers from malformed residues in lenient mode, logging to bio.fasta" do
    Log.capture("bio.fasta") do |logs|
      Bio::FastaFormat.new(">a\nA?C\n", lenient: true).seq.should eq("AC")
      logs.check(:warn, /Invalid sequence character '\?'/)
    end
  end

  it "compares by record" do
    Bio::FastaFormat.new(">a\nAC\n").should eq(Bio::FastaFormat.new(">a\nA\nC\n"))
    Bio::FastaFormat.new(">a\nAC\n").should_not eq(Bio::FastaFormat.new(">b\nAC\n"))
  end

  # Behaviors checked by BioRuby's test/unit/bio/db/test_fasta.rb (gi,
  # accession, acc_version, locus) and fasta/test_fasta_to_biosequence.rb,
  # restated with original data. See LICENSES/coverage.md.
  describe "header identifiers" do
    it "parses the header with Bio::FastaDefline" do
      entry = Bio::FastaFormat.new(">gi|5|ref|NP_000002.2| example protein [Homo sapiens]\nMSGE\n")

      entry.entry_id.should eq("gi|5|ref|NP_000002.2|")
      entry.identifiers.entry_id.should eq("gi|5")
      entry.identifiers.description.should eq("example protein [Homo sapiens]")
      entry.gi.should eq("5")
      entry.acc_version.should eq("NP_000002.2")
      entry.accession.should eq("NP_000002")
      entry.accessions.should eq(["NP_000002"])
      entry.locus.should be_nil
      Bio::FastaFormat.new(">gi|8|gb|AAA00002.1|locus2 with locus\nA\n").locus.should eq("locus2")
    end

    it "gives no identifiers for a bare header" do
      entry = Bio::FastaFormat.new(">\nAC\n")

      entry.identifiers.entry_id.should be_nil
      entry.accessions.should be_empty
      entry.to_biosequence.should eq(entry.record)
    end
  end

  describe "#to_biosequence" do
    it "adds the GI number and accession of an NCBI header, keeping its ID and definition" do
      record = Bio::FastaFormat.new(">gi|5|ref|NP_000002.2| example protein [Homo sapiens]\nMSGE\n").to_biosequence

      record.seq.should eq("MSGE")
      record.entry_id.should eq("gi|5|ref|NP_000002.2|")
      record.definition.should eq("gi|5|ref|NP_000002.2| example protein [Homo sapiens]")
      record.primary_accession.should eq("NP_000002")
      record.secondary_accessions.should be_empty
      record.other_seqids.should eq(Slice[Bio::Sequence::DBLink.new("GI", "5")])
    end

    it "takes the first accession as primary and the rest as secondary" do
      header = ">gi|111|sp|P99999|WIDG_EXAMP WIDGET\u0001gi|222|pir||Z00001 widget\u0001gi|333|gb|AAA00001.1| widget"
      record = Bio::FastaFormat.new("#{header}\nMSGE\n").to_biosequence

      record.primary_accession.should eq("P99999")
      record.secondary_accessions.to_a.should eq(["AAA00001"])
      record.accessions.should eq(["P99999", "AAA00001"])
      record.other_seqids.map(&.id).to_a.should eq(["111"])
    end

    it "adds accessions of UniProtKB, ENA, and versioned-accession headers" do
      {
        ">sp|Q00001|TEST_HUMAN Example kinase 2 OS=Homo sapiens OX=9606" => "Q00001",
        ">ENA|OX000001|OX000001.2 Example virus genome"                  => "OX000001",
        ">NM_000001.3 example transcript"                                => "NM_000001",
      }.each do |header, accession|
        record = Bio::FastaFormat.new("#{header}\nAC\n").to_biosequence
        record.primary_accession.should eq(accession)
        record.other_seqids.should be_empty
      end
    end

    it "returns the record as read for headers without accessions or GI" do
      {">LOCAL001 a test record", ">eco:b0002  thrA; aspartokinase I [EC:2.7.2.4]", ">read_42", ">lcl|contig_7 x"}.each do |header|
        entry = Bio::FastaFormat.new("#{header}\nAC\n")
        entry.to_biosequence.should eq(entry.record)
        entry.to_biosequence.primary_accession.should be_nil
      end
    end
  end

  describe "FlatFile streaming" do
    it "reads long wrapped records" do
      residues = String.build { |io| 120_000.times { |i| io << "ACGTN"[(i * 7) % 5] } }
      text = ">gi|1|gb|AB000005.1| long record\n#{residues.scan(/.{1,60}/).join('\n', &.[0])}\n>short\nMK\n"

      Bio::FlatFile.open(Bio::FastaFormat, ChunkedIO.new(IO::Memory.new(text), 4093)) do |reader|
        long = reader.next.as(Bio::FastaFormat)
        long.seq.should eq(residues)
        long.size.should eq(120_000)
        long.accession.should eq("AB000005")
        reader.next.as(Bio::FastaFormat).seq.should eq("MK")
      end
      Bio::FlatFile.auto(IO::Memory.new(text), &.to_a.map(&.class)).should eq([Bio::FastaFormat, Bio::FastaFormat])
    end
  end

  describe "parse → to_biosequence → write → parse" do
    headers = [
      ">gi|5|ref|NP_000002.2| example protein [Homo sapiens]",
      ">gi|111|sp|P99999|WIDG_EXAMP WIDGET\u0001gi|333|gb|AAA00001.1| widget",
      ">sp|Q00001|TEST_HUMAN Example kinase 2 OS=Homo sapiens OX=9606 GN=EXK2 PE=1 SV=3",
      ">eco:b0002  thrA; aspartokinase I [EC:2.7.2.4]",
      ">NM_000001.3 example transcript",
      ">plain",
      ">",
    ]
    text = headers.map_with_index { |header, i| "#{header}\n#{"ACGT" * (i * 40)}\n" }.join

    it "preserves headers, identifiers, and residues at any width" do
      parsed = Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(text), &.to_a)

      {nil, 1, 60, 70}.each do |width|
        written = String.build do |io|
          writer = Bio::Fasta::Writer.new(io, width)
          parsed.each { |entry| writer << entry }
        end
        reparsed = Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(written), &.to_a)

        reparsed.should eq(parsed)
        reparsed.map(&.to_biosequence).should eq(parsed.map(&.to_biosequence))
        reparsed.map(&.definition).should eq(parsed.map(&.definition))
      end
    end
  end
end
