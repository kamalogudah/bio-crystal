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
    entry.to_biosequence.should eq(Bio::Sequence.new("MKVLA", entry_id: "sp|P1|X", definition: "sp|P1|X demo protein"))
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
end
