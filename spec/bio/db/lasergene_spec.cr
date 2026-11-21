require "../../spec_helper"

# BioRuby's test_lasergene.rb cases restated on original, invented
# sequences in its three layouts (spec/fixtures/lasergene/), then boundary
# cases.

private def lasergene_fixture(name : String) : Bio::Lasergene
  Bio::Lasergene.read(fixture_path("lasergene", name))
end

describe Bio::Lasergene do
  describe "BioRuby's test_methods cases" do
    format1 = lasergene_fixture("format1.seq")
    format2 = lasergene_fixture("format2.seq")
    format3 = lasergene_fixture("format3.seq")

    it "reads the sequence of each layout" do
      format1.naseq.seq.should eq("atgaccgttaggcatcagwtccagaagrtcgccttacaggcttaagca")
      format2.naseq.seq.should eq("gtcaagttcgaggctaaccgttaagcgattccagtaggcttacgatc")
      format3.naseq.seq.should eq("atgcgtacgttagcatgcaaggctagcttacgatcgatcg")
    end

    it "reads the name, keeping quotes" do
      format1.entry_id.should eq("\"Contig 9\"")
      format2.name.should eq("Contig 2")
      format3.name.should be_nil
    end

    it "reads the sequence count and whether the header is standard" do
      {format1.total_sequences, format2.total_sequences, format3.total_sequences}.should eq({3, 2, nil})
      {format1.standard_comment?, format2.standard_comment?, format3.standard_comment?}.should eq({true, true, false})
    end
  end

  describe "headers" do
    it "reads every statistic of a standard header" do
      entry = lasergene_fixture("format1.seq")
      {entry.contig_length, entry.average_length, entry.total_length, entry.top_strand_sequences,
       entry.bottom_strand_sequences}.should eq({48, 30, 90, 2, 1})
    end

    it "drops the ^^: line and keeps the header's line breaks" do
      entry = lasergene_fixture("format2.seq")
      entry.comments.lines.first.should eq("Contig 2 (1,47)")
      entry.comments.lines.size.should eq(7)
      lasergene_fixture("format3.seq").comments.should start_with("LOCUS       DEMO0001")
    end

    it "keeps the sequence as written in #seq and converts to Bio::Sequence" do
      entry = lasergene_fixture("format1.seq")
      entry.seq.should eq("ATGACCGTTAGGCATCAGWTCCAGAAGRTCGCCTTACAGGCTTAAGCA")
      seq = entry.to_biosequence
      {seq.seq, seq.entry_id, seq.comments.try(&.lines.size)}.should eq({entry.seq, "\"Contig 9\"", 7})
      entry.definition.should be_nil
    end

    it "reads CRLF input and protein sequences" do
      entry = Bio::Lasergene.new("Demo (1,3)\r\n^^\r\nMKV\r\n")
      {entry.name, entry.aaseq.seq}.should eq({"Demo", "MKV"})
    end
  end

  describe "malformed input" do
    it "raises without a ^^ line or with two" do
      expect_raises(Bio::ParseError, /No "\^\^" line/) { Bio::Lasergene.new("Demo (1,3)\nACG\n") }
      error = expect_raises(Bio::ParseError) { Bio::Lasergene.new("^^\nACG\n^^\nACG\n") }
      {error.format, error.line_number}.should eq({"Lasergene", 3})
    end

    it "raises with two ^^: lines" do
      error = expect_raises(Bio::ParseError) { Bio::Lasergene.new("^^: 1\n^^: 2\nX (1,2)\n^^\nAC\n") }
      error.line_number.should eq(2)
    end
  end
end
