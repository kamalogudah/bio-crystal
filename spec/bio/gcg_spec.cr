require "../spec_helper"

# spec/fixtures/gcg/bioruby/pileup-aa.msf is BioRuby's MSF test file (see
# LICENSES/provenance.md). The GCG sequence cases use invented sequences;
# their expected text is BioRuby 2.0.6's `Bio::GCG::Seq.to_gcg` output for
# the same input.

private PILEUP_NAMES = %w[xx_3183087 xx_3183086 xx_192453532 xx_72157730 xx_210090185 xx_45552463]

describe Bio::GCG::Msf do
  describe "test_msf.rb" do
    msf = Bio::GCG::Msf.open(fixture_path("gcg", "bioruby", "pileup-aa.msf"))

    it "reads the alignment, names in order and gaps as written (test_alignment)" do
      msf.alignment.names.should eq(PILEUP_NAMES)
      first = msf.alignment.first.seq
      first.should start_with("~MAFLGLFSLLVLQSMATGA.TGEDENILFQKEIRHSMGYDSLKNGE.EFSNYINKWVENNTRTFSF.TK")
      first.should end_with("LIRNRRTGTILFMGRVMHPETMNTSGHDFEEL")
      msf.alignment["xx_45552463"].seq.should end_with("YIINKDS.TILFAGRINKF~~~~~~~~~~~~~")
      msf.alignment.map(&.size).uniq.should eq([282])
      msf.alignment.alphabet.should eq(Bio::Alignment::Alphabet::Protein)
    end

    it "reads the header fields (test_checksum ... test_seq_type)" do
      {msf.checksum, msf.date, msf.entry_id, msf.heading, msf.length, msf.seq_type}
        .should eq({5701, "April 22, 2009 22:31", "pileup_24.msf", "!!AA_MULTIPLE_ALIGNMENT 1.0", 282, "P"})
    end

    it "keeps the description and reads its settings (test_description, test_compcheck, test_gap_*)" do
      msf.description.should eq("PileUp of: @/home/ngoto/.seqlab-localhost/pileup_24.list\n\n Symbol comparison table: GenRunData:blosum62.cmp  CompCheck: 1102\n\n                   GapWeight: 8\n             GapLengthWeight: 2 \n\n")
      {msf.compcheck, msf.gap_weight, msf.gap_length_weight, msf.symbol_comparison_table}
        .should eq({1102, "8", "2", "GenRunData:blosum62.cmp"})
    end

    it "validates the checksums (test_validate_checksum)" do
      msf.validate_checksum.should be_true
      msf.seq_infos.first.should eq(Bio::GCG::Msf::SeqInfo.new("xx_3183087", 282, 6631, 1.0))
    end
  end

  describe "boundaries" do
    aln = Bio::Alignment.new({"human" => "MKV-LA", "mouse" => "-KVQL"})
    written = aln.output(Bio::Alignment::MsfFormatter.new(entry_id: "demo.msf", time: Time.utc(2026, 10, 4, 12, 30)))

    it "reads the MSF writer's output back" do
      msf = Bio::GCG::Msf.new(written)
      msf.alignment.to_a.map(&.seq).should eq(["MKV.LA", "~KVQL~"])
      {msf.entry_id, msf.seq_type, msf.description}.should eq({"demo.msf", "P", "\n\n"})
      msf.validate_checksum.should be_true
    end

    it "reads a file without a heading, and nucleotides" do
      msf = Bio::GCG::Msf.new(" x.msf  MSF: 4  Type: N  today  Check: 0 ..\n\n Name: a  Len: 4  Check: 0  Weight: 1.0\n\n//\n\n a  AC.T\n")
      {msf.heading, msf.alignment.alphabet, msf.alignment.first.seq}.should eq({nil, Bio::Alignment::Alphabet::Nucleotide, "AC.T"})
      msf.validate_checksum.should be_false
    end

    it "raises with the line for malformed files" do
      expect_raises(Bio::ParseError, /Empty MSF file/) { Bio::GCG::Msf.new("") }
      expect_raises(Bio::ParseError, /without its 'MSF: \.\.\. \.\.' line/) { Bio::GCG::Msf.new("!!AA_MULTIPLE_ALIGNMENT 1.0\nnothing\n") }
      expect_raises(Bio::ParseError, /Unknown MSF type "X"/) { Bio::GCG::Msf.new(written.sub("Type: P", "Type: X")) }
      expect_raises(Bio::ParseError, /Invalid Name line/) { Bio::GCG::Msf.new(written.sub("Len: 6  Check: 1439", "Len: six  Check: 1439")) }
      expect_raises(Bio::ParseError, /without its \/\/ separator/) { Bio::GCG::Msf.new(written.split("//")[0]) }
      error = expect_raises(Bio::ParseError, /Row of "rat", which no Name line lists/) { Bio::GCG::Msf.new(written.sub("mouse  ~KVQL~", "rat  ~KVQL~")) }
      error.format.should eq("GCG MSF")
      expect_raises(Bio::ParseError, /mouse has 5 columns, not its Len: 6/) { Bio::GCG::Msf.new(written.sub("mouse  ~KVQL~", "mouse  ~KVQL")) }
      expect_raises(Bio::ParseError, /Duplicate Name lines/) { Bio::GCG::Msf.new(written.sub("Name: mouse", "Name: human")) }
    end
  end
end

describe Bio::GCG::Seq do
  it "writes as BioRuby's to_gcg does" do
    Bio::GCG::Seq.to_gcg(entry_id: "demo", seq: "acgtacgtacgtacgtacgtaaa", seq_type: "N", definition: "a test",
      date: "April 22, 2009 22:31").should eq(<<-GCG)
      !!NA_SEQUENCE 1.0
      a test

      demo  Length: 23  April 22, 2009 22:31  Type: N  Check: 9510  ..

        1 ACGTACGTAC GTACGTACGT AAA


      GCG
    text = Bio::GCG::Seq.to_gcg(entry_id: "p", seq: "M" * 120, date: "x")
    text.lines[5].should eq("   1 " + "MMMMMMMMMM " * 5)
    text.lines[9].should eq(" 101 " + "MMMMMMMMMM " * 2)
    expect_raises(ArgumentError, /seq_type must be N or P/) { Bio::GCG::Seq.to_gcg(entry_id: "x", seq: "A", seq_type: "X") }
  end

  it "reads its own output back" do
    gcg = Bio::GCG::Seq.new(Bio::GCG::Seq.to_gcg(entry_id: "demo", seq: "MKVLAAGIVALLLAAG" * 4, definition: "invented\nprotein", date: "today"))
    {gcg.heading, gcg.entry_id, gcg.definition, gcg.length, gcg.date, gcg.seq_type}
      .should eq({"!!AA_SEQUENCE 1.0", "demo", "invented\nprotein", 64, "today", "P"})
    gcg.seq.should eq("MKVLAAGIVALLLAAG" * 4)
    gcg.validate_checksum.should be_true
    gcg.aaseq.to_s.should eq(gcg.seq)
    expect_raises(ArgumentError, /seq_type is P, not N/) { gcg.naseq }
    gcg.to_biosequence.entry_id.should eq("demo")
  end

  it "computes GCG checksums of letters, dots, and tildes" do
    Bio::GCG.checksum("").should eq(0)
    Bio::GCG.checksum("acgt").should eq(Bio::GCG.checksum("ACGT"))
    Bio::GCG.checksum("AC-GT").should eq(Bio::GCG.checksum("ACGT"))
    Bio::GCG.checksum("AC.GT").should_not eq(Bio::GCG.checksum("ACGT"))
    Bio::GCG.checksum("A" * 58).should eq((((1..57).sum + 1) * 65) % 10000)
  end

  it "raises for malformed files" do
    expect_raises(Bio::ParseError, /Empty GCG sequence file/) { Bio::GCG::Seq.new("") }
    expect_raises(Bio::ParseError, /without its 'Length: \.\.\. \.\.' line/) { Bio::GCG::Seq.new("!!NA_SEQUENCE 1.0\nx\n") }
    expect_raises(Bio::ParseError, /Invalid GCG sequence line/) { Bio::GCG::Seq.new("x  Length: 4  Type: N  Check: z  ..\n") }
    expect_raises(Bio::ParseError, /Sequence has 3 residues, not its Length: 4/) do
      Bio::GCG::Seq.new("x  Length: 4  today  Type: N  Check: 1  ..\n\n 1 ACG\n")
    end
    expect_raises(Bio::ParseError, /Invalid residue '\/'/) { Bio::GCG::Seq.new("x  Length: 4  today  Type: N  Check: 1  ..\n\n 1 AC/G\n") }
  end
end
