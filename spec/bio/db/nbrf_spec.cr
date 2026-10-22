require "../../spec_helper"

# BioRuby's test_nbrf.rb cases restated on original, invented entries
# (spec/fixtures/nbrf/demo.pir; BioRuby's CRAB_ANAPL.pir is a UniProt
# record and is not imported), then boundary cases.

private def nbrf_entries : Array(Bio::NBRF)
  Bio::FlatFile.open(Bio::NBRF, fixture_path("nbrf", "demo.pir"), &.to_a)
end

private PROTEIN = "MKVLAAGIVLALLSSHAQAETDKPLRGFEVNNLWTSRAPEQGIKLDEMSVRRYTP"

describe Bio::NBRF do
  describe "BioRuby's test_nbrf.rb cases" do
    protein = nbrf_entries[0]

    it "writes the entry back as read" do
      protein.entry.should eq(<<-PIR)
        >P1;DEMO_PROT
        Demonstration protein, invented for bio-crystal.
          MKVLAAGIVL ALLSSHAQAE TDKPLRGFEV NNLWTSRAPE QGIKLDEMSV
          RRYTP*

        PIR
      protein.to_s.should eq(protein.entry)
    end

    it "gives the sequence class, residues, and lengths" do
      protein.seq_class.should eq(Bio::Sequence::AA)
      protein.seq.should eq(PROTEIN)
      protein.length.should eq(55)
      protein.aaseq.seq.should eq(PROTEIN)
      protein.aalen.should eq(55)
    end

    it "raises for nucleotides of a protein" do
      expect_raises(ArgumentError) { protein.naseq }
      expect_raises(ArgumentError) { protein.nalen }
    end

    it "formats an entry with .to_nbrf" do
      Bio::NBRF.to_nbrf(seq_type: "aaa", seq: "atgc", width: 7, entry_id: "ABCD",
        definition: "this is a fake entry.").should eq(">aaa;ABCD\nthis is a fake entry.\natgc*\n")
    end
  end

  describe "nucleic acid entries" do
    entries = nbrf_entries

    it "reads DNA and RNA, dropping digits and spaces" do
      dna, rna = entries[1], entries[2]
      {dna.seq_type, dna.entry_id, dna.definition}.should eq({"DL", "DEMO_DNA", "Demonstration DNA, linear."})
      dna.naseq.seq.should eq("atgaaagtactggcagcaggtatcgttctggcgtaa")
      dna.nalen.should eq(36)
      dna.seq_class.should eq(Bio::Sequence::NA)
      rna.seq.should eq("auggcuacguuagc")
      expect_raises(ArgumentError) { rna.aaseq }
    end

    it "converts to Bio::Sequence with molecule type and topology" do
      seqs = entries.map(&.to_biosequence)
      seqs.map(&.molecule_type).should eq(["protein", "DNA", "RNA"])
      seqs.map(&.topology).should eq([Bio::Topology::Linear, Bio::Topology::Linear, Bio::Topology::Circular])
      {seqs[1].entry_id, seqs[1].definition}.should eq({"DEMO_DNA", "Demonstration DNA, linear."})
    end

    it "reports errors at their line in the whole input" do
      input = IO::Memory.new(">P1;A\nd\nM*\n>P1;B\nd\nK\n")
      error = expect_raises(Bio::ParseError) { Bio::FlatFile.open(Bio::NBRF, input, &.to_a) }
      {error.line_number, error.entry_id}.should eq({4, "B"})
      input.rewind
      Bio::FlatFile.open(Bio::NBRF, input, lenient: true, &.map(&.seq).to_a).should eq(%w[M K])
    end
  end

  describe ".to_nbrf" do
    it "picks the type from the sequence class and wraps lines" do
      Bio::NBRF.to_nbrf(seq: Bio::Sequence::AA.new("MKV"), entry_id: "X").should eq(">P1;X\n\nMKV*\n")
      Bio::NBRF.to_nbrf(seq: Bio::Sequence::NA.new("acgu"), entry_id: "X", width: 3).should eq(">RL;X\n\nacg\nu*\n")
      Bio::NBRF.to_nbrf(seq: Bio::Sequence::NA.new("acgt"), width: nil).should eq(">DL;\n\nacgt*\n")
      Bio::NBRF.to_nbrf(seq: "acgt").should start_with(">XX;")
    end

    it "round-trips through the parser" do
      text = Bio::NBRF.to_nbrf(seq: PROTEIN, seq_type: "F1", entry_id: "R1", definition: "round trip", width: 10)
      entry = Bio::NBRF.new(text)
      {entry.seq_type, entry.entry_id, entry.definition, entry.seq}.should eq({"F1", "R1", "round trip", PROTEIN})
      expect_raises(ArgumentError) { Bio::NBRF.to_nbrf(seq: "a", width: 0) }
    end
  end

  describe "detection" do
    it "detects NBRF headers, and FASTA does not claim them" do
      detector = Bio::FormatDetector.default
      detector.detect(File.read(fixture_path("nbrf", "demo.pir")).to_slice).should eq("NBRF")
      detector.detect("\n>XX;A\ndesc\nACGT*\n".to_slice).should eq("NBRF")
      detector.detect(">P2;A\nACGT\n".to_slice).should eq("FASTA")
      detector.detect(">P1 A\nACGT\n".to_slice).should eq("FASTA")
      Bio::Fasta.detect?(">DL;A\nacgt\n".to_slice).should be_false
    end

    it "reads through Bio::FlatFile.auto" do
      Bio::FlatFile.auto(fixture_path("nbrf", "demo.pir"), &.map(&.entry_id).to_a).should eq(
        %w[DEMO_PROT DEMO_DNA DEMO_RNA])
    end
  end

  describe "malformed entries" do
    it "raises for a header that is not >XX;ID" do
      error = expect_raises(Bio::ParseError) { Bio::NBRF.new("\n>P1 X\nd\nM*\n") }
      {error.format, error.line_number}.should eq({"NBRF", 2})
    end

    it "raises for more than one entry" do
      error = expect_raises(Bio::ParseError) { Bio::NBRF.new(">P1;A\nd\nM*\n>P1;B\nd\nK*\n") }
      {error.line_number, error.entry_id}.should eq({4, "A"})
    end

    it "raises for a missing * unless lenient" do
      error = expect_raises(Bio::ParseError) { Bio::NBRF.new(">P1;A\nd\nMKV\n") }
      error.entry_id.should eq("A")
      Bio::NBRF.new(">P1;A\nd\nMKV\n", lenient: true).seq.should eq("MKV")
    end

    it "reads an unknown type with no sequence class" do
      entry = Bio::NBRF.new(">Z9;A\nd\nMKV*\n")
      entry.seq_class.should be_nil
      {entry.naseq.seq, entry.aaseq.seq}.should eq({"mkv", "MKV"})
      entry.to_biosequence.molecule_type.should be_nil
    end
  end
end
