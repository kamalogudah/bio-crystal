require "../spec_helper"

describe Bio::Sequence do
  it "holds residues, entry ID, and definition" do
    seq = Bio::Sequence.new("acgt", entry_id: "s1", definition: "s1 test record")

    seq.seq.should eq("acgt")
    seq.entry_id.should eq("s1")
    seq.definition.should eq("s1 test record")
    seq.size.should eq(4)
    seq.length.should eq(4)
    seq.to_s.should eq("acgt")
    seq.empty?.should be_false
  end

  it "defaults entry ID and definition to nil" do
    seq = Bio::Sequence.new("")

    seq.entry_id.should be_nil
    seq.definition.should be_nil
    seq.empty?.should be_true
  end

  it "compares by value" do
    a = Bio::Sequence.new("ACGT", entry_id: "x", definition: "x d")

    a.should eq(Bio::Sequence.new("ACGT", entry_id: "x", definition: "x d"))
    a.hash.should eq(Bio::Sequence.new("ACGT", entry_id: "x", definition: "x d").hash)
    a.should_not eq(Bio::Sequence.new("ACGA", entry_id: "x", definition: "x d"))
    a.should_not eq(Bio::Sequence.new("ACGT", entry_id: "y", definition: "x d"))
    a.should_not eq(Bio::Sequence.new("ACGT", entry_id: "x"))
  end

  describe "transformations" do
    original = Bio::Sequence.new("acGTn", entry_id: "s1", definition: "s1 demo")

    it "returns new records and keeps the receiver unchanged" do
      original.upcase.should eq(Bio::Sequence.new("ACGTN", entry_id: "s1", definition: "s1 demo"))
      original.downcase.seq.should eq("acgtn")
      original.reverse.seq.should eq("nTGca")
      original.seq.should eq("acGTn")
    end

    it "changes only ASCII letter case" do
      seq = Bio::Sequence.new("aZ*-.é@[`{")

      seq.upcase.seq.should eq("AZ*-.é@[`{")
      seq.downcase.seq.should eq("az*-.é@[`{")
      seq.upcase.seq.valid_encoding?.should be_true
      seq.upcase.seq.size.should eq(10)
    end

    it "slices with zero-based, half-open ranges" do
      original[1...3].seq.should eq("cG")
      original[1..3].seq.should eq("cGT")
      original[-2..].seq.should eq("Tn")
      original[2, 10].seq.should eq("GTn")
      original[5..].seq.should eq("")
      original[1...3].entry_id.should eq("s1")
    end

    it "rejects slices starting outside the sequence" do
      expect_raises(IndexError) { original[6..] }
      expect_raises(IndexError) { original[6, 1] }
    end

    it "replaces fields with copy_with, including clearing them" do
      copy = original.copy_with(entry_id: "s2", definition: nil)

      copy.seq.should eq("acGTn")
      copy.entry_id.should eq("s2")
      copy.definition.should be_nil
    end
  end

  describe "topology" do
    circular = Bio::Sequence.new("ACGTAC", entry_id: "p1", topology: Bio::Topology::Circular)

    it "defaults to linear" do
      Bio::Sequence.new("AC").topology.should eq(Bio::Topology::Linear)
      Bio::Sequence.new("AC").circular?.should be_false
      circular.circular?.should be_true
    end

    it "is part of equality" do
      circular.should_not eq(circular.copy_with(topology: Bio::Topology::Linear))
      circular.should eq(Bio::Sequence.new("ACGTAC", entry_id: "p1", topology: Bio::Topology::Circular))
    end

    it "is kept by whole-sequence transformations" do
      circular.upcase.circular?.should be_true
      circular.reverse.circular?.should be_true
    end

    it "is linear for slices, which do not wrap around the origin" do
      circular[0...3].topology.should eq(Bio::Topology::Linear)
      circular[4, 10].seq.should eq("AC")
    end
  end

  describe "ownership" do
    it "returns the stored residues from seq and to_s without copying" do
      residues = "ACGT"
      seq = Bio::Sequence.new(residues)

      seq.seq.should be(residues)
      seq.to_s.should be(residues)
      String.build { |io| io << seq }.should eq("ACGT")
    end

    it "copies the residues of partial slices and transformations" do
      seq = Bio::Sequence.new("ACGT", entry_id: "a")

      seq[1..].seq.should eq("CGT")
      seq[1..].seq.should_not be(seq.seq)
      seq.upcase.seq.should_not be(seq.seq)
      seq[0..].should_not be(seq)
    end

    it "keeps records usable as hash keys" do
      counts = Hash(Bio::Sequence, Int32).new(0)
      2.times { counts[Bio::Sequence.new("AC", entry_id: "a")] += 1 }

      counts.should eq({Bio::Sequence.new("AC", entry_id: "a") => 2})
    end
  end

  describe "metadata" do
    feature = Bio::Feature.new("CDS", "1..6", [Bio::Feature::Qualifier.new("gene", "abc")])
    reference = Bio::Reference.new(authors: ["Hoge, J.P."], title: "A title.", year: 2001)
    link = Bio::Sequence::DBLink.new("PDB", "1ABC")
    full = Bio::Sequence.new("ATGAAA", entry_id: "X1", definition: "X1 demo",
      topology: Bio::Topology::Circular, molecule_type: "DNA", features: [feature],
      references: [reference], dblinks: [link], comments: "A comment.", keywords: ["k1", "k2"],
      quality_scores: [40, 39, 38, 37, 36, 35],
      quality_score_type: Bio::Sequence::QualityScoreType::Phred, sequence_version: 2,
      strandedness: Bio::Sequence::Strandedness::Double, data_class: "STD", division: "BCT",
      primary_accession: "X1", secondary_accessions: ["X0", "X00"], date_created: "01-JAN-2001",
      date_modified: "02-FEB-2002", release_created: "Rel. 1", release_modified: "Rel. 2",
      entry_version: 3, species: "Escherichia coli", classification: ["Bacteria", "Proteobacteria"],
      organelle: "plasmid", id_namespace: "GenBank",
      other_seqids: [Bio::Sequence::DBLink.new("GI", "12345")])

    it "defaults every optional field to nil or an empty list" do
      seq = Bio::Sequence.new("AC")

      seq.molecule_type.should be_nil
      seq.features.should be_empty
      seq.references.should be_empty
      seq.dblinks.should be_empty
      seq.keywords.should be_empty
      seq.quality_scores.should be_nil
      seq.quality_score_type.should be_nil
      seq.secondary_accessions.should be_empty
      seq.classification.should be_empty
      seq.other_seqids.should be_empty
      seq.accessions.should be_empty
    end

    it "holds every field" do
      full.features.to_a.should eq([feature])
      full.features.first["gene"]?.should eq("abc")
      full.references.first.year.should eq(2001)
      full.dblinks.to_a.should eq([link])
      full.keywords.to_a.should eq(["k1", "k2"])
      full.quality_scores.try(&.to_a).should eq([40, 39, 38, 37, 36, 35])
      full.quality_score_type.should eq(Bio::Sequence::QualityScoreType::Phred)
      full.strandedness.should eq(Bio::Sequence::Strandedness::Double)
      full.accessions.should eq(["X1", "X0", "X00"])
      full.taxonomy.to_a.should eq(["Bacteria", "Proteobacteria"])
      full.other_seqids.first.id.should eq("12345")
    end

    it "compares every field" do
      full.should eq(full.copy_with)
      full.hash.should eq(full.copy_with.hash)
      full.should_not eq(full.copy_with(species: nil))
      full.should_not eq(full.copy_with(keywords: ["k1"]))
      full.should_not eq(full.copy_with(quality_scores: nil))
    end

    it "copies the lists it is given and hands out read-only slices" do
      keywords = ["k1"]
      scores = [30, 30]
      seq = Bio::Sequence.new("AC", keywords: keywords, quality_scores: scores)
      keywords << "k2"
      scores[0] = 0

      seq.keywords.to_a.should eq(["k1"])
      seq.quality_scores.try(&.to_a).should eq([30, 30])
      seq.keywords.read_only?.should be_true
      expect_raises(Exception, /read-only/) { seq.keywords[0] = "changed" }
      expect_raises(Exception, /read-only/) { seq.quality_scores.try { |list| list[0] = 1 } }
    end

    it "shares read-only lists between copies instead of copying them" do
      full.copy_with(entry_id: "X2").features.to_unsafe.should eq(full.features.to_unsafe)
    end

    it "requires one quality score per residue" do
      expect_raises(ArgumentError, /3 quality scores for 2 residues/) do
        Bio::Sequence.new("AC", quality_scores: [1, 2, 3])
      end
      Bio::Sequence.new("", quality_scores: [] of Int32).quality_scores.try(&.to_a).should eq([] of Int32)
    end

    it "lets a record without residues hold scores alone, as read from QUAL" do
      scores_only = Bio::Sequence.new("", entry_id: "q1", quality_scores: [10, 20, 30], quality_score_type: :phred)

      scores_only.quality_scores.try(&.to_a).should eq([10, 20, 30])
      scores_only.upcase.quality_scores.should eq(scores_only.quality_scores)
      scores_only.reverse.quality_scores.try(&.to_a).should eq([30, 20, 10])
      scores_only.mask_with_quality_score(20, 'N').should eq(scores_only)
      scores_only.convert_quality_scores(:solexa).quality_scores.try(&.to_a).should eq([10, 20, 30])
      scores_only[0, 2].quality_scores.try(&.to_a).should eq([] of Int32)
      scores_only.copy_with(seq: "ACG").seq.should eq("ACG")
      expect_raises(ArgumentError, /3 quality scores for 2 residues/) { scores_only.copy_with(seq: "AC") }
    end

    describe "what transformations keep" do
      it "keeps everything when residues stay in place" do
        [full.upcase, full.downcase, full.forward_complement].each do |result|
          result.features.should eq(full.features)
          result.quality_scores.should eq(full.quality_scores)
          result.circular?.should be_true
          result.species.should eq("Escherichia coli")
        end
      end

      it "reverses quality scores and drops features for reverse and reverse_complement" do
        [full.reverse, full.reverse_complement].each do |result|
          result.features.should be_empty
          result.quality_scores.try(&.to_a).should eq([35, 36, 37, 38, 39, 40])
          result.circular?.should be_true
          result.dblinks.should eq(full.dblinks)
        end
      end

      it "slices quality scores and drops features for slices and windows" do
        slice = full[1, 3]
        slice.quality_scores.try(&.to_a).should eq([39, 38, 37])
        slice.features.should be_empty
        slice.circular?.should be_false
        slice.entry_id.should eq("X1")
        full[-2..].quality_scores.try(&.to_a).should eq([36, 35])
        full[4, 10].quality_scores.try(&.to_a).should eq([36, 35])
        full.subseq(6).quality_scores.try(&.to_a).should eq([35])
        rest = full.window_search(4, 4) { |window| window.quality_scores.try(&.size).should eq(4) }
        rest.quality_scores.try(&.to_a).should eq([36, 35])
      end

      it "copies sliced quality scores" do
        sliced = full[1, 3].quality_scores.try(&.to_unsafe)
        sliced.should_not eq(full.quality_scores.try { |scores| scores.to_unsafe + 1 })
      end

      it "drops quality scores and features for splice and randomize" do
        [full.splice(Bio::Span.new(0, 3)), full.randomize(Random.new(1))].each do |result|
          result.quality_scores.should be_nil
          result.features.should be_empty
          result.circular?.should be_false
          result.entry_id.should eq("X1")
        end
      end

      it "keeps only the identifiers when translating" do
        protein = full.translate
        protein.should eq(Bio::Sequence.new("MK", entry_id: "X1", definition: "X1 demo"))
      end
    end
  end

  describe "nucleic acid operations on records" do
    it "keeps case and pairs U with A for RNA" do
      Bio::Sequence.new("ATGr").reverse_complement.seq.should eq("yCAT")
      Bio::Sequence.new("ATGr").complement.seq.should eq("yCAT")
      Bio::Sequence.new("AUGr").reverse_complement.seq.should eq("yCAU")
      Bio::Sequence.new("acGT").forward_complement.seq.should eq("tgCA")
    end

    it "satisfies revcomp(revcomp(s)) == s for mixed-case records" do
      seq = Bio::Sequence.new("ACGTRYMKSWBDHVNacgtrymkswbdhvn-", entry_id: "s", quality_scores: (0..30).to_a)
      seq.reverse_complement.reverse_complement.should eq(seq)
    end

    it "reverse-complements characters outside ASCII without breaking them" do
      Bio::Sequence.new("aé").reverse_complement.seq.should eq("ét")
    end

    it "translates regardless of case in every frame" do
      seq = Bio::Sequence.new("aaaCCCgggTTTtaa")
      seq.translate.seq.should eq("KPGF*")
      seq.translate(-1).seq.should eq("LKPGF")
      seq.translate(2, Bio::CodonTable[2], '?').seq.should eq("NPGF")
    end

    it "splices reverse-strand spans of a record" do
      seq = Bio::Sequence.new("AAACCGGGTT", entry_id: "s")
      spliced = seq.splice([Bio::Span.new(0, 3), Bio::Span.new(3, 6, strand: Bio::Strand::Reverse)])
      spliced.should eq(Bio::Sequence.new("AAACGG", entry_id: "s"))
    end

    it "converts to NA and AA" do
      seq = Bio::Sequence.new("AT GC")
      seq.na.should eq(Bio::Sequence::NA.new("atgc"))
      seq.aa.should eq(Bio::Sequence::AA.new("ATGC"))
      seq.na.gc_percent.should eq(50)
    end
  end
end
