require "../spec_helper"

# Layout shared by the specs (zero-based, forward strand, 60 bases):
#
#   0..9    spacer            "cccccccccc"
#   10..12  5' UTR            "ggg"             exon 1 = 10...20
#   13..19  CDS, 7 bases      "atg" "gcc" "a"   (codon 3 crosses the junction)
#   20..29  intron            "gtttttttag"
#   30..43  CDS, 14 bases     "aa" "tgg" "cat" "ggc" "taa"   exon 2 = 30...50
#   44..49  3' UTR            "gggggg"
#   50..59  spacer            "tttttttttt"
#
# CDS 13...44 is 21 bases: atg gcc aaa tgg cat ggc taa = M A K W H G *.
FORWARD = "cccccccccc" + "ggg" + "atggcca" + "gtttttttag" + "aatggcatggctaa" + "gggggg" + "tttttttttt"
REVERSE = Bio::Sequence::NA.new(FORWARD).complement.seq # reverse complement, so the gene is on the - strand

private def forward_tx(*, cds : Range(Int32, Int32)? = 13...44, phase = 0) : Bio::GeneModel::Transcript
  Bio::GeneModel::Transcript.new("fwd", "chr1", Bio::Strand::Forward, [Bio::Span.new(30, 50), Bio::Span.new(10, 20)],
    cds: cds.try { |r| Bio::Span.new(r.begin, r.end) }, phase: phase)
end

# The same gene on the other strand of the reverse-complemented chromosome.
private def reverse_tx(*, cds : Range(Int32, Int32)? = 16...47, phase = 0) : Bio::GeneModel::Transcript
  Bio::GeneModel::Transcript.new("rev", "chr1", Bio::Strand::Reverse, [Bio::Span.new(10, 30), Bio::Span.new(40, 50)],
    cds: cds.try { |r| Bio::Span.new(r.begin, r.end) }, phase: phase)
end

alias R = Bio::GeneModel::Region

describe Bio::GeneModel::Transcript do
  describe "structure" do
    it "sorts exons and reports introns, CDS parts, and UTRs on the forward strand" do
      tx = forward_tx
      tx.exons.to_a.map(&.to_range).should eq([10...20, 30...50])
      tx.introns.map(&.to_range).should eq([20...30])
      tx.cds_spans.map(&.to_range).should eq([13...20, 30...44])
      tx.utr5.map(&.to_range).should eq([10...13])
      tx.utr3.map(&.to_range).should eq([44...50])
      tx.mrna_size.should eq(30)
      tx.cds_size.should eq(21)
      tx.codon_count.should eq(7)
      tx.span.to_range.should eq(10...50)
      tx.exons.all?(&.strand.forward?).should be_true
    end

    it "swaps the UTRs on the reverse strand" do
      tx = reverse_tx
      tx.utr5.map(&.to_range).should eq([47...50])
      tx.utr3.map(&.to_range).should eq([10...16])
      tx.cds_spans.map(&.to_range).should eq([16...30, 40...47])
      tx.introns.map(&.to_range).should eq([30...40])
      tx.exons_in_order.map(&.to_range).should eq([40...50, 10...30])
    end

    it "has no CDS, UTRs, or protein when noncoding" do
      tx = forward_tx(cds: nil)
      tx.coding?.should be_false
      tx.cds_spans.should be_empty
      tx.utr5.should be_empty
      tx.utr3.should be_empty
      tx.cds_size.should eq(0)
      tx.codon_count.should eq(0)
      tx.protein(FORWARD).seq.should eq("")
      tx.genomic_to_cds?(15).should be_nil
      tx.region(15).should eq(Bio::GeneModel::Region::Noncoding)
    end

    it "rejects invalid transcripts" do
      span = ->(a : Int32, b : Int32) { Bio::Span.new(a, b) }
      forward = Bio::Strand::Forward
      expect_raises(ArgumentError, /no exons/) { Bio::GeneModel::Transcript.new("t", "c", forward, [] of Bio::Span) }
      expect_raises(ArgumentError, /overlapping/) { Bio::GeneModel::Transcript.new("t", "c", forward, [span.call(0, 10), span.call(9, 20)]) }
      expect_raises(ArgumentError, /empty exon/) { Bio::GeneModel::Transcript.new("t", "c", forward, [span.call(5, 5)]) }
      expect_raises(ArgumentError, /Forward or Reverse/) { Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Unstranded, [span.call(0, 10)]) }
      expect_raises(ArgumentError, /Forward or Reverse/) { Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Unknown, [span.call(0, 10)]) }
      expect_raises(ArgumentError, /does not start and end in exons/) do
        Bio::GeneModel::Transcript.new("t", "c", forward, [span.call(0, 10), span.call(20, 30)], cds: span.call(5, 25).copy_with(start: 12))
      end
      expect_raises(ArgumentError, /does not start and end in exons/) do
        Bio::GeneModel::Transcript.new("t", "c", forward, [span.call(0, 10), span.call(20, 30)], cds: span.call(5, 15))
      end
      expect_raises(ArgumentError, /Phase must be/) { Bio::GeneModel::Transcript.new("t", "c", forward, [span.call(0, 10)], cds: span.call(1, 5), phase: 3) }
      expect_raises(ArgumentError, /phase but no CDS/) { Bio::GeneModel::Transcript.new("t", "c", forward, [span.call(0, 10)], phase: 1) }
      expect_raises(ArgumentError, /empty CDS/) { Bio::GeneModel::Transcript.new("t", "c", forward, [span.call(0, 10)], cds: span.call(4, 4)) }
    end

    it "accepts exons that touch and a CDS that ends at an exon end" do
      tx = Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Forward, [Bio::Span.new(0, 5), Bio::Span.new(5, 9)], cds: Bio::Span.new(0, 9))
      tx.introns.should be_empty
      tx.mrna_size.should eq(9)
    end
  end

  describe "genomic ↔ mRNA" do
    it "numbers the forward strand from the first exon" do
      tx = forward_tx
      tx.genomic_to_mrna?(10).should eq(0)
      tx.genomic_to_mrna?(19).should eq(9)
      tx.genomic_to_mrna?(30).should eq(10) # first base after the junction
      tx.genomic_to_mrna?(49).should eq(29)
    end

    it "numbers the reverse strand from the highest base" do
      tx = reverse_tx
      tx.genomic_to_mrna?(49).should eq(0)
      tx.genomic_to_mrna?(40).should eq(9)
      tx.genomic_to_mrna?(29).should eq(10)
      tx.genomic_to_mrna?(10).should eq(29)
    end

    it "returns nil for introns and positions outside the transcript" do
      [forward_tx, reverse_tx].each do |tx|
        tx.genomic_to_mrna?(-1).should be_nil
        tx.genomic_to_mrna?(9).should be_nil
        tx.genomic_to_mrna?(50).should be_nil
        tx.genomic_to_mrna?(1_000_000_000_000_i64).should be_nil
        tx.mrna_to_genomic?(-1).should be_nil
        tx.mrna_to_genomic?(30).should be_nil
      end
      forward_tx.genomic_to_mrna?(20).should be_nil
      forward_tx.genomic_to_mrna?(29).should be_nil
      reverse_tx.genomic_to_mrna?(30).should be_nil
      reverse_tx.genomic_to_mrna?(39).should be_nil
    end

    it "explains the failure in the raising variants" do
      error = expect_raises(Bio::GeneModel::CoordinateError, /in an intron/) { forward_tx.genomic_to_mrna(25) }
      error.reason.should eq(Bio::GeneModel::Region::Intron)
      expect_raises(Bio::GeneModel::CoordinateError, /outside the transcript/) { forward_tx.genomic_to_mrna(5) }.reason.should eq(Bio::GeneModel::Region::Outside)
      expect_raises(Bio::GeneModel::CoordinateError, /outside 0\.\.\.30/) { forward_tx.mrna_to_genomic(30) }
      forward_tx.genomic_to_mrna(30).should eq(10)
      forward_tx.mrna_to_genomic(10).should eq(30)
    end

    it "round-trips every exon base on both strands and agrees across strands" do
      fwd = forward_tx
      rev = reverse_tx
      (-2..62).each do |position|
        mapped = fwd.genomic_to_mrna?(position)
        mapped.try { |m| fwd.mrna_to_genomic?(m).should eq(position) }
        # Position p on the forward chromosome is 59 - p on its reverse complement.
        rev.genomic_to_mrna?(59 - position).should eq(mapped)
      end
      30.times do |m|
        fwd.mrna_to_genomic?(m).not_nil!.should eq(59 - rev.mrna_to_genomic?(m).not_nil!)
      end
    end

    it "spans a transcript with a single exon" do
      tx = Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Reverse, [Bio::Span.new(100, 110)], cds: Bio::Span.new(102, 108))
      tx.genomic_to_mrna?(109).should eq(0)
      tx.genomic_to_mrna?(100).should eq(9)
      tx.genomic_to_cds?(107).should eq(0)
      tx.genomic_to_cds?(102).should eq(5)
      tx.genomic_to_cds?(108).should be_nil
    end
  end

  describe "regions" do
    it "classifies each position of a forward transcript" do
      tx = forward_tx
      {9 => R::Outside, 10 => R::Utr5, 12 => R::Utr5, 13 => R::Cds, 19 => R::Cds, 20 => R::Intron, 29 => R::Intron,
       30 => R::Cds, 43 => R::Cds, 44 => R::Utr3, 49 => R::Utr3, 50 => R::Outside}.each do |position, region|
        tx.region(position).should eq(region)
      end
    end

    it "classifies each position of a reverse transcript" do
      tx = reverse_tx
      {9 => R::Outside, 10 => R::Utr3, 15 => R::Utr3, 16 => R::Cds, 29 => R::Cds, 30 => R::Intron, 39 => R::Intron,
       40 => R::Cds, 46 => R::Cds, 47 => R::Utr5, 49 => R::Utr5, 50 => R::Outside}.each do |position, region|
        tx.region(position).should eq(region)
      end
    end
  end

  describe "CDS and protein positions" do
    it "maps through the CDS on the forward strand, across the junction" do
      tx = forward_tx
      tx.genomic_to_cds?(13).should eq(0)
      tx.genomic_to_cds?(19).should eq(6)
      tx.genomic_to_cds?(30).should eq(7)
      tx.genomic_to_cds?(43).should eq(20)
      tx.genomic_to_cds?(12).should be_nil # 5' UTR
      tx.genomic_to_cds?(44).should be_nil # 3' UTR
      tx.genomic_to_cds?(25).should be_nil # intron
      tx.cds_to_genomic?(6).should eq(19)
      tx.cds_to_genomic?(7).should eq(30)
      tx.cds_to_genomic?(21).should be_nil
      tx.cds_to_genomic?(-1).should be_nil
      tx.genomic_to_protein?(13).should eq(0)
      tx.genomic_to_protein?(18).should eq(1)
      tx.genomic_to_protein?(19).should eq(2)
      tx.genomic_to_protein?(31).should eq(2)
      tx.genomic_to_protein?(43).should eq(6) # the stop codon is residue 6
      tx.genomic_to_protein?(44).should be_nil
    end

    it "maps through the CDS on the reverse strand" do
      tx = reverse_tx
      tx.genomic_to_cds?(46).should eq(0)
      tx.genomic_to_cds?(40).should eq(6)
      tx.genomic_to_cds?(29).should eq(7)
      tx.genomic_to_cds?(16).should eq(20)
      tx.genomic_to_cds?(47).should be_nil
      tx.genomic_to_cds?(15).should be_nil
      tx.genomic_to_protein?(40).should eq(2)
      tx.genomic_to_protein?(28).should eq(2)
      tx.genomic_to_protein?(16).should eq(6)
    end

    it "agrees between mRNA, CDS, and protein positions" do
      [forward_tx, reverse_tx].each do |tx|
        tx.mrna_to_cds?(2).should be_nil
        tx.mrna_to_cds?(3).should eq(0)
        tx.mrna_to_cds?(23).should eq(20)
        tx.mrna_to_cds?(24).should be_nil
        tx.cds_to_mrna?(0).should eq(3)
        tx.cds_to_mrna?(21).should be_nil
        tx.cds_to_protein?(20).should eq(6)
        tx.cds_to_protein?(21).should be_nil
        tx.protein_to_cds?(2).should eq({6, 9})
        tx.protein_to_cds?(7).should be_nil
        tx.protein_to_cds?(-1).should be_nil
      end
    end

    it "raises for positions with no CDS or protein counterpart" do
      tx = forward_tx
      tx.genomic_to_cds(13).should eq(0)
      expect_raises(Bio::GeneModel::CoordinateError, /5' UTR/) { tx.genomic_to_cds(11) }.reason.should eq(Bio::GeneModel::Region::Utr5)
      expect_raises(Bio::GeneModel::CoordinateError, /3' UTR/) { tx.genomic_to_protein(45) }.reason.should eq(Bio::GeneModel::Region::Utr3)
      expect_raises(Bio::GeneModel::CoordinateError, /intron/) { tx.genomic_to_cds(22) }
    end

    it "gives a codon's genomic spans in transcription order, split at junctions" do
      forward_tx.protein_to_genomic(0).map(&.to_range).should eq([13...16])
      forward_tx.protein_to_genomic(2).map(&.to_range).should eq([19...20, 30...32])
      rev = reverse_tx.protein_to_genomic(2)
      rev.map(&.to_range).should eq([40...41, 28...30])
      rev.all?(&.strand.reverse?).should be_true
      expect_raises(Bio::GeneModel::CoordinateError, /7 codons/) { forward_tx.protein_to_genomic(7) }
      expect_raises(Bio::GeneModel::CoordinateError) { forward_tx.protein_to_genomic(-1) }
    end

    it "splits a codon over three one-base exons" do
      tx = Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Forward,
        [Bio::Span.new(0, 1), Bio::Span.new(5, 6), Bio::Span.new(9, 12)], cds: Bio::Span.new(0, 12))
      tx.protein_to_genomic(0).map(&.to_range).should eq([0...1, 5...6, 9...10])
      tx.protein_to_genomic(0).size.should eq(3)
      tx.codon_count.should eq(1) # the two bases left over are a partial codon
      tx.partial_3?.should be_true
    end

    it "projects mRNA intervals" do
      tx = forward_tx
      tx.mrna_range_to_genomic(8, 12).map(&.to_range).should eq([18...20, 30...32])
      tx.mrna_range_to_genomic(5, 5).should be_empty
      tx.mrna_range_to_genomic(0, 30).map(&.to_range).should eq([10...20, 30...50])
      expect_raises(Bio::GeneModel::CoordinateError) { tx.mrna_range_to_genomic(0, 31) }
      expect_raises(Bio::GeneModel::CoordinateError) { tx.mrna_range_to_genomic(4, 3) }
      reverse_tx.mrna_range_to_genomic(8, 12).map(&.to_range).should eq([40...42, 28...30])
    end
  end

  describe "partial CDS" do
    it "skips a leading partial codon (phase 1)" do
      tx = forward_tx(phase: 1)
      tx.partial_5?.should be_true
      tx.codon_count.should eq(6)
      tx.cds_to_protein?(0).should be_nil
      tx.cds_to_protein?(1).should eq(0)
      tx.cds_to_protein?(3).should eq(0)
      tx.cds_to_protein?(4).should eq(1)
      tx.cds_to_protein?(18).should eq(5)
      tx.cds_to_protein?(19).should be_nil # trailing partial codon
      tx.cds_to_protein?(20).should be_nil
      tx.partial_3?.should be_true
      tx.protein_to_cds?(0).should eq({1, 4})
      tx.genomic_to_protein?(13).should be_nil
      tx.genomic_to_protein?(14).should eq(0)
      tx.protein_to_genomic(0).map(&.to_range).should eq([14...17])
      tx.protein(FORWARD).seq.should eq("WPNGMA")
    end

    it "skips two leading bases (phase 2)" do
      tx = forward_tx(phase: 2)
      tx.codon_count.should eq(6)
      tx.cds_to_protein?(1).should be_nil
      tx.cds_to_protein?(2).should eq(0)
      tx.cds_to_protein?(19).should eq(5)
      tx.cds_to_protein?(20).should be_nil
      tx.protein(FORWARD).seq.should eq("GQMAWL")
    end

    it "treats a CDS without a stop codon as 3' partial" do
      tx = forward_tx(cds: 13...42)
      tx.cds_size.should eq(19)
      tx.codon_count.should eq(6)
      tx.partial_3?.should be_true
      tx.partial_5?.should be_false
      tx.cds_to_protein?(17).should eq(5)
      tx.cds_to_protein?(18).should be_nil
      tx.protein(FORWARD).seq.should eq("MAKWHG")
      forward_tx.partial_3?.should be_false
    end

    it "keeps a CDS shorter than one codon without a protein" do
      tx = Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Forward, [Bio::Span.new(0, 10)], cds: Bio::Span.new(2, 4))
      tx.codon_count.should eq(0)
      tx.genomic_to_protein?(2).should be_nil
      tx.protein("ccatggaaaa").seq.should eq("")
    end

    it "applies the phase on the reverse strand to the first CDS base in transcription order" do
      tx = reverse_tx(phase: 1)
      tx.genomic_to_cds?(46).should eq(0)
      tx.genomic_to_protein?(46).should be_nil
      tx.genomic_to_protein?(45).should eq(0)
      tx.protein(REVERSE).seq.should eq("WPNGMA")
    end
  end

  describe "sequences" do
    it "splices the mRNA, CDS, and protein of the forward strand" do
      tx = forward_tx
      tx.mrna(FORWARD).seq.should eq("gggatggccaaatggcatggctaagggggg")
      tx.cds_sequence(FORWARD).seq.should eq("atggccaaatggcatggctaa")
      tx.protein(FORWARD).seq.should eq("MAKWHG")
      tx.protein(FORWARD, stop: true).seq.should eq("MAKWHG*")
    end

    it "gives the same sequences from the reverse strand of the reverse complement" do
      tx = reverse_tx
      tx.mrna(REVERSE).seq.should eq(forward_tx.mrna(FORWARD).seq)
      tx.cds_sequence(REVERSE).seq.should eq("atggccaaatggcatggctaa")
      tx.protein(REVERSE).seq.should eq("MAKWHG")
    end

    it "accepts a Sequence, an NA, or a String, and keeps the case-insensitive result" do
      tx = forward_tx
      tx.mrna(Bio::Sequence.new(FORWARD.upcase)).seq.should eq(tx.mrna(FORWARD).seq)
      tx.mrna(Bio::Sequence::NA.new(FORWARD)).seq.should eq(tx.mrna(FORWARD).seq)
    end

    it "agrees with every mapped position" do
      [{forward_tx, FORWARD}, {reverse_tx, REVERSE}].each do |tx, chromosome|
        mrna = tx.mrna(chromosome).seq
        na = Bio::Sequence::NA.new(chromosome)
        mrna.size.times do |m|
          genomic = tx.mrna_to_genomic?(m).not_nil!
          base = na.seq[genomic].to_s
          base = Bio::Sequence::NA.new(base).forward_complement.seq if tx.strand.reverse?
          mrna[m].to_s.should eq(base)
        end
      end
    end

    it "agrees with the v1 feature locations and translation" do
      forward = Bio::Feature.new("CDS", "join(14..20,31..44)")
      reverse = Bio::Feature.new("CDS", "complement(join(17..30,41..47))")
      Bio::Sequence::NA.new(FORWARD).splice(forward.locations).seq.should eq(forward_tx.cds_sequence(FORWARD).seq)
      Bio::Sequence::NA.new(REVERSE).splice(reverse.locations).seq.should eq(reverse_tx.cds_sequence(REVERSE).seq)
      Bio::Sequence::NA.new(FORWARD).splice(forward.locations).translate.seq.should eq(forward_tx.protein(FORWARD, stop: true).seq)
      forward_tx.cds_spans.should eq(forward.locations.spans.map { |s| s.copy_with(strand: Bio::Strand::Forward) })
      reverse_tx.cds_spans.map(&.to_range).sort_by(&.begin).should eq(reverse.locations.spans.map(&.to_range).sort_by(&.begin))
    end

    it "uses the codon table and keeps internal stops" do
      tx = Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Forward, [Bio::Span.new(0, 9)], cds: Bio::Span.new(0, 9), table: 11)
      tx.protein("atgtgatag").seq.should eq("M*")
      mito = Bio::GeneModel::Transcript.new("t", "c", Bio::Strand::Forward, [Bio::Span.new(0, 9)], cds: Bio::Span.new(0, 9), table: 2)
      mito.protein("atgtgaaaa").seq.should eq("MWK")
    end

    it "raises when an exon lies past the chromosome" do
      expect_raises(IndexError) { forward_tx.mrna("cccccccccc") }
    end
  end
end

describe Bio::GeneModel::Gene do
  it "groups transcripts, finds its span and its canonical transcript" do
    short = Bio::GeneModel::Transcript.new("short", "chr1", Bio::Strand::Forward, [Bio::Span.new(10, 20)], cds: Bio::Span.new(12, 18))
    long = forward_tx
    noncoding = Bio::GeneModel::Transcript.new("nc", "chr1", Bio::Strand::Forward, [Bio::Span.new(0, 100)])
    gene = Bio::GeneModel::Gene.new("g1", [short, long, noncoding], symbol: "ABC")
    gene.span.to_range.should eq(0...100)
    gene.canonical.id.should eq("fwd")
    gene["short"].id.should eq("short")
    gene["nope"]?.should be_nil
    expect_raises(KeyError) { gene["nope"] }
    gene.symbol.should eq("ABC")
  end

  it "falls back to the longest mRNA when no transcript codes" do
    a = Bio::GeneModel::Transcript.new("a", "c", Bio::Strand::Forward, [Bio::Span.new(0, 10)])
    b = Bio::GeneModel::Transcript.new("b", "c", Bio::Strand::Forward, [Bio::Span.new(0, 30)])
    Bio::GeneModel::Gene.new("g", [a, b]).canonical.id.should eq("b")
  end

  it "rejects transcripts from another chromosome or strand, or none" do
    fwd = forward_tx
    other_chrom = Bio::GeneModel::Transcript.new("x", "chr2", Bio::Strand::Forward, [Bio::Span.new(0, 10)])
    expect_raises(ArgumentError, /does not match gene/) { Bio::GeneModel::Gene.new("g", [fwd, other_chrom]) }
    expect_raises(ArgumentError, /does not match gene/) { Bio::GeneModel::Gene.new("g", [fwd, reverse_tx]) }
    expect_raises(ArgumentError, /no transcripts/) { Bio::GeneModel::Gene.new("g", [] of Bio::GeneModel::Transcript) }
  end
end

describe Bio::GeneModel::Chromosome do
  it "orders genes and finds them by position and overlap" do
    a = Bio::GeneModel::Gene.new("a", [Bio::GeneModel::Transcript.new("ta", "chr1", Bio::Strand::Forward, [Bio::Span.new(50, 80)])])
    b = Bio::GeneModel::Gene.new("b", [Bio::GeneModel::Transcript.new("tb", "chr1", Bio::Strand::Reverse, [Bio::Span.new(10, 60)])])
    chromosome = Bio::GeneModel::Chromosome.new("chr1", [a, b], 100_i64)
    chromosome.genes.to_a.map(&.id).should eq(["b", "a"])
    chromosome.genes_at(55).map(&.id).sort!.should eq(["a", "b"])
    chromosome.genes_at(60).map(&.id).should eq(["a"])
    chromosome.genes_at(80).should be_empty
    chromosome.genes_overlapping(Bio::Span.new(60, 70)).map(&.id).should eq(["a"])
    chromosome.genes_overlapping(Bio::Span.new(80, 90)).should be_empty
    chromosome["a"].id.should eq("a")
    chromosome["zz"]?.should be_nil
    expect_raises(KeyError) { chromosome["zz"] }
    chromosome.transcripts.map(&.id).should eq(["tb", "ta"])
  end

  it "rejects a gene past the chromosome end or on another chromosome" do
    gene = Bio::GeneModel::Gene.new("a", [Bio::GeneModel::Transcript.new("ta", "chr1", Bio::Strand::Forward, [Bio::Span.new(50, 80)])])
    expect_raises(ArgumentError, /past chr1/) { Bio::GeneModel::Chromosome.new("chr1", [gene], 79_i64) }
    expect_raises(ArgumentError, /is on chr1, not chr2/) { Bio::GeneModel::Chromosome.new("chr2", [gene]) }
    Bio::GeneModel::Chromosome.new("chr1", [gene], 80_i64).length.should eq(80)
  end
end

describe Bio::GeneModel::Annotation do
  it "builds chromosomes and genes from transcripts" do
    t1 = Bio::GeneModel::Transcript.new("t1", "chr1", Bio::Strand::Forward, [Bio::Span.new(0, 10)])
    t2 = Bio::GeneModel::Transcript.new("t2", "chr1", Bio::Strand::Forward, [Bio::Span.new(0, 20)])
    t3 = Bio::GeneModel::Transcript.new("t3", "chr2", Bio::Strand::Reverse, [Bio::Span.new(5, 9)])
    model = Bio::GeneModel::Annotation.from_transcripts([t1, t2, t3], {"t1" => "g", "t2" => "g"}, {"g" => "GENE"}, {"chr1" => 50_i64})
    model.chromosomes.keys.should eq(["chr1", "chr2"])
    model["chr1"].genes.to_a.map(&.id).should eq(["g"])
    model["chr1"]["g"].transcripts.size.should eq(2)
    model["chr1"]["g"].symbol.should eq("GENE")
    model["chr1"].length.should eq(50)
    model["chr2"]["t3"].transcripts.first.id.should eq("t3")
    model.genes.size.should eq(2)
    model.transcript?("t2").try(&.id).should eq("t2")
    model.transcript?("zz").should be_nil
    model["chr3"]?.should be_nil
  end
end
