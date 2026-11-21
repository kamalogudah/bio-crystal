require "../spec_helper"
require "log/spec"

private GFF_FORWARD = <<-GFF
  ##gff-version 3
  ctg1\t.\tgene\t11\t50\t.\t+\t.\tID=g1;Name=demo
  ctg1\t.\tmRNA\t11\t50\t.\t+\t.\tID=t1;Parent=g1
  ctg1\t.\texon\t11\t20\t.\t+\t.\tParent=t1
  ctg1\t.\texon\t31\t50\t.\t+\t.\tParent=t1
  ctg1\t.\tCDS\t14\t20\t.\t+\t0\tID=c1;Parent=t1
  ctg1\t.\tCDS\t31\t44\t.\t+\t0\tID=c1;Parent=t1
  GFF

private def model(gff : String, **options) : Bio::GeneModel::Annotation
  Bio::GeneModel.from_gff3(Bio::GFF3::Reader.new(IO::Memory.new(gff)).blocks.first, **options)
end

describe "Bio::GeneModel.from_gff3" do
  it "builds a transcript from gene, mRNA, exon, and CDS features" do
    tx = model(GFF_FORWARD)["ctg1"]["g1"]["t1"]
    tx.exons.to_a.map(&.to_range).should eq([10...20, 30...50])
    tx.cds.not_nil!.to_range.should eq(13...44)
    tx.phase.should eq(0)
    tx.strand.should eq(Bio::Strand::Forward)
    model(GFF_FORWARD)["ctg1"]["g1"].symbol.should eq("demo")
    tx.genomic_to_protein?(19).should eq(2)
  end

  it "reads the protein from the ##FASTA section consistently with the GFF3 splice" do
    chrom = "cccccccccc" + "ggg" + "atggcca" + "gtttttttag" + "aatggcatggctaa" + "gggggg" + "tttttttttt"
    reader = Bio::GFF3::Reader.new(IO::Memory.new("#{GFF_FORWARD}\n##FASTA\n>ctg1\n#{chrom}\n"))
    sequence = reader.annotated_sequences.first
    tx = model(GFF_FORWARD)["ctg1"]["g1"]["t1"]
    tx.protein(sequence).seq.should eq("MAKWHG")
    cds_feature = sequence.features.find { |f| f.feature == "CDS" }.not_nil!
    sequence.splice(cds_feature).seq.should eq(tx.cds_sequence(sequence).seq)
    sequence.splice(cds_feature).translate.seq.should eq(tx.protein(sequence, stop: true).seq)
  end

  it "reads the reverse strand and the phase of the first CDS in transcription order" do
    gff = <<-GFF
      ##gff-version 3
      c\t.\tmRNA\t11\t50\t.\t-\t.\tID=t2
      c\t.\texon\t11\t30\t.\t-\t.\tParent=t2
      c\t.\texon\t41\t50\t.\t-\t.\tParent=t2
      c\t.\tCDS\t17\t30\t.\t-\t2\tID=c;Parent=t2
      c\t.\tCDS\t41\t47\t.\t-\t0\tID=c;Parent=t2
      GFF
    tx = model(gff)["c"]["t2"]["t2"]
    tx.strand.should eq(Bio::Strand::Reverse)
    tx.cds.not_nil!.to_range.should eq(16...47)
    tx.phase.should eq(0) # the (higher) exon 41..47 comes first on the - strand
    tx.genomic_to_cds?(46).should eq(0)
  end

  it "takes the phase of the 5'-most CDS line, whichever order they are written in" do
    gff = <<-GFF
      ##gff-version 3
      c\t.\tmRNA\t1\t30\t.\t+\t.\tID=t
      c\t.\tCDS\t21\t30\t.\t+\t1\tID=c;Parent=t
      c\t.\tCDS\t1\t10\t.\t+\t2\tID=c;Parent=t
      GFF
    tx = model(gff)["c"]["t"]["t"]
    tx.phase.should eq(2)
    tx.exons.to_a.map(&.to_range).should eq([0...10, 20...30]) # derived from the CDS lines
  end

  it "derives exons from CDS and UTR children when exons are missing" do
    gff = <<-GFF
      ##gff-version 3
      c\t.\tmRNA\t1\t30\t.\t+\t.\tID=t
      c\t.\tfive_prime_UTR\t1\t4\t.\t+\t.\tParent=t
      c\t.\tCDS\t5\t30\t.\t+\t0\tID=c;Parent=t
      GFF
    tx = model(gff)["c"]["t"]["t"]
    tx.exons.to_a.map(&.to_range).should eq([0...30])
    tx.utr5.map(&.to_range).should eq([0...4])
  end

  it "makes a noncoding transcript from exons only, and a gene of its own for an orphan" do
    gff = <<-GFF
      ##gff-version 3
      c\t.\tlnc_RNA\t5\t40\t.\t+\t.\tID=lnc1;Name=LNC
      c\t.\texon\t5\t10\t.\t+\t.\tParent=lnc1
      c\t.\texon\t20\t40\t.\t+\t.\tParent=lnc1
      GFF
    gene = model(gff)["c"]["lnc1"]
    gene.symbol.should eq("LNC")
    gene["lnc1"].coding?.should be_false
    gene["lnc1"].exons.size.should eq(2)
  end

  it "groups several transcripts under their gene" do
    gff = <<-GFF
      ##gff-version 3
      c\t.\tgene\t1\t100\t.\t-\t.\tID=g
      c\t.\tmRNA\t1\t60\t.\t-\t.\tID=a;Parent=g
      c\t.\texon\t1\t60\t.\t-\t.\tParent=a
      c\t.\tmRNA\t30\t100\t.\t-\t.\tID=b;Parent=g
      c\t.\texon\t30\t100\t.\t-\t.\tParent=b
      GFF
    gene = model(gff)["c"]["g"]
    gene.transcripts.to_a.map(&.id).sort!.should eq(["a", "b"])
    gene.canonical.id.should eq("b")
    gene.span.to_range.should eq(0...100)
  end

  it "rejects transcripts it cannot build, unless lenient" do
    no_exon = "##gff-version 3\nc\t.\tmRNA\t1\t30\t.\t+\t.\tID=t\n"
    unstranded = "##gff-version 3\nc\t.\tmRNA\t1\t30\t.\t.\t.\tID=t\nc\t.\texon\t1\t30\t.\t.\t.\tParent=t\n"
    no_id = "##gff-version 3\nc\t.\tmRNA\t1\t30\t.\t+\t.\tName=x\n"
    bad_cds = "##gff-version 3\nc\t.\tmRNA\t1\t30\t.\t+\t.\tID=t\nc\t.\texon\t1\t10\t.\t+\t.\tParent=t\nc\t.\texon\t21\t30\t.\t+\t.\tParent=t\nc\t.\tCDS\t5\t15\t.\t+\t0\tID=c;Parent=t\n"
    {no_exon => /no exons/, unstranded => /no single \+ or -/, no_id => /no ID/, bad_cds => /does not start and end in exons/}.each do |gff, message|
      expect_raises(ArgumentError, message, "for #{gff.lines[1]}") { model(gff) }
      Log.capture("bio.gene_model") do |logs|
        model(gff, lenient: true).transcripts.should be_empty
        logs.check(:warn, /skipping the transcript/)
      end
    end
  end

  it "reads every block of a reader and keeps lengths" do
    gff = GFF_FORWARD + "\n###\n" + GFF_FORWARD.sub("ctg1", "ctg2").gsub("ctg1", "ctg2").gsub(/ID=(\w+)/) { "ID=#{$1}x" }.gsub("Parent=g1", "Parent=g1x").gsub("Parent=t1", "Parent=t1x")
    model = Bio::GeneModel.from_gff3(Bio::GFF3::Reader.new(IO::Memory.new(gff)))
    model.chromosomes.keys.sort!.should eq(["ctg1", "ctg2"])
    model["ctg2"]["g1x"].symbol.should eq("demo")
    model.transcripts.size.should eq(2)
  end
end
