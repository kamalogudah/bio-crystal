require "compress/gzip"
require "log/spec"
require "../../../spec_helper"

# Original test records; not upstream data.

private DOC_EXAMPLE = <<-GFF
  ##gff-version 3
  ##sequence-region ctg1 1 20
  ctg1\t.\tgene\t2\t18\t.\t+\t.\tID=gene1;Name=demo%3B1
  ctg1\t.\tmRNA\t2\t18\t.\t+\t.\tID=mrna1;Parent=gene1
  ctg1\t.\tCDS\t2\t7\t.\t+\t0\tID=cds1;Parent=mrna1
  ctg1\t.\tCDS\t12\t17\t.\t+\t0\tID=cds1;Parent=mrna1
  ##FASTA
  >ctg1
  GATGAAAGTAGCCCTAAGCT
  GFF

# Two landmarks with features, one circular, and a third sequence without any.
private ANNOTATED = <<-GFF
  ##gff-version 3
  plasmid\t.\tregion\t1\t12\t.\t+\t.\tID=p;Is_circular=true
  plasmid\t.\tgene\t2\t4\t.\t-\t.\tID=pg
  chr\t.\tgene\t3\t8\t.\t+\t.\tID=g1
  ###
  chr\t.\tCDS\t3\t5\t.\t+\t0\tID=c1;Parent=m1
  chr\t.\tmRNA\t3\t8\t.\t+\t.\tID=m1
  chr\t.\tCDS\t7\t8\t.\t+\t0\tID=c1;Parent=m1
  orphan\t.\tgene\t1\t2\t.\t+\t.\tID=o1
  ##FASTA
  >chr chromosome
  AAATGCAGTGGG
  >plasmid
  ACCATGGTTTTT
  >empty
  GFF

describe "Bio::GFF3 embedded FASTA" do
  it "reads the sequences after ##FASTA, with their positions in the whole input" do
    reader = Bio::GFF3::Reader.new(IO::Memory.new(ANNOTATED))
    reader.to_a.size.should eq(7)
    reader.annotation_done?.should be_true
    reader.next.should eq(Iterator::Stop::INSTANCE)

    sequences = reader.sequences.to_a
    sequences.map(&.entry_id).should eq(["chr", "plasmid", "empty"])
    sequences[0].definition.should eq("chr chromosome")
    sequences[0].seq.should eq("AAATGCAGTGGG")
    sequences[0].features.should be_empty
    sequences[2].seq.should eq("")
    reader.sequences.to_a.should be_empty
  end

  it "skips feature lines not yet read, still checking them" do
    reader = Bio::GFF3::Reader.new(IO::Memory.new(ANNOTATED))
    reader.next
    reader.sequences.map(&.entry_id).to_a.should eq(["chr", "plasmid", "empty"])
    reader.to_a.should be_empty

    broken = ANNOTATED.sub("chr\t.\tmRNA\t3\t8", "chr\t.\tmRNA\t8\t3")
    error = expect_raises(Bio::ParseError) { Bio::GFF3::Reader.new(IO::Memory.new(broken)).sequences.to_a }
    error.line_number.should eq(7)
  end

  it "starts the FASTA section at a '>' line without ##FASTA" do
    text = "##gff-version 3\nc\t.\tgene\t1\t4\t.\t+\t.\tID=g\n>c\nACGT\n"
    reader = Bio::GFF3::Reader.new(IO::Memory.new(text))
    reader.to_a.map(&.id).should eq(["g"])
    reader.sequences.to_a.map(&.seq).should eq(["ACGT"])
  end

  it "has no sequences without a FASTA section" do
    reader = Bio::GFF3::Reader.new(IO::Memory.new("##gff-version 3\nc\t.\tgene\t1\t4\t.\t+\t.\tID=g\n"))
    reader.sequences.to_a.should be_empty
    reader.annotated_sequences.to_a.should be_empty
  end

  it "attaches the features to the sequence named by their seqid" do
    reader = Bio::GFF3::Reader.new(IO::Memory.new(ANNOTATED))
    chr, plasmid, empty = reader.annotated_sequences.to_a

    chr.features.map(&.position).to_a.should eq(["3..8", "join(3..5,7..8)", "3..8"])
    chr.features.map(&.feature).to_a.should eq(["gene", "CDS", "mRNA"])
    chr.topology.should eq(Bio::Topology::Linear)
    chr.splice(chr.features[1]).seq.should eq("ATGAG")
    chr.splice(chr.features[1]).translate.seq.should eq("M")

    plasmid.topology.should eq(Bio::Topology::Circular)
    plasmid.features.map(&.position).to_a.should eq(["1..12", "complement(2..4)"])
    plasmid.splice(plasmid.features[1]).seq.should eq("TGG")
    plasmid.features[0]["Is_circular"].should eq("true")

    empty.features.should be_empty
    empty.topology.should eq(Bio::Topology::Linear)
  end

  it "reports FASTA errors with positions in the whole input" do
    text = "##gff-version 3\n##FASTA\n>c\nAC1GT\n"
    error = expect_raises(Bio::ParseError) { Bio::GFF3::Reader.new(IO::Memory.new(text)).sequences.to_a }
    error.message.should eq("Invalid sequence character '1' (format FASTA, line 4, byte 29, entry c)")

    text = "##gff-version 3\n##FASTA\nc\t.\tgene\t1\t4\t.\t+\t.\t.\n>c\nAC\n"
    error = expect_raises(Bio::ParseError) { Bio::GFF3::Reader.new(IO::Memory.new(text)).sequences.to_a }
    error.line_number.should eq(3)
    error.byte_offset.should eq(24)

    Log.capture("bio.fasta") do |logs|
      text = "##gff-version 3\n##FASTA\n>c\nAC1GT\n"
      Bio::GFF3::Reader.new(IO::Memory.new(text), lenient: true).sequences.first.seq.should eq("ACGT")
      logs.next(:warn, /\AInvalid sequence character '1' .*line 4, byte 29/)
    end
  end

  it "reads the FASTA section at every chunk size and through gzip" do
    expected = Bio::GFF3::Reader.new(IO::Memory.new(ANNOTATED)).annotated_sequences.to_a
    [1, 2, 5, 13].each do |size|
      Bio::GFF3::Reader.new(ChunkedIO.new(IO::Memory.new(ANNOTATED), size)).annotated_sequences.to_a.should eq(expected)
    end

    compressed = IO::Memory.new
    Compress::Gzip::Writer.open(compressed) { |gzip| gzip << ANNOTATED }
    Bio::GFF3::Reader.new(IO::Memory.new(compressed.to_slice)).annotated_sequences.to_a.should eq(expected)
  end

  it "matches the documented example" do
    reader = Bio::GFF3::Reader.new(IO::Memory.new(DOC_EXAMPLE))
    reader.to_a.map { |record| {record.type, record.span.to_range, record.parent_ids} }.should eq([
      {"gene", 1...18, [] of String}, {"mRNA", 1...18, ["gene1"]},
      {"CDS", 1...7, ["mrna1"]}, {"CDS", 11...17, ["mrna1"]},
    ])
    reader.sequence_regions.first.span.to_range.should eq(0...20)

    reader = Bio::GFF3::Reader.new(IO::Memory.new(DOC_EXAMPLE))
    block = reader.blocks.first
    gene = block["gene1"]
    gene.name.should eq("demo;1")
    block.children(gene).map(&.id).should eq(["mrna1"])
    block["cds1"].to_feature.position.should eq("join(2..7,12..17)")

    reader = Bio::GFF3::Reader.new(IO::Memory.new(DOC_EXAMPLE))
    record = reader.annotated_sequences.first
    cds = record.splice(record.features.last)
    cds.seq.should eq("ATGAAACCCTAA")
    cds.translate.seq.should eq("MKP*")
  end
end
