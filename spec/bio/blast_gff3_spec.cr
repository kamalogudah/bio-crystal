require "../spec_helper"

private def fragment(query : Range(Int32, Int32), hit : Range(Int32, Int32), strand = Bio::Strand::Forward)
  Bio::SearchIO::Fragment.new(query_span: Bio::Span.new(query.begin, query.end, strand: strand), hit_span: Bio::Span.new(hit.begin, hit.end),
    identity_count: 80, align_len: 100)
end

private def result(*hits : Bio::SearchIO::Hit, id : String? = "ctg1 some description")
  Bio::SearchIO::QueryResult.new(format: Bio::SearchIO::Format::BlastTabular, id: id, hits: hits.to_a, program: "blastx")
end

private def converter(**options)
  Bio::GFF3::UniProtConverter.new(**options)
end

describe Bio::GFF3::UniProtConverter do
  swiss = Bio::SearchIO::Hit.new(id: "sp|P12345|KINX_HUMAN", description: "Kinase X", hsps: [
    Bio::SearchIO::HSP.new(num: 1, evalue: 1e-30, bitscore: 120.5, fragments: [fragment(99...399, 9...109)]),
    Bio::SearchIO::HSP.new(num: 2, evalue: 2e-5, bitscore: 40.0, fragments: [fragment(600...690, 200...230)]),
  ])

  it "writes a protein_match parent and a match_part per HSP" do
    records = converter.records([result(swiss)])
    records.map(&.type).should eq(["protein_match", "match_part", "match_part"])
    parent = records[0]
    parent.seqid.should eq("ctg1")
    parent.source.should eq("BLASTX")
    parent.span.to_one_based.should eq({100, 690})
    parent.score.should eq(120.5)
    parent.id.should eq("ctg1.P12345")
    parent.name.should eq("KINX_HUMAN")
    parent["Dbxref"].should eq("UniProtKB:P12345")
    parent["Note"].should eq("Kinase X")
    parent["uniprot_database"].should eq("sp")
    parent["evalue"].should eq("1.0e-30")
    parent.targets.first.target_id.should eq("P12345")
    parent.targets.first.span.to_one_based.should eq({10, 230})
    part = records[1]
    part.id.should eq("ctg1.P12345.1")
    part.parent_ids.should eq(["ctg1.P12345"])
    part.span.to_one_based.should eq({100, 399})
    part.targets.first.span.to_one_based.should eq({10, 109})
    part["identity"].should eq("80.0")
    part["align_length"].should eq("100")
    records[2].span.to_one_based.should eq({601, 690})
    records[2].score.should eq(40.0)
  end

  it "writes valid GFF3 that the reader reads back, with parts joined under their parent" do
    text = converter.to_gff3([result(swiss)])
    text.should start_with("##gff-version 3\nctg1\tBLASTX\tprotein_match\t100\t690\t120.5\t+\t.\tID=ctg1.P12345;")
    block = Bio::GFF3::Reader.new(IO::Memory.new(text)).blocks.first
    parent = block["ctg1.P12345"]
    block.children(parent).map(&.id).should eq(["ctg1.P12345.1", "ctg1.P12345.2"])
  end

  it "keeps the query strand of a reverse-frame hit" do
    hit = Bio::SearchIO::Hit.new(id: "tr|A0A024R161|A0A024R161_HUMAN", hsps: [
      Bio::SearchIO::HSP.new(evalue: 1e-10, bitscore: 50.0, fragments: [fragment(10...70, 0...20, Bio::Strand::Reverse)]),
    ])
    records = converter(source: "mine").records([result(hit)])
    records.map(&.span.strand).should eq([Bio::Strand::Reverse, Bio::Strand::Reverse])
    records[0].source.should eq("mine")
    records[0]["uniprot_database"].should eq("tr")
    records[0]["Note"]?.should be_nil
  end

  it "accepts bare accessions and skips other IDs unless asked not to" do
    bare = Bio::SearchIO::Hit.new(id: "P12345", hsps: swiss.hsps)
    other = Bio::SearchIO::Hit.new(id: "gi|1234|ref|NP_000001.1|", hsps: swiss.hsps)
    converter.records([result(bare)])[0]["Dbxref"].should eq("UniProtKB:P12345")
    converter.records([result(bare)])[0].name.should eq("P12345")
    converter.records([result(other)]).should be_empty
    kept = converter(uniprot_only: false).records([result(other)])
    kept[0].targets.first.target_id.should eq("gi|1234|ref|NP_000001.1|")
    kept[0]["Dbxref"]?.should be_nil
  end

  it "recognizes UniProt IDs" do
    parse = ->(id : String) { Bio::GFF3::UniProtConverter.parse_id(id) }
    parse.call("sp|P12345|KINX_HUMAN").should eq({"sp", "P12345", "KINX_HUMAN"})
    parse.call("tr|A0A024R161|A0A024R161_HUMAN").should eq({"tr", "A0A024R161", "A0A024R161_HUMAN"})
    parse.call("Q9H0H5").should eq({nil, "Q9H0H5", nil})
    parse.call("sp|XYZ|NAME").should be_nil
    parse.call("sp|P12345").should be_nil
    parse.call("UniRef90_P12345").should be_nil
    parse.call("").should be_nil
  end

  it "filters by e-value and identity and drops hits that have nothing left" do
    records = converter(max_evalue: 1e-10).records([result(swiss)])
    records.map(&.type).should eq(["protein_match", "match_part"])
    records[0].span.to_one_based.should eq({100, 399})
    converter(max_evalue: 1e-50).records([result(swiss)]).should be_empty
    converter(min_identity: 90.0).records([result(swiss)]).size.should eq(0) # 80 of 100 identical
    converter(min_identity: 80.0).records([result(swiss)]).size.should eq(3)
  end

  it "skips hits without HSPs or protein spans" do
    empty = Bio::SearchIO::Hit.new(id: "sp|P12345|KINX_HUMAN")
    no_span = Bio::SearchIO::Hit.new(id: "sp|P12345|KINX_HUMAN", hsps: [
      Bio::SearchIO::HSP.new(fragments: [Bio::SearchIO::Fragment.new(query_span: Bio::Span.new(0, 9))]),
    ])
    converter.records([result(empty), result(no_span)]).should be_empty
    converter.to_gff3([] of Bio::SearchIO::QueryResult).should eq("##gff-version 3\n")
  end

  it "uses the program and a default query name when the result lacks them" do
    anonymous = Bio::SearchIO::QueryResult.new(format: Bio::SearchIO::Format::BlastTabular, hits: [swiss])
    records = converter.records([anonymous])
    records[0].seqid.should eq("query")
    records[0].source.should eq("BLAST")
  end

  it "converts real BLAST tabular output through SearchIO" do
    tabular = "ctg1\tsp|P12345|KINX_HUMAN\t88.5\t100\t11\t0\t100\t399\t10\t109\t1e-30\t120.5\n"
    results = Bio::SearchIO.parse(tabular, Bio::SearchIO::Format::BlastTabular)
    records = converter.records(results)
    records[0].type.should eq("protein_match")
    records[0].seqid.should eq("ctg1")
    records[0].targets.first.span.to_one_based.should eq({10, 109})
  end
end
