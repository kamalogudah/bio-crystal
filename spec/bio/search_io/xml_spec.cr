require "../../spec_helper"
require "../../../src/bio-crystal/bio/search_io/xml"

# BLAST XML2 and InterProScan XML, on original fixtures of invented sequences
# (see LICENSES/provenance.md); no upstream fixture is imported.

private alias SIO = Bio::SearchIO

private def cross(name : String) : String
  File.read(fixture_path("search_io", "cross", name))
end

# A BLAST XML2 document with *search* as the body of one `<Search>`.
private def xml2(search : String, report_extra : String = "") : String
  <<-XML
    <?xml version="1.0"?>
    <BlastXML2 xmlns="http://www.ncbi.nlm.nih.gov">
    <BlastOutput2><report><Report>
    <program>blastx</program><version>BLASTX 2.16.0+</version><reference>A reference.</reference>
    <search-target><Target><db>nr</db></Target></search-target>
    <params><Parameters><matrix>BLOSUM62</matrix><expect>0.05</expect><gap-open>11</gap-open><gap-extend>1</gap-extend><filter>F</filter></Parameters></params>
    #{report_extra}
    <results><Results><search><Search>#{search}</Search></search></Results></results>
    </Report></report></BlastOutput2>
    </BlastXML2>
    XML
end

describe "BLAST XML2" do
  describe "a nucleotide search" do
    result = SIO.read(cross("fwd.xml2"))

    it "reads the report header, query, and statistics" do
      {result.format, result.program, result.version, result.db}.should eq(
        {SIO::Format::BlastXML2, "blastn", "BLASTN 2.16.0+", "t"})
      {result.id, result.description, result.seq_len, result.iteration, result.message}.should eq(
        {"Query_1", "qx invented cross-format query", 100, 1, nil})
      result.parameters.should eq({"expect" => 10_i64, "sc_match" => 1_i64, "sc_mismatch" => -2_i64,
                                   "gap_open" => 0_i64, "gap_extend" => 0_i64, "filter" => "L;m;"})
      result.statistics.should eq({"db_num" => 1_i64, "db_len" => 500_i64, "hsp_len" => 9_i64,
                                   "eff_space" => 44100_i64, "kappa" => 0.41, "lambda" => 1.33, "entropy" => 0.62})
    end

    it "reads the hit and HSP" do
      hit = result.hits.first
      {hit.id, hit.accession, hit.description, hit.seq_len, hit.attributes["num"]}.should eq(
        {"tx", "tx", "invented cross-format target", 500, 1})
      hsp = hit.hsps.first
      {hsp.num, hsp.score, hsp.bitscore, hsp.evalue}.should eq({1, 60.0, 111.0, 3e-27})
      {hsp.identity_count, hsp.positive_count, hsp.gap_count, hsp.align_len, hsp.percent_identity}.should eq({60, 60, 0, 60, 100.0})
      hsp.query_seq.should eq("ACGTTGCAAC" * 6)
      hsp.midline.should eq("|" * 60)
    end
  end

  it "reads a hit with no frames: frames are nil for BLASTN" do
    hsp = SIO.read(cross("fwd.xml2")).hsps.first
    {hsp.query_frame, hsp.hit_frame}.should eq({nil, nil})
  end

  it "takes the strand from the Minus element or from from > to, whichever the file uses" do
    {"hit-from>400</hit-from><hit-to>341" => "400/341", "hit-from>341</hit-from><hit-to>400" => "341/400"}.each_key do |swap|
      text = cross("rev.xml2").sub(/hit-from>400<\/hit-from>\s*<hit-to>341/, swap)
      hsp = SIO.read(text).hsps.first
      hsp.hit_span.not_nil!.to_range.should eq(340...400)
      hsp.hit_span.not_nil!.strand.should eq(Bio::Strand::Reverse)
      hsp.query_span.strand.should eq(Bio::Strand::Forward)
    end
    plain = cross("rev.xml2").sub("<hit-strand>Minus</hit-strand>", "<hit-strand>Plus</hit-strand>")
    SIO.read(plain).hsps.first.hit_span.not_nil!.strand.should eq(Bio::Strand::Reverse)
  end

  it "reads translated frames and marks a negative frame as the reverse strand" do
    search = <<-S
      <query-id>Query_1</query-id><query-title>nt query</query-title><query-len>300</query-len>
      <hits><Hit><num>1</num><description><HitDescr><id>P1</id><accession>P1</accession><title>a protein</title>
      <taxid>9606</taxid><sciname>Homo sapiens</sciname></HitDescr><HitDescr><id>P2</id><accession>P2</accession>
      <title>the same protein</title></HitDescr></description><len>100</len>
      <hsps><Hsp><num>1</num><bit-score>50.1</bit-score><score>118</score><evalue>2e-8</evalue>
      <identity>20</identity><positive>25</positive><query-from>10</query-from><query-to>120</query-to>
      <query-frame>-2</query-frame><hit-from>5</hit-from><hit-to>41</hit-to><hit-frame>0</hit-frame>
      <align-len>37</align-len><gaps>0</gaps><qseq>M</qseq><hseq>M</hseq><midline>M</midline></Hsp></hsps></Hit></hits>
      S
    result = SIO.read(xml2(search))
    {result.program, result.version, result.db, result.attributes["reference"]}.should eq({"blastx", "BLASTX 2.16.0+", "nr", "A reference."})
    hit = result.hits.first
    {hit.id, hit.description, hit.attributes["taxid"], hit.attributes["sciname"], hit.attributes["descriptions"]}.should eq(
      {"P1", "a protein", "9606", "Homo sapiens", 2})
    hsp = hit.hsps.first
    {hsp.query_frame, hsp.hit_frame}.should eq({-2, 0})
    hsp.query_span.to_range.should eq(9...120)
    hsp.query_span.strand.should eq(Bio::Strand::Reverse)
    hsp.hit_span.not_nil!.strand.should eq(Bio::Strand::Forward)
  end

  it "reads a search without hits and its message" do
    result = SIO.read(xml2("<query-id>Query_2</query-id><query-title>orphan</query-title><query-len>50</query-len><hits></hits><message>No hits found</message>"))
    {result.empty?, result.message, result.id}.should eq({true, "No hits found", "Query_2"})
    SIO.read(xml2("<query-id>Q</query-id>")).empty?.should be_true
  end

  it "reads a search of a PSI-BLAST report by its iteration" do
    iterations = <<-X
      <iterations><Iteration><iter-num>1</iter-num><search><Search><query-id>Q</query-id><query-len>9</query-len></Search></search></Iteration>
      <Iteration><iter-num>2</iter-num><search><Search><query-id>Q</query-id><query-len>9</query-len></Search></search></Iteration></iterations>
      X
    text = xml2("<query-id>Q</query-id>").sub("<results><Results>", "<results><Results>#{iterations}")
    SIO.parse(text).map(&.iteration).should eq([1, 1, 2])
  end

  it "reads one result per BlastOutput2, as -outfmt 14 and 16 write several queries" do
    one = cross("fwd.xml2")
    body = one[/<BlastOutput2>.*<\/BlastOutput2>/m].not_nil!
    text = one.sub(body, body + "\n" + body.sub("Query_1", "Query_2"))
    SIO.parse(text).map(&.id).should eq(%w[Query_1 Query_2])
  end

  it "rejects malformed XML, a Report without Results, and an HSP without what it needs" do
    expect_raises(Bio::ParseError, /BLAST XML2/) { SIO.parse("<BlastXML2><BlastOutput2><report>", SIO::Format::BlastXML2) }
    expect_raises(Bio::ParseError, "without a Report") { SIO.parse("<BlastXML2><BlastOutput2></BlastOutput2></BlastXML2>", SIO::Format::BlastXML2) }
    expect_raises(Bio::ParseError, "Report without Results") do
      SIO.parse("<BlastXML2><BlastOutput2><report><Report><program>x</program></Report></report></BlastOutput2></BlastXML2>", SIO::Format::BlastXML2)
    end
    text = cross("fwd.xml2")
    expect_raises(Bio::ParseError, "Hsp without evalue") { SIO.parse(text.sub(/<evalue>.*<\/evalue>/, "")) }
    expect_raises(Bio::ParseError, %(Invalid bit-score "high")) { SIO.parse(text.sub("<bit-score>111.0", "<bit-score>high")) }
    error = expect_raises(Bio::ParseError, "Invalid query-from") { SIO.parse(text.sub("<query-from>11", "<query-from>x")) }
    error.entry_id.should eq("Query_1")
    expect_raises(Bio::ParseError, /Invalid Hsp coordinates/) { SIO.parse(text.sub("<query-from>11", "<query-from>0")) }
  end

  it "ignores external entities" do
    text = %(<?xml version="1.0"?><!DOCTYPE x [<!ENTITY e SYSTEM "file:///etc/passwd">]>) +
           %(<BlastXML2><BlastOutput2><report><Report><program>&e;</program></Report></report></BlastOutput2></BlastXML2>)
    expect_raises(Bio::ParseError) { SIO.parse(text, SIO::Format::BlastXML2) }
  end
end

describe "BLAST XML (-outfmt 5)" do
  it "reads through SearchIO with the same result as Bio::Blast" do
    text = File.read(fixture_path("blast", "blastn.xml"))
    results = SIO.parse(text)
    results.each(&.format.should(eq(SIO::Format::BlastXML)))
    by_hand = Bio::Blast.reports(text).flat_map { |report| SIO::BlastAdapter.adapt(report) }
    results.map(&.id).should eq(by_hand.map(&.id))
    results.map(&.hits.size).should eq(by_hand.map(&.hits.size))
    results.first.hits.first.hsps.first.query_span.to_range.should eq(0...693)
  end
end

describe "InterProScan XML" do
  results = SIO.parse(File.read(fixture_path("search_io", "interproscan", "toy.xml")))

  it "makes one result per protein" do
    results.map(&.id).should eq(%w[toyp1 toyp2])
    first = results.first
    {first.format, first.program, first.version, first.description, first.seq_len}.should eq(
      {SIO::Format::InterProScanXML, "InterProScan", "5.67-99.0", "invented protein", 50})
    first.attributes["md5"].should eq("0123456789abcdef0123456789abcdef")
  end

  it "makes a hit of each match, with the signature and entry it names" do
    hit = results.first["TOY001"]
    {hit.accession, hit.description, hit.evalue, hit.bitscore}.should eq({"TOY001", "Toy domain", 1.2e-10, 37.8})
    {hit.attributes["match_type"], hit.attributes["library"], hit.attributes["library_version"],
     hit.attributes["model_ac"], hit.attributes["entry_ac"], hit.attributes["entry_type"],
     hit.attributes["signature_name"]}.should eq({"hmmer3-match", "PFAM", "35.0", "TOY001", "IPR000001", "DOMAIN", "Toy"})
    results.first["PR00001"].attributes["match_type"].should eq("fingerprints-match")
  end

  it "makes an HSP of each location, with the HMM range as the hit when the location has one" do
    hsp = results.first["TOY001"].hsps.first
    hsp.query_span.to_range.should eq(4...44)
    hsp.hit_span.not_nil!.to_range.should eq(0...40)
    {hsp.score, hsp.bitscore, hsp.evalue}.should eq({37.8, 37.8, 1.5e-10})
    {hsp.attributes["env_start"], hsp.attributes["env_end"], hsp.attributes["hmm_bounds"], hsp.attributes["hmm_length"]}.should eq(
      {"3", "45", "COMPLETE", "40"})
    fingerprints = results.first["PR00001"].hsps
    fingerprints.map { |location| location.query_span.to_range }.to_a.should eq([1...9, 29...38])
    fingerprints.first.hit_span.should be_nil
    {fingerprints.first.score, fingerprints.first.bitscore, fingerprints.first.evalue}.should eq({55.1, nil, 3.0e-5})
    fingerprints.first.attributes["motifNumber"].should eq("1")
  end

  it "reads discontinuous locations as several fragments" do
    hsp = results[1]["TOY002"].hsps.first
    hsp.fragments.map(&.query_span).map(&.to_range).to_a.should eq([1...8, 11...17])
    hsp.fragments.map { |fragment| fragment.attributes["dc_status"] }.to_a.should eq(["CONTINUOUS", "C_TERMINAL_DISC"])
    hsp.query_span.to_range.should eq(1...17)
    hsp.hit_span.should be_nil
  end

  it "rejects a location without coordinates and a match without a signature" do
    text = File.read(fixture_path("search_io", "interproscan", "toy.xml"))
    expect_raises(Bio::ParseError, "without start") { SIO.parse(text.sub(%( start="5"), "")) }
    expect_raises(Bio::ParseError, %(Invalid end "x")) { SIO.parse(text.sub(%(end="44"), %(end="x"))) }
    expect_raises(Bio::ParseError, /Invalid location 0..9/) { SIO.parse(text.sub(%(start="2" end="9"), %(start="0" end="9"))) }
    expect_raises(Bio::ParseError, "without a signature") do
      SIO.parse("<protein-matches><protein><xref id=\"p\"/><matches><x-match><locations/></x-match></matches></protein></protein-matches>")
    end
  end

  it "reads a protein without matches or a sequence" do
    text = "<protein-matches><protein><xref id=\"p\" name=\"p\"/></protein></protein-matches>"
    result = SIO.read(text)
    {result.id, result.description, result.seq_len, result.empty?, result.version}.should eq({"p", nil, nil, true, nil})
  end

  it "needs the XML file to read XML formats at all (see selective_require_spec)" do
    # This spec file requires it; the failure without it is checked in search_io_spec.
    SIO::Format::InterProScanXML.xml?.should be_true
  end
end
