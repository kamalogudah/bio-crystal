require "../../spec_helper"
require "../../../src/bio-crystal/bio/blast/xml"

private def xml_reports(text : String) : Array(Bio::Blast::Report)
  Bio::Blast::XMLReader.new(IO::Memory.new(text)).to_a
end

private def xml_fixture(name : String) : Array(Bio::Blast::Report)
  Bio::Blast::XMLReader.open(fixture_path("blast", name), &.to_a)
end

private def xml_error(text : String) : Bio::ParseError
  expect_raises(Bio::ParseError) { xml_reports(text) }
end

private def iteration_xml(num : Int32, query : String, hsp : String = HSP_XML) : String
  <<-XML
    <Iteration>
      <Iteration_iter-num>#{num}</Iteration_iter-num>
      <Iteration_query-ID>Query_#{num}</Iteration_query-ID>
      <Iteration_query-def>#{query}</Iteration_query-def>
      <Iteration_query-len>100</Iteration_query-len>
      <Iteration_hits>
        <Hit>
          <Hit_num>1</Hit_num>
          <Hit_id>s1</Hit_id>
          <Hit_def>subject one</Hit_def>
          <Hit_accession>s1</Hit_accession>
          <Hit_len>300</Hit_len>
          <Hit_hsps>
            #{hsp}
          </Hit_hsps>
        </Hit>
      </Iteration_hits>
    </Iteration>
    XML
end

private def document(iterations : String) : String
  <<-XML
    <?xml version="1.0"?>
    <!DOCTYPE BlastOutput PUBLIC "-//NCBI//NCBI BlastOutput/EN" "http://www.ncbi.nlm.nih.gov/dtd/NCBI_BlastOutput.dtd">
    <BlastOutput>
      <BlastOutput_program>blastn</BlastOutput_program>
      <BlastOutput_version>BLASTN 2.16.0+</BlastOutput_version>
      <BlastOutput_db>db</BlastOutput_db>
      <BlastOutput_query-ID>Query_1</BlastOutput_query-ID>
      <BlastOutput_query-def>q1</BlastOutput_query-def>
      <BlastOutput_query-len>100</BlastOutput_query-len>
      <BlastOutput_param><Parameters><Parameters_expect>10</Parameters_expect></Parameters></BlastOutput_param>
      <BlastOutput_iterations>
    #{iterations}
      </BlastOutput_iterations>
    </BlastOutput>

    XML
end

private HSP_XML = <<-XML
  <Hsp>
    <Hsp_num>1</Hsp_num>
    <Hsp_bit-score>180.5</Hsp_bit-score>
    <Hsp_score>200</Hsp_score>
    <Hsp_evalue>1e-50</Hsp_evalue>
    <Hsp_query-from>1</Hsp_query-from>
    <Hsp_query-to>100</Hsp_query-to>
    <Hsp_hit-from>300</Hsp_hit-from>
    <Hsp_hit-to>201</Hsp_hit-to>
    <Hsp_query-frame>1</Hsp_query-frame>
    <Hsp_hit-frame>-1</Hsp_hit-frame>
    <Hsp_midline>    </Hsp_midline>
  </Hsp>
  XML

describe Bio::Blast::XMLReader do
  describe "BLAST+ reports" do
    it "reads one report per query with the document header" do
      reports = xml_fixture("blastp.xml")
      reports.map(&.query_id).should eq(["Query_1", "Query_2", "Query_3"])
      reports.map(&.query_def).should eq([
        "qkin1 invented kinase variant with an insertion and a deletion",
        "qorphan1 invented protein without homologs",
        "qrep1 invented repeat motif",
      ])
      reports.map(&.query_len).should eq([295, 90, 90])
      reports.each do |report|
        report.format.should eq(Bio::Blast::Format::XML)
        {report.program, report.version, report.db}.should eq({"blastp", "BLASTP 2.16.0+", "proteins"})
        {report.matrix, report.expect, report.gap_open, report.gap_extend, report.filter}
          .should eq({"BLOSUM62", 0.001, 11.0, 1.0, "F"})
      end
      reports.map(&.iterations.map(&.num).to_a).should eq([[1], [2], [3]])
    end

    it "reads hits, HSPs, scores, and statistics" do
      kinase = xml_fixture("blastp.xml")[0]
      best = kinase.hits[0]
      {best.num, best.hit_id, best.accession, best.len}.should eq({1, "sp|INV001|KIN1_INVNT", "INV001", 300})
      best.definition.should eq("Invented kinase 1 with a deliberately long description that BLAST must wrap over several lines in its text report OS=Inventia nominata")
      kinase.hits[1].definition.should eq("Invented kinase paralog <isoform 2> & variants OS=Inventia nominata")
      hsp = best.hsps[0]
      {hsp.bit_score, hsp.score, hsp.evalue}.should eq({562.762, 1449, 0.0})
      {hsp.identity, hsp.positive, hsp.gaps, hsp.align_len}.should eq({277, 279, 11, 302})
      {hsp.query_frame, hsp.hit_frame}.should eq({0, 0})
      hsp.qseq.should_not(be_nil).size.should eq(302)
      stats = kinase.statistics
      {stats.db_num, stats.db_len, stats.hsp_len, stats.eff_space}.should eq({4, 1030, 35, 231400.0})
      {stats.kappa, stats.lambda, stats.entropy}.should eq({0.041, 0.267, 0.14})
    end

    it "reads a query without hits" do
      orphan = xml_fixture("blastp.xml")[1]
      orphan.hits.should be_empty
      orphan.message.should eq("No hits found")
    end

    it "keeps reverse-strand hit coordinates and puts negative frames in alignment order" do
      minus = xml_fixture("blastn.xml")[1].hits[0].hsps[1]
      {minus.hit_from, minus.hit_to, minus.hit_frame}.should eq({781, 521, -1})
      minus.hit_span.should eq(Bio::Span.new(520, 781, strand: Bio::Strand::Reverse))
      blastx = xml_fixture("blastx.xml")[0].hits[0].hsps[0]
      {blastx.query_from, blastx.query_to, blastx.query_frame}.should eq({331, 20, -2})
      blastx.query_span.should eq(Bio::Span.new(19, 331, strand: Bio::Strand::Reverse))
    end

    it "makes PSI-BLAST rounds of one query one report" do
      reports = xml_fixture("psiblast.xml")
      reports.map(&.query_id).should eq(["Query_1", "Query_2", "Query_3"])
      reports.map(&.iterations.map(&.num).to_a).should eq([[1, 2], [3], [4, 5]])
      reports[0].iterations[0].hits[0].bit_score.should eq(562.762)
      reports[0].hits[0].bit_score.should eq(523.017)
      reports[0].iterations.map(&.converged?).to_a.should eq([false, false])
    end
  end

  describe "documents" do
    it "keeps whitespace inside values" do
      xml_reports(document(iteration_xml(1, "q1")))[0].hits[0].hsps[0].midline.should eq("    ")
    end

    it "reads documents written one after another" do
      text = document(iteration_xml(1, "q1")) + document(iteration_xml(1, "q2"))
      xml_reports(text).map(&.query_def).should eq(["q1", "q2"])
    end

    it "uses the header's query for iterations without one" do
      text = document(iteration_xml(1, "q1").gsub(/\s*<Iteration_query-[^\n]*/, ""))
      report = xml_reports(text)[0]
      {report.query_id, report.query_def, report.query_len}.should eq({"Query_1", "q1", 100})
    end

    it "streams: returns the first report before reading the whole input" do
      text = document((1..2000).join("\n") { |num| iteration_xml(num, "query #{num}") })
      io = IO::Memory.new(text)
      reader = Bio::Blast::XMLReader.new(io)
      reader.next.as(Bio::Blast::Report).query_def.should eq("query 1")
      io.pos.should be < 200_000
      text.bytesize.should be > 1_500_000
      reader.size.should eq(1999)
    end

    it "does not close the caller's IO unless asked" do
      io = IO::Memory.new(document(iteration_xml(1, "q1")))
      Bio::Blast::XMLReader.new(io).to_a.size.should eq(1)
      io.closed?.should be_false
      reader = Bio::Blast::XMLReader.new(io.rewind, sync_close: true)
      reader.to_a
      reader.close
      io.closed?.should be_true
    end
  end

  describe "errors" do
    it "rejects malformed and truncated XML with its line" do
      text = document(iteration_xml(1, "q1")).sub("</Hit_def>", "</Hit_definition>")
      error = xml_error(text)
      error.message.to_s.should start_with("Malformed XML:")
      error.line_number.should eq(text.lines.index!(&.includes?("</Hit_definition>")) + 1)
      text = document(iteration_xml(1, "q1"))
      xml_error(text[0, text.index!("<Hit_hsps>")]).message.to_s.should start_with("Malformed XML:")
    end

    it "rejects other XML documents, such as BLAST XML2" do
      error = xml_error(%(<?xml version="1.0"?>\n<BlastXML2 xmlns="http://www.ncbi.nlm.nih.gov">\n</BlastXML2>\n))
      error.message.should eq("Expected <BlastOutput>, found <BlastXML2> (only BLAST XML, -outfmt 5, is supported) (format BLAST XML, line 2)")
    end

    it "rejects invalid numbers and HSPs without required fields" do
      text = document(iteration_xml(1, "q1", HSP_XML.sub("<Hsp_score>200", "<Hsp_score>2x0")))
      error = xml_error(text)
      error.message.to_s.should start_with(%(Invalid score "2x0"))
      error.line_number.should eq(text.lines.index!(&.includes?("2x0")) + 1)
      error.entry_id.should eq("q1")
      xml_error(document(iteration_xml(1, "q1", HSP_XML.sub(/\s*<Hsp_evalue>.*/, ""))))
        .message.to_s.should start_with("<Hsp> without Hsp_evalue")
    end

    it "never loads external entities" do
      with_tempdir do |dir|
        secret = File.join(dir, "secret.txt")
        File.write(secret, "TOPSECRET")
        text = document(iteration_xml(1, "&xxe;"))
          .sub(%(<!DOCTYPE BlastOutput PUBLIC "-//NCBI//NCBI BlastOutput/EN" "http://www.ncbi.nlm.nih.gov/dtd/NCBI_BlastOutput.dtd">),
            %(<!DOCTYPE BlastOutput [<!ENTITY xxe SYSTEM "file://#{secret}">]>))
        reports = begin
          xml_reports(text)
        rescue Bio::ParseError
          [] of Bio::Blast::Report
        end
        reports.each { |report| report.query_def.to_s.should_not contain("TOPSECRET") }
      end
    end

    it "rejects an empty document" do
      xml_error("<?xml version=\"1.0\"?>\n").message.to_s.should start_with("Malformed XML:")
    end
  end
end
