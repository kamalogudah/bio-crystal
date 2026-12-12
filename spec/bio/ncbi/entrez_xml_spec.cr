require "../../spec_helper"
require "../../../src/bio/ncbi"

describe Bio::NCBI::DTD do
  it "parses real NCBI eSpell.dtd and egquery.dtd into typed schemas" do
    espell = Bio::NCBI::DTD.parse(File.read(fixture_path("eutils", "eSpell.dtd")), name: "eSpell.dtd")
    espell.root_elements.should eq(["eSpellResult"])
    espell["eSpellResult"].not_nil!.kind.should eq(Bio::NCBI::Schema::Kind::Dictionary)
    espell["SpelledQuery"].not_nil!.kind.should eq(Bio::NCBI::Schema::Kind::List)
    espell["Database"].not_nil!.kind.should eq(Bio::NCBI::Schema::Kind::Text)

    egquery = Bio::NCBI::DTD.parse(File.read(fixture_path("eutils", "egquery.dtd")), name: "egquery.dtd")
    egquery.root_elements.should eq(["Result"])
    egquery["eGQueryResult"].not_nil!.kind.should eq(Bio::NCBI::Schema::Kind::List)
    egquery["ResultItem"].not_nil!.children.keys.should eq(["DbName", "MenuName", "Count", "Status"])
  end

  it "expands parameter entities and parses ATTLIST attributes" do
    dtd_text = <<-DTD
      <!ENTITY % item_fields "Name, Value?">
      <!ELEMENT Entry (%item_fields;)>
      <!ATTLIST Entry id ID #REQUIRED kind (a|b) "a">
      <!ELEMENT Name (#PCDATA)>
      <!ELEMENT Value (#PCDATA)>
      <!ELEMENT Flag EMPTY>
    DTD
    schema = Bio::NCBI::DTD.parse(dtd_text, name: "custom.dtd")
    entry = schema["Entry"].not_nil!
    entry.children["Name"].required?.should be_true
    entry.children["Value"].required?.should be_false
    entry.attributes["id"].required?.should be_true
    entry.attributes["kind"].allowed_values.should eq(["a", "b"])
    entry.attributes["kind"].default_value.should eq("a")
    schema["Flag"].not_nil!.kind.should eq(Bio::NCBI::Schema::Kind::Empty)
  end

  it "raises ParseError on malformed or empty DTD input" do
    expect_raises(Bio::ParseError) { Bio::NCBI::DTD.parse("<!-- only comment -->") }
    expect_raises(Bio::ParseError) { Bio::NCBI::DTD.parse("<!ELEMENT Broken") }
    expect_raises(Bio::ParseError) { Bio::NCBI::DTD.parse("<!ELEMENT Bad INVALID>") }
  end
end

describe Bio::NCBI::XSD do
  it "parses XSD schemas with sequences, choices, attributes, and unbounded lists" do
    xsd = <<-XSD
      <xs:schema xmlns:xs="http://www.w3.org/2001/XMLSchema">
        <xs:complexType name="RecordType">
          <xs:sequence>
            <xs:element name="Title" type="xs:string"/>
            <xs:element name="Tag" type="xs:string" minOccurs="0" maxOccurs="unbounded"/>
          </xs:sequence>
          <xs:attribute name="uid" type="xs:string" use="required"/>
        </xs:complexType>
        <xs:element name="RecordSet">
          <xs:complexType>
            <xs:sequence>
              <xs:element name="Record" type="RecordType" maxOccurs="unbounded"/>
            </xs:sequence>
          </xs:complexType>
        </xs:element>
      </xs:schema>
    XSD

    schema = Bio::NCBI::XSD.parse(xsd, name: "records.xsd")
    schema.source_format.should eq("XSD")
    schema.root_elements.should eq(["RecordSet"])
    schema["RecordSet"].not_nil!.kind.should eq(Bio::NCBI::Schema::Kind::List)
    rec = schema["Record"].not_nil!
    rec.kind.should eq(Bio::NCBI::Schema::Kind::Dictionary)
    rec.repeatable_child?("Tag").should be_true
    rec.repeatable_child?("Title").should be_false
    rec.attributes["uid"].required?.should be_true
  end

  it "raises ParseError on invalid XSD documents" do
    expect_raises(Bio::ParseError) { Bio::NCBI::XSD.parse("<not-a-schema/>") }
    expect_raises(Bio::ParseError) { Bio::NCBI::XSD.parse("<xs:schema xmlns:xs='http://www.w3.org/2001/XMLSchema'/>") }
    expect_raises(Bio::ParseError) { Bio::NCBI::XSD.parse("<xs:schema") }
  end
end

describe Bio::NCBI::EntrezXML do
  it "decodes recorded NCBI XML using DTD schemas, keeping single-item lists as arrays" do
    # Single-ID ESearch result: IdList must stay an Array per DTD even with 1 element.
    single_esearch = <<-XML
      <?xml version="1.0"?>
      <eSearchResult>
        <Count>1</Count>
        <RetMax>1</RetMax>
        <RetStart>0</RetStart>
        <IdList><Id>31278684</Id></IdList>
      </eSearchResult>
    XML
    val = Bio::NCBI::EntrezXML.read(single_esearch, validate: true)
    val["Count"].as_i64.should eq(1_i64)
    val["IdList"].as_a.map(&.as_s).should eq(["31278684"])

    # Real recorded eSpell response validated against built-in eSpell.dtd.
    espell_val = Bio::NCBI::EntrezXML.read(File.read(fixture_path("eutils", "espell_biorubyy.xml")), validate: true)
    espell_val["Database"].as_s.should eq("pubmed")
    espell_val["Query"].as_s.should eq("biorubyy")
    espell_val["CorrectedQuery"].as_s.should eq("bioruby")
    espell_val["SpelledQuery"].as_a.map(&.as_s).should contain("bioruby")

    # Real recorded eGQuery response validated against built-in egquery.dtd.
    egquery_val = Bio::NCBI::EntrezXML.read(File.read(fixture_path("eutils", "egquery_bioruby.xml")), validate: true)
    egquery_val["Term"].as_s.should eq("bioruby")
    items = egquery_val["eGQueryResult"].as_a
    items.size.should be > 10
    pubmed = items.find! { |item| item["DbName"].as_s == "pubmed" }
    pubmed["Count"].as_i64.should eq(8_i64)
  end

  it "decodes and validates against an XSD schema and supports streaming record iteration" do
    xsd = <<-XSD
      <xs:schema xmlns:xs="http://www.w3.org/2001/XMLSchema">
        <xs:element name="Dataset">
          <xs:complexType>
            <xs:sequence>
              <xs:element name="Item" maxOccurs="unbounded">
                <xs:complexType>
                  <xs:sequence>
                    <xs:element name="Label" type="xs:string"/>
                    <xs:element name="Alias" type="xs:string" minOccurs="0" maxOccurs="unbounded"/>
                  </xs:sequence>
                  <xs:attribute name="id" type="xs:string" use="required"/>
                </xs:complexType>
              </xs:element>
            </xs:sequence>
          </xs:complexType>
        </xs:element>
      </xs:schema>
    XSD
    schema = Bio::NCBI::XSD.parse(xsd, name: "dataset.xsd")
    xml = <<-XML
      <Dataset>
        <Item id="1"><Label>Alpha</Label><Alias>A1</Alias></Item>
        <Item id="2"><Label>Beta</Label></Item>
      </Dataset>
    XML

    records = Bio::NCBI::EntrezXML.parse(xml, record_tag: "Item", schema: schema, validate: true)
    records.size.should eq(2)
    records[0].attr("id").should eq("1")
    records[0]["Alias"].as_a.map(&.as_s).should eq(["A1"])
    records[1]["Label"].as_s.should eq("Beta")

    # Missing required attribute fails validation.
    bad_xml = "<Dataset><Item><Label>NoId</Label></Item></Dataset>"
    expect_raises(Bio::ParseError, /Missing required attribute "id"/) do
      Bio::NCBI::EntrezXML.read(bad_xml, schema: schema, validate: true)
    end

    # Unexpected child element fails validation.
    extra_xml = "<Dataset><Item id='1'><Label>X</Label><Bogus>Y</Bogus></Item></Dataset>"
    expect_raises(Bio::ParseError, /Unexpected child <Bogus>/) do
      Bio::NCBI::EntrezXML.read(extra_xml, schema: schema, validate: true)
    end
  end

  it "raises ParseError on empty or malformed XML" do
    expect_raises(Bio::ParseError) { Bio::NCBI::EntrezXML.read("") }
    expect_raises(Bio::ParseError) { Bio::NCBI::EntrezXML.read("<broken><tag>") }
  end
end

describe "Bio::NCBI::REST expanded utilities" do
  describe "#ecitmatch" do
    it "matches citations via ecitmatch.cgi and parses matched and NOT_FOUND lines" do
      transport = ReplayTransport.new.reply("ecitmatch_sample.txt")
      client = replay_client(transport)
      queries = [
        Bio::NCBI::CitationQuery.new(journal: "proc natl acad sci u s a", year: "1991", volume: "88",
          first_page: "3248", author_name: "mann bj", key: "Art1"),
        Bio::NCBI::CitationQuery.new(journal: "science", year: "1987", volume: "235",
          first_page: "182", author_name: "palmenberg ac", key: "Art2"),
        Bio::NCBI::CitationQuery.new(journal: "nonexistent journal", year: "1900", volume: "1",
          first_page: "1", author_name: "nobody", key: "Art3"),
      ]
      matches = client.ecitmatch(queries)

      req = transport.requests.first
      req.url.should eq("#{EUTILS}ecitmatch.cgi")
      req["db"].should eq("pubmed")
      req["bdata"].should contain("proc natl acad sci u s a|1991|88|3248|mann bj|Art1|")

      matches.size.should eq(3)
      matches[0].matched?.should be_true
      matches[0].pmid.should eq("2014248")
      matches[0].key.should eq("Art1")
      matches[1].pmid.should eq("3026048")
      matches[2].matched?.should be_false
      matches[2].status.should eq(Bio::NCBI::CitationMatch::Status::NotFound)
      matches[2].pmid.should be_nil
    end

    it "rejects pipe or newline characters in CitationQuery fields and malformed ecitmatch lines" do
      expect_raises(ArgumentError) { Bio::NCBI::CitationQuery.new(journal: "bad|journal") }
      expect_raises(Bio::ParseError) { Bio::NCBI::CitationMatch.parse("only|three|fields\n") }
    end
  end

  describe "#egquery" do
    it "queries across Entrez databases via the live gquery endpoint" do
      transport = ReplayTransport.new.reply("egquery_bioruby.xml")
      client = replay_client(transport)
      result = client.egquery("bioruby")

      req = transport.requests.first
      req.url.should eq("https://eutils.ncbi.nlm.nih.gov/gquery")
      req["term"].should eq("bioruby")
      req["retmode"].should eq("xml")

      result.term.should eq("bioruby")
      result["pubmed"].count.should eq(8_i64)
      result["pubmed"].ok?.should be_true
      result["pmc"].count.should eq(169_i64)
      expect_raises(ArgumentError) { client.egquery("   ") }
    end
  end

  describe "#espell" do
    it "returns spelling suggestions and tolerates empty <ERROR/> element" do
      transport = ReplayTransport.new.reply("espell_biorubyy.xml")
      client = replay_client(transport)
      result = client.espell("pubmed", "biorubyy")

      req = transport.requests.first
      req.url.should eq("#{EUTILS}espell.fcgi")
      req["db"].should eq("pubmed")
      req["term"].should eq("biorubyy")

      result.database.should eq("pubmed")
      result.query.should eq("biorubyy")
      result.corrected_query.should eq("bioruby")
      result.corrected?.should be_true
      result.parts.size.should eq(1)
      result.parts.first.text.should eq("bioruby")
      result.parts.first.replaced?.should be_true
    end
  end

  describe "retired UniGene database" do
    it "explicitly skips and rejects requests targeting retired unigene" do
      transport = ReplayTransport.new
      client = replay_client(transport)
      expect_raises(ArgumentError, /retired/) { client.einfo("unigene") }
      expect_raises(ArgumentError, /retired/) { client.esearch("unigene", "BRCA1") }
      expect_raises(ArgumentError, /retired/) { client.efetch("unigene", ["12345"]) }
      expect_raises(ArgumentError, /retired/) { client.espell("UniGene", "brca1") }
      transport.requests.should be_empty
    end
  end

  describe "live network checks" do
    network_it "fetches live espell, egquery, and ecitmatch responses from NCBI" do
      client = live_client
      spell = client.espell("pubmed", "biorubyy")
      spell.corrected_query.should eq("bioruby")

      gq = client.egquery("bioruby")
      gq["pubmed"].count.should be >= 1_i64

      matches = client.ecitmatch([
        Bio::NCBI::CitationQuery.new(journal: "science", year: "1987", volume: "235",
          first_page: "182", author_name: "palmenberg ac", key: "Art1"),
      ])
      matches.first.pmid.should eq("3026048")
    end
  end
end
