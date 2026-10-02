require "../../../spec_helper"

# Original headers covering the variants BioRuby's test_defline.rb and
# test_defline_misc.rb check (NCBI identifiers with GI, EMBL, GenBank,
# Swiss-Prot, TrEMBL, PIR, and RefSeq codes; several deflines joined by
# Ctrl-A; KEGG-style colon IDs; plain words). The expected values were
# produced by running BioRuby's Bio::FastaDefline at the pinned commit (see
# LICENSES/provenance.md) on these headers; no upstream test data is used.
private CASES = [
  {
    header:       ">gi|1234567|emb|ABC12345.2| alpha subunit of widget [Examplea testii]",
    entry_id:     "gi|1234567",
    to_s:         "gi|1234567|emb|ABC12345.2| alpha subunit of widget [Examplea testii]",
    descriptions: ["alpha subunit of widget [Examplea testii]"],
    id_strings:   ["1234567", "ABC12345.2"],
    words:        ["alpha", "examplea", "subunit", "testii", "widget"],
    gi:           "1234567",
    acc_version:  "ABC12345.2",
    accessions:   ["ABC12345"],
    accession:    "ABC12345",
    locus:        nil,
    list_ids:     [["gi", "1234567"], ["emb", "ABC12345.2", nil], ["Examplea testii"]],
    get:          {"gi" => "1234567", "emb" => "ABC12345.2", "organism" => "Examplea testii"},
  },
  {
    header:       ">gi|111|sp|P99999|WIDG_EXAMP WIDGET PROTEIN (WP-1)\u0001gi|222|pir||Z00001 widget - test organism\u0001gi|333|gb|AAA00001.1| widget; WP-1 [Examplea]",
    entry_id:     "gi|111",
    to_s:         "gi|111|sp|P99999|WIDG_EXAMP WIDGET PROTEIN (WP-1)\u0001gi|222|pir||Z00001 widget - test organism\u0001gi|333|gb|AAA00001.1| widget; WP-1 [Examplea]",
    descriptions: ["WIDGET PROTEIN (WP-1)", "widget - test organism", "widget; WP-1 [Examplea]"],
    id_strings:   ["111", "P99999", "WIDG_EXAMP", "222", "Z00001", "333", "AAA00001.1", "Examplea"],
    words:        ["examplea", "organism", "test", "widget", "wp-1"],
    gi:           "111",
    acc_version:  "AAA00001.1",
    accessions:   ["P99999", "AAA00001"],
    accession:    "AAA00001",
    locus:        nil,
    list_ids:     [["gi", "111"], ["sp", "P99999", "WIDG_EXAMP"], ["gi", "222"], ["pir", nil, "Z00001"], ["gi", "333"], ["gb", "AAA00001.1", nil], ["Examplea"]],
    get:          {"gi" => "111", "sp" => "WIDG_EXAMP", "gb" => "AAA00001.1", "pir" => "Z00001", "organism" => "Examplea"},
  },
  {
    header:       ">eco:b0002  thrA, thrA1; aspartokinase I [EC:2.7.2.4] [EC:1.1.1.-] [SP:AK1H_ECOLI]",
    entry_id:     "eco:b0002",
    to_s:         "eco:b0002 thrA, thrA1; aspartokinase I [EC:2.7.2.4] [EC:1.1.1.-] [SP:AK1H_ECOLI]",
    descriptions: ["thrA, thrA1; aspartokinase I [EC:2.7.2.4] [EC:1.1.1.-] [SP:AK1H_ECOLI]"],
    id_strings:   ["b0002", "2.7.2.4", "1.1.1.-", "AK1H_ECOLI", "AK1H_ECOLI"],
    words:        ["aspartokinase", "thra", "thra1"],
    gi:           nil,
    acc_version:  nil,
    accessions:   [] of String,
    accession:    nil,
    locus:        nil,
    list_ids:     [["eco", "b0002"], ["EC", "2.7.2.4"], ["EC", "1.1.1.-"], ["SP", "AK1H_ECOLI"]],
    get:          {"EC" => "2.7.2.4", "SP" => "AK1H_ECOLI", "ec" => "2.7.2.4", "eco" => "b0002"},
  },
  {
    header:       ">dbj:AB000001 [AB000001] D.example ABC1 gene",
    entry_id:     "dbj:AB000001",
    to_s:         "dbj:AB000001 [AB000001] D.example ABC1 gene",
    descriptions: ["[AB000001] D.example ABC1 gene"],
    id_strings:   ["AB000001", "AB000001", "AB000001"],
    words:        ["abc1", "example"],
    gi:           nil,
    acc_version:  "AB000001",
    accessions:   ["AB000001"],
    accession:    "AB000001",
    locus:        nil,
    list_ids:     [["dbj", "AB000001"], ["AB000001"]],
    get:          {"dbj" => "AB000001"},
  },
  {
    header:       ">LOCAL001 a test record",
    entry_id:     "LOCAL001",
    to_s:         "LOCAL001 a test record",
    descriptions: ["a test record"],
    id_strings:   ["LOCAL001"],
    words:        ["record", "test"],
    gi:           nil,
    acc_version:  nil,
    accessions:   [] of String,
    accession:    nil,
    locus:        nil,
    list_ids:     [["LOCAL001"]],
    get:          {} of String => String,
  },
  {
    header:       ">read_42",
    entry_id:     "read_42",
    to_s:         "read_42",
    descriptions: [""],
    id_strings:   ["read_42"],
    words:        [] of String,
    gi:           nil,
    acc_version:  nil,
    accessions:   [] of String,
    accession:    nil,
    locus:        nil,
    list_ids:     [["read_42"]],
    get:          {} of String => String,
  },
  {
    header:       ">sp|Q00001|TEST_HUMAN Example kinase 2 OS=Homo sapiens OX=9606 GN=EXK2 PE=1 SV=3",
    entry_id:     "sp|Q00001|TEST_HUMAN",
    to_s:         "sp|Q00001|TEST_HUMAN Example kinase 2 OS=Homo sapiens OX=9606 GN=EXK2 PE=1 SV=3",
    descriptions: ["Example kinase 2 OS=Homo sapiens OX=9606 GN=EXK2 PE=1 SV=3"],
    id_strings:   ["Q00001", "TEST_HUMAN"],
    words:        ["example", "gn=exk2", "kinase", "os=homo", "ox=9606", "pe=1", "sapiens", "sv=3"],
    gi:           nil,
    acc_version:  nil,
    accessions:   ["Q00001"],
    accession:    "Q00001",
    locus:        nil,
    list_ids:     [["sp", "Q00001", "TEST_HUMAN"]],
    get:          {"sp" => "TEST_HUMAN"},
  },
  {
    header:       ">tr|A0A000|A0A000_ECOLX Uncharacterized protein YbcX1 OS=Escherichia coli O157:H7 (strain 99 / test) OX=562 GN=ybcX PE=4 SV=1",
    entry_id:     "tr|A0A000|A0A000_ECOLX",
    to_s:         "tr|A0A000|A0A000_ECOLX Uncharacterized protein YbcX1 OS=Escherichia coli O157:H7 (strain 99 / test) OX=562 GN=ybcX PE=4 SV=1",
    descriptions: ["Uncharacterized protein YbcX1 OS=Escherichia coli O157:H7 (strain 99 / test) OX=562 GN=ybcX PE=4 SV=1"],
    id_strings:   ["A0A000", "A0A000_ECOLX", "O157"],
    words:        ["coli", "gn=ybcx", "h7", "os=escherichia", "ox=562", "pe=4", "sv=1", "test", "uncharacterized", "ybcx1"],
    gi:           nil,
    acc_version:  nil,
    accessions:   ["A0A000"],
    accession:    "A0A000",
    locus:        nil,
    list_ids:     [["tr", "A0A000", "A0A000_ECOLX"]],
    get:          {"tr" => "A0A000_ECOLX"},
  },
  {
    header:       ">gi|444|sp|P00002|TST2_YEAST 60S ribosomal protein L7Q",
    entry_id:     "gi|444",
    to_s:         "gi|444|sp|P00002|TST2_YEAST 60S ribosomal protein L7Q",
    descriptions: ["60S ribosomal protein L7Q"],
    id_strings:   ["444", "P00002", "TST2_YEAST", "L7Q"],
    words:        ["60s", "ribosomal"],
    gi:           "444",
    acc_version:  nil,
    accessions:   ["P00002"],
    accession:    "P00002",
    locus:        nil,
    list_ids:     [["gi", "444"], ["sp", "P00002", "TST2_YEAST"]],
    get:          {"gi" => "444", "sp" => "TST2_YEAST"},
  },
  {
    header:       ">pdb|1ABC|B Chain B, Example Lyase",
    entry_id:     "pdb|1ABC|B",
    to_s:         "pdb|1ABC|B Chain B, Example Lyase",
    descriptions: ["Chain B, Example Lyase"],
    id_strings:   ["1ABC", "B"],
    words:        ["chain", "example", "lyase"],
    gi:           nil,
    acc_version:  nil,
    accessions:   [] of String,
    accession:    nil,
    locus:        nil,
    list_ids:     [["pdb", "1ABC", "B"]],
    get:          {"pdb" => "1ABC"},
  },
  {
    header:       ">lcl|contig_7 assembled contig",
    entry_id:     "lcl|contig_7",
    to_s:         "lcl|contig_7 assembled contig",
    descriptions: ["assembled contig"],
    id_strings:   ["contig_7"],
    words:        ["assembled"],
    gi:           nil,
    acc_version:  nil,
    accessions:   [] of String,
    accession:    nil,
    locus:        nil,
    list_ids:     [["lcl", "contig_7"]],
    get:          {"lcl" => "contig_7"},
  },
  {
    header:       ">gnl|TIGR|TC12345 tentative consensus",
    entry_id:     "gnl|TIGR|TC12345",
    to_s:         "gnl|TIGR|TC12345 tentative consensus",
    descriptions: ["tentative consensus"],
    id_strings:   ["TIGR", "TC12345"],
    words:        ["consensus", "tentative"],
    gi:           nil,
    acc_version:  nil,
    accessions:   [] of String,
    accession:    nil,
    locus:        nil,
    list_ids:     [["gnl", "TIGR", "TC12345"]],
    get:          {"gnl" => "TC12345"},
  },
  {
    header:       ">ref|NP_000001.1|",
    entry_id:     "ref|NP_000001.1|",
    to_s:         "ref|NP_000001.1|",
    descriptions: [""],
    id_strings:   ["NP_000001.1"],
    words:        [] of String,
    gi:           nil,
    acc_version:  "NP_000001.1",
    accessions:   ["NP_000001"],
    accession:    "NP_000001",
    locus:        nil,
    list_ids:     [["ref", "NP_000001.1", nil]],
    get:          {"ref" => "NP_000001.1"},
  },
  {
    header:       ">gi|5|ref|NP_000002.2| example protein [Homo sapiens]",
    entry_id:     "gi|5",
    to_s:         "gi|5|ref|NP_000002.2| example protein [Homo sapiens]",
    descriptions: ["example protein [Homo sapiens]"],
    id_strings:   ["5", "NP_000002.2"],
    words:        ["example", "homo", "sapiens"],
    gi:           "5",
    acc_version:  "NP_000002.2",
    accessions:   ["NP_000002"],
    accession:    "NP_000002",
    locus:        nil,
    list_ids:     [["gi", "5"], ["ref", "NP_000002.2", nil], ["Homo sapiens"]],
    get:          {"gi" => "5", "ref" => "NP_000002.2", "organism" => "Homo sapiens"},
  },
  {
    header:       ">gi|7|foo|bar|baz trailing text",
    entry_id:     "gi|7",
    to_s:         "gi|7|foo bar|baz trailing text",
    descriptions: ["bar|baz trailing text"],
    id_strings:   ["7", "foo"],
    words:        ["bar", "baz", "text", "trailing"],
    gi:           "7",
    acc_version:  nil,
    accessions:   [] of String,
    accession:    nil,
    locus:        nil,
    list_ids:     [["gi", "7"], ["foo"]],
    get:          {"gi" => "7", "ucid" => "foo", "foo" => "foo"},
  },
  {
    header:       ">gi|8|gb|AAA00002.1|locus2 with locus",
    entry_id:     "gi|8",
    to_s:         "gi|8|gb|AAA00002.1|locus2 with locus",
    descriptions: ["with locus"],
    id_strings:   ["8", "AAA00002.1", "locus2"],
    words:        ["locus"],
    gi:           "8",
    acc_version:  "AAA00002.1",
    accessions:   ["AAA00002"],
    accession:    "AAA00002",
    locus:        "locus2",
    list_ids:     [["gi", "8"], ["gb", "AAA00002.1", "locus2"]],
    get:          {"gi" => "8", "gb" => "AAA00002.1"},
  },
  {
    header:       ">  spaced   header   text  ",
    entry_id:     "spaced",
    to_s:         "spaced header   text",
    descriptions: ["header   text  "],
    id_strings:   ["spaced"],
    words:        ["header", "text"],
    gi:           nil,
    acc_version:  nil,
    accessions:   [] of String,
    accession:    nil,
    locus:        nil,
    list_ids:     [["spaced"]],
    get:          {} of String => String,
  },
  {
    header:       ">sp|P00003-2|TST3_MOUSE Isoform 2 of Example protein 3 OS=Mus musculus OX=10090 GN=Tst3",
    entry_id:     "sp|P00003-2|TST3_MOUSE",
    to_s:         "sp|P00003-2|TST3_MOUSE Isoform 2 of Example protein 3 OS=Mus musculus OX=10090 GN=Tst3",
    descriptions: ["Isoform 2 of Example protein 3 OS=Mus musculus OX=10090 GN=Tst3"],
    id_strings:   ["P00003-2", "TST3_MOUSE"],
    words:        ["example", "gn=tst3", "isoform", "musculus", "os=mus", "ox=10090"],
    gi:           nil,
    acc_version:  nil,
    accessions:   ["P00003-2"],
    accession:    "P00003-2",
    locus:        nil,
    list_ids:     [["sp", "P00003-2", "TST3_MOUSE"]],
    get:          {"sp" => "TST3_MOUSE"},
  },
]

describe Bio::FastaDefline do
  describe "agrees with BioRuby" do
    CASES.each do |expected|
      context expected[:header].inspect do
        defline = Bio::FastaDefline.new(expected[:header])

        it "finds the entry ID, IDs, and description" do
          defline.entry_id.should eq(expected[:entry_id])
          defline.list_ids.should eq(expected[:list_ids])
          defline.description.should eq(expected[:descriptions].first)
          defline.descriptions.should eq(expected[:descriptions])
          defline.to_s.should eq(expected[:to_s])
        end

        it "finds accessions and other typed IDs" do
          defline.gi.should eq(expected[:gi])
          defline.acc_version.should eq(expected[:acc_version])
          defline.accessions.should eq(expected[:accessions])
          defline.accession.should eq(expected[:accession])
          defline.locus.should eq(expected[:locus])
          expected[:get].each { |database, id| defline.get(database).should eq(id) }
        end

        it "collects ID-like strings and words" do
          defline.id_strings.should eq(expected[:id_strings])
          defline.words.should eq(expected[:words])
        end
      end
    end
  end

  describe "BioRuby lookups" do
    multi = Bio::FastaDefline.new(CASES[1][:header])

    it "gives the first field of a type, even if empty, with get_by_type" do
      multi.get_by_type("accession").should eq("P99999")
      multi.get_by_type("entry_id").should eq("WIDG_EXAMP")
      Bio::FastaDefline.new(CASES[0][:header]).get_by_type("locus").should be_nil
      Bio::FastaDefline.new(">gi|8|gb|AAA00002.1|locus2 x").get_by_type("locus").should eq("locus2")
    end

    it "gives every non-empty field of the types with get_all_by_type" do
      multi.get_all_by_type("accession", "entry_id").should eq(["P99999", "WIDG_EXAMP", "Z00001"])
      multi.get_all_by_type("gi").should eq(["111", "222", "333"])
    end

    it "looks up database codes that BioRuby reads through method_missing with get" do
      multi.get("pir").should eq("Z00001")
      multi.get("tr").should be_nil
      Bio::FastaDefline.new(CASES[2][:header]).get("ec").should eq("2.7.2.4")
    end

    it "keeps case in words when asked" do
      multi.words(true).should eq(["Examplea", "WIDGET", "WP-1", "organism", "test", "widget"])
    end
  end

  describe "beyond BioRuby" do
    it "reads ENA browser headers as accessions" do
      defline = Bio::FastaDefline.new(">ENA|OX000001|OX000001.2 Example virus genome, complete")

      defline.entry_id.should eq("ENA|OX000001|OX000001.2")
      defline.description.should eq("Example virus genome, complete")
      defline.acc_version.should eq("OX000001.2")
      defline.accessions.should eq(["OX000001"])
      defline.accession.should eq("OX000001")
    end

    it "reads a versioned INSDC or RefSeq accession given as the first word" do
      {
        "NM_000001.3 example transcript" => "NM_000001",
        "NZ_CP000001.1 chromosome"       => "NZ_CP000001",
        "WP_000000001.1 protein"         => "WP_000000001",
        "AB000001.1 mRNA"                => "AB000001",
        "ABCD01000001.1 contig"          => "ABCD01000001",
      }.each do |header, accession|
        defline = Bio::FastaDefline.new(header)
        defline.accession.should eq(accession)
        defline.accessions.should eq([accession])
        defline.acc_version.should eq(header.split.first)
        defline.list_ids.should eq([[header.split.first]])
      end
    end

    it "does not take unversioned or lower-case first words for accessions" do
      {"ABC12345 test", "At1g02580 mRNA", "CRA3575282.F", "contig_1.2 x", "P12345 y"}.each do |header|
        Bio::FastaDefline.new(header).accessions.should be_empty
      end
    end

    it "lists each accession once" do
      Bio::FastaDefline.new(">gi|1|gb|AB000001.1|\u0001gi|2|emb|AB000001.1| x").accessions.should eq(["AB000001"])
    end

    it "splits UniProtKB descriptions into their fields" do
      uniprot = Bio::FastaDefline.new(CASES[6][:header]).uniprot.should_not be_nil

      uniprot.should eq(Bio::FastaDefline::UniProt.new(reviewed: true, accession: "Q00001", entry_name: "TEST_HUMAN",
        protein_name: "Example kinase 2", organism: "Homo sapiens", taxonomy_id: "9606", gene: "EXK2",
        protein_existence: 1, sequence_version: 3))
    end

    it "reads TrEMBL headers, organisms with spaces and colons, and isoforms without PE or SV" do
      trembl = Bio::FastaDefline.new(CASES[7][:header]).uniprot.should_not be_nil
      trembl.reviewed.should be_false
      trembl.protein_name.should eq("Uncharacterized protein YbcX1")
      trembl.organism.should eq("Escherichia coli O157:H7 (strain 99 / test)")
      trembl.taxonomy_id.should eq("562")
      trembl.gene.should eq("ybcX")
      trembl.protein_existence.should eq(4)

      isoform = Bio::FastaDefline.new(CASES[17][:header]).uniprot.should_not be_nil
      isoform.accession.should eq("P00003-2")
      isoform.protein_name.should eq("Isoform 2 of Example protein 3")
      isoform.gene.should eq("Tst3")
      isoform.protein_existence.should be_nil
      isoform.sequence_version.should be_nil
    end

    it "gives no UniProtKB fields for other headers" do
      [CASES[0][:header], CASES[8][:header], ">sp|P00004", "LOCAL001 x", ""].each do |header|
        Bio::FastaDefline.new(header).uniprot.should be_nil
      end
      Bio::FastaDefline.new(">sp|P00005|TST5_RAT Name only").uniprot.try(&.protein_name).should eq("Name only")
    end
  end

  describe "boundary cases" do
    it "gives no entry ID and an empty description for an empty header" do
      {"", ">", "  "}.each do |header|
        defline = Bio::FastaDefline.new(header)
        defline.entry_id.should be_nil
        defline.description.should eq("")
        defline.accessions.should be_empty
      end
    end

    it "accepts the header with or without its >" do
      Bio::FastaDefline.new(CASES[0][:header].lchop('>')).list_ids.should eq(CASES[0][:list_ids])
    end

    it "keeps tokens after an unknown code at the start of the description" do
      defline = Bio::FastaDefline.new(">gi|7|foo|bar|baz trailing text")

      defline.list_ids.should eq([["gi", "7"], ["foo"]])
      defline.get("ucid").should eq("foo")
      defline.description.should eq("bar|baz trailing text")
    end

    it "keeps an identifier that starts with |" do
      defline = Bio::FastaDefline.new(">|x| text")

      defline.entry_id.should eq("|x|")
      defline.description.should eq("x| text")
    end

    it "is rebuilt by to_s with one space between IDs and description" do
      Bio::FastaDefline.new(">  spaced   header   text  ").to_s.should eq("spaced header   text")
    end
  end
end
