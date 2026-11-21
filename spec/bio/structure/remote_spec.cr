require "../../support/structure"
require "../../../src/bio-crystal/bio/structure/remote"

private class FakeFetcher < BS::Remote::Fetcher
  getter urls = [] of String

  def initialize(@responses : Hash(String, Bytes))
  end

  def get(url : String) : Bytes
    @urls << url
    @responses[url]? || raise Bio::NetworkError.new("not found", url: url, status_code: 404)
  end
end

private def gzip(text : String) : Bytes
  io = IO::Memory.new
  Compress::Gzip::Writer.open(io) { |gz| gz << text }
  io.to_slice.dup
end

private def with_tmpdir(&)
  dir = File.join(Dir.tempdir, "bio-crystal-spec-#{Random::Secure.hex(6)}")
  begin
    yield dir
  ensure
    FileUtils.rm_rf(dir)
  end
end

describe BS::PDBList do
  cif = StructureSpec.fixture("disorder.cif")
  pdb = StructureSpec.fixture("disorder.pdb")
  bcif = File.read(fixture_path("structure", "disorder.bcif")).to_slice.dup
  xml = StructureSpec.fixture("disorder.xml")
  responses = {
    "https://files.rcsb.org/download/9TST.cif" => cif.to_slice.dup,
    "https://files.rcsb.org/download/9TST.pdb" => gzip(pdb),
    "https://models.rcsb.org/9TST.bcif"        => bcif,
    "https://files.rcsb.org/download/9TST.xml" => xml.to_slice.dup,
  }

  it "builds the download URL for each format" do
    l = BS::PDBList.new("x", FakeFetcher.new(responses))
    l.url("9tst").should eq "https://files.rcsb.org/download/9TST.cif"
    l.url("9TST", BS::PDBList::Format::PDB).should eq "https://files.rcsb.org/download/9TST.pdb"
    l.url("9TST", BS::PDBList::Format::BCIF).should eq "https://models.rcsb.org/9TST.bcif"
    l.url("9TST", BS::PDBList::Format::PDBML).should eq "https://files.rcsb.org/download/9TST.xml"
    l.path("9TST", BS::PDBList::Format::MMCIF).should eq "x/9tst.cif"
  end

  it "downloads, unpacks gzip, caches, and reads every format" do
    with_tmpdir do |dir|
      f = FakeFetcher.new(responses)
      l = BS::PDBList.new(dir, f)
      {BS::PDBList::Format::MMCIF, BS::PDBList::Format::PDB, BS::PDBList::Format::BCIF, BS::PDBList::Format::PDBML}.each do |fmt|
        s = l.read("9tst", fmt)
        StructureSpec.signature(s).should eq StructureSpec.signature(BS::PDBFile.read(pdb))
      end
      File.read(File.join(dir, "9tst.pdb")).should eq pdb # gunzipped on the way
      f.urls.size.should eq 4
      l.retrieve("9TST") # cached
      f.urls.size.should eq 4
      l.retrieve("9TST", overwrite: true)
      f.urls.size.should eq 5
      Dir.children(dir).none?(&.ends_with?(".part")).should be_true
    end
  end

  it "rejects IDs that could escape the directory or the URL" do
    l = BS::PDBList.new("x", FakeFetcher.new(responses))
    ["../etc", "1CR", "1CRNX", "1CR/", "1cr?", "", "9TST/../x", "abcd", " 1CRN", "1CR\n"].each do |bad|
      expect_raises(ArgumentError, /Invalid PDB ID/) { l.url(bad) }
      expect_raises(ArgumentError, /Invalid PDB ID/) { l.retrieve(bad) }
    end
  end

  it "leaves no file when the download fails or is empty" do
    with_tmpdir do |dir|
      l = BS::PDBList.new(dir, FakeFetcher.new({"https://files.rcsb.org/download/1ABC.cif" => Bytes.empty}))
      expect_raises(Bio::NetworkError, /not found/) { l.retrieve("9TST") }
      expect_raises(Bio::ParseError, /Empty response/) { l.retrieve("1ABC") }
      (Dir.exists?(dir) ? Dir.children(dir) : [] of String).should be_empty
    end
  end

  it "reports corrupt gzip data" do
    with_tmpdir do |dir|
      bad = Bytes[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0, 1, 2, 3]
      l = BS::PDBList.new(dir, FakeFetcher.new({"https://files.rcsb.org/download/9TST.cif" => bad}))
      expect_raises(Bio::ParseError, /gzip/) { l.retrieve("9TST") }
    end
  end

  network_it "downloads crambin from RCSB" do
    with_tmpdir do |dir|
      s = BS::PDBList.new(dir).read("1CRN")
      s.atoms.size.should be > 300
      s[0].chains.map(&.id).should eq ["A"]
    end
  end
end

describe BS::AlphaFold do
  json = File.read(fixture_path("structure", "tools", "alphafold.json"))
  urls = {
    "https://alphafold.ebi.ac.uk/api/prediction/P12345"            => json.to_slice.dup,
    "https://alphafold.ebi.ac.uk/files/AF-P12345-F1-model_v4.cif"  => StructureSpec.fixture("disorder.cif").to_slice.dup,
    "https://alphafold.ebi.ac.uk/files/AF-P12345-F1-model_v4.pdb"  => StructureSpec.fixture("disorder.pdb").to_slice.dup,
    "https://alphafold.ebi.ac.uk/files/AF-P12345-F1-model_v4.bcif" => gzip(String.new(File.read(fixture_path("structure", "disorder.bcif")).to_slice)),
  }

  it "parses the prediction list" do
    p = BS::AlphaFold.parse_predictions(json).first
    {p.entry_id, p.accession, p.version, p.sequence_length}.should eq({"AF-P12345-F1", "P12345", 4, 120})
    p.cif_url.should eq "https://alphafold.ebi.ac.uk/files/AF-P12345-F1-model_v4.cif"
  end

  it "fetches the model in each format" do
    af = BS::AlphaFold.new(FakeFetcher.new(urls))
    af.predictions("p12345").size.should eq 1
    af.fetch("P12345").atoms.size.should eq 40
    af.fetch("P12345", :pdb).atoms.size.should eq 40
    af.fetch("P12345", :bcif).atoms.size.should eq 40 # served gzip-compressed
    expect_raises(ArgumentError, /Unknown format/) { af.fetch("P12345", :xml) }
  end

  it "rejects bad accessions before any request" do
    f = FakeFetcher.new(urls)
    af = BS::AlphaFold.new(f)
    ["../x", "P1234", "P12345/", "", "12345", "P12345?x=1", "AF-P12345"].each do |bad|
      expect_raises(ArgumentError, /Invalid UniProt/) { af.predictions(bad) }
    end
    f.urls.should be_empty
    BS::AlphaFold.check_accession("a0a024r161").should eq "A0A024R161"
    BS::AlphaFold.check_accession("P69905").should eq "P69905"
  end

  it "reports malformed responses and absent formats" do
    expect_raises(Bio::ParseError, /Invalid AlphaFold JSON/) { BS::AlphaFold.parse_predictions("{") }
    expect_raises(Bio::ParseError, /not a list/) { BS::AlphaFold.parse_predictions("{}") }
    expect_raises(Bio::ParseError, /not an object/) { BS::AlphaFold.parse_predictions("[1]") }
    expect_raises(Bio::ParseError, /no entryId/) { BS::AlphaFold.parse_predictions("[{}]") }
    af = BS::AlphaFold.new(FakeFetcher.new({"https://alphafold.ebi.ac.uk/api/prediction/P12345" => %([{"entryId":"X"}]).to_slice}))
    expect_raises(KeyError, /No CIF/) { af.fetch("P12345") }
    expect_raises(KeyError, /No PDB/) { af.fetch("P12345", :pdb) }
    expect_raises(KeyError, /No BinaryCIF/) { af.fetch("P12345", :bcif) }
    none = BS::AlphaFold.new(FakeFetcher.new({"https://alphafold.ebi.ac.uk/api/prediction/P12345" => "[]".to_slice}))
    expect_raises(KeyError, /No AlphaFold prediction/) { none.fetch("P12345") }
    expect_raises(Bio::NetworkError) { BS::AlphaFold.new(FakeFetcher.new({} of String => Bytes)).predictions("P12345") }
  end

  network_it "fetches the human haemoglobin alpha chain model" do
    s = BS::AlphaFold.new.fetch("P69905")
    s[0].chains.size.should eq 1
    # pLDDT is in the B-factor column
    s.atoms.all? { |a| 0.0 <= a.bfactor <= 100.0 }.should be_true
  end
end
