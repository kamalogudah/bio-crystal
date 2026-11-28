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

private def chem(name : String) : String
  File.read(fixture_path("structure", "chemistry", name))
end

private def chem_bytes(name : String) : Bytes
  File.read(fixture_path("structure", "chemistry", name)).to_slice.dup
end

private def gz(text : String | Bytes) : Bytes
  io = IO::Memory.new
  Compress::Gzip::Writer.open(io) { |g| g.write(text.is_a?(String) ? text.to_slice : text) }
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

private UBQ_CIF = File.read(fixture_path("structure", "crystal", "1UBQ.cif"))
private UBQ_PDB = File.read(fixture_path("structure", "disorder.pdb"))

describe Bio::Structure::CCD::Cache do
  atp_url = "https://files.rcsb.org/ligands/download/ATP.cif"

  it "downloads a component once and then reads the cache" do
    with_tmpdir do |dir|
      f = FakeFetcher.new({atp_url => chem_bytes("ATP.cif")})
      cache = BS::CCD::Cache.new(dir, f)
      cache.cached?("atp").should be_false
      c = cache.get("atp")
      c.id.should eq "ATP"
      c.atoms.size.should eq 47
      cache.cached?("ATP").should be_true
      File.read(File.join(dir, "ATP.cif")).should eq chem("ATP.cif")
      cache.get("ATP").atoms.size.should eq 47
      f.urls.should eq [atp_url]
    end
  end

  it "downloads again on refresh, and unpacks gzip" do
    with_tmpdir do |dir|
      f = FakeFetcher.new({atp_url => gz(chem("ATP.cif"))})
      cache = BS::CCD::Cache.new(dir, f)
      cache.get("ATP")
      cache.get("ATP", refresh: true)
      f.urls.size.should eq 2
      File.read(cache.path("ATP")).should eq chem("ATP.cif")
    end
  end

  it "reads several components in order" do
    with_tmpdir do |dir|
      f = FakeFetcher.new({atp_url => chem_bytes("ATP.cif"), "https://files.rcsb.org/ligands/download/HOH.cif" => chem_bytes("amino-acids-and-water.cif")})
      list = BS::CCD::Cache.new(dir, f).get_all(%w[ATP ATP])
      list.map(&.id).should eq %w[ATP ATP]
      f.urls.size.should eq 1
    end
  end

  it "does not store a response that is not the component asked for" do
    with_tmpdir do |dir|
      f = FakeFetcher.new({atp_url => chem_bytes("amino-acids-and-water.cif")}) # a file of other components
      cache = BS::CCD::Cache.new(dir, f)
      expect_raises(Bio::ParseError, /defines component ALA/) { cache.get("ATP") }
      cache.cached?("ATP").should be_false
      File.exists?(File.join(dir, "ATP.cif")).should be_false
      Dir.glob(File.join(dir, "*.part")).should be_empty
    end
  end

  it "does not store an empty or malformed response" do
    with_tmpdir do |dir|
      cache = BS::CCD::Cache.new(dir, FakeFetcher.new({atp_url => Bytes.empty}))
      expect_raises(Bio::ParseError, /No component/) { cache.get("ATP") }
      cache.cached?("ATP").should be_false
      cache2 = BS::CCD::Cache.new(dir, FakeFetcher.new({atp_url => "data_ATP\n_chem_comp.name x\n".to_slice.dup}))
      expect_raises(Bio::ParseError, /no _chem_comp.id/) { cache2.get("ATP") }
      cache2.cached?("ATP").should be_false
    end
  end

  it "reports a network failure and leaves the cache empty" do
    with_tmpdir do |dir|
      cache = BS::CCD::Cache.new(dir, FakeFetcher.new({} of String => Bytes))
      e = expect_raises(Bio::NetworkError) { cache.get("ATP") }
      e.status_code.should eq 404
      cache.cached?("ATP").should be_false
    end
  end

  it "uses only the cache when offline" do
    with_tmpdir do |dir|
      f = FakeFetcher.new({atp_url => chem_bytes("ATP.cif")})
      BS::CCD::Cache.new(dir, f).get("ATP")
      off = BS::CCD::Cache.new(dir, FakeFetcher.new({} of String => Bytes), offline: true)
      off.get("ATP").id.should eq "ATP"
      expect_raises(Bio::NetworkError, /offline/) { off.get("GTP") }
    end
  end

  it "validates the ID before it reaches a URL or a path" do
    cache = BS::CCD::Cache.new("x", FakeFetcher.new({} of String => Bytes))
    ["", "../ATP", "AT P", "ATP/", "ABCDEFGH", "A\nB", "ATP.cif"].each do |bad|
      expect_raises(ArgumentError, /Invalid component ID/) { cache.get(bad) }
    end
    cache.url("atp").should eq atp_url
    cache.path("atp").should eq "x/ATP.cif"
  end

  it "refuses to read a cached file that is another component" do
    with_tmpdir do |dir|
      Dir.mkdir_p(dir)
      File.write(File.join(dir, "ATP.cif"), chem("amino-acids-and-water.cif"))
      expect_raises(Bio::ParseError, /defines component/) { BS::CCD::Cache.new(dir, FakeFetcher.new({} of String => Bytes)).get("ATP") }
    end
  end
end

describe Bio::Structure::PDBeClient do
  api = "https://www.ebi.ac.uk/pdbe/api"
  files = "https://www.ebi.ac.uk/pdbe/entry-files"

  it "builds the URLs" do
    c = BS::PDBeClient.new(FakeFetcher.new({} of String => Bytes))
    c.summary_url("1UBQ").should eq "#{api}/pdb/entry/summary/1ubq"
    c.mappings_url("1UBQ").should eq "#{api}/mappings/uniprot/1ubq"
    c.mappings_url("1UBQ", "pfam").should eq "#{api}/mappings/pfam/1ubq"
    c.updated_cif_url("1UBQ").should eq "#{files}/download/1ubq_updated.cif"
    c.density_map_url("1UBQ").should eq "#{files}/1ubq.ccp4"
  end

  it "validates the ID and the database name" do
    c = BS::PDBeClient.new(FakeFetcher.new({} of String => Bytes))
    expect_raises(ArgumentError) { c.summary_url("../x") }
    expect_raises(ArgumentError, /database/) { c.mappings_url("1ubq", "uni/prot") }
    expect_raises(ArgumentError, /database/) { c.mappings_url("1ubq", "") }
    expect_raises(ArgumentError) { c.density_map_url("12") }
  end

  it "returns the summary, the SIFTS mapping, the updated structure and the density map from recorded responses" do
    f = FakeFetcher.new({
      "#{api}/pdb/entry/summary/1ubq"      => chem_bytes("1ubq-summary.json"),
      "#{api}/mappings/uniprot/1ubq"       => chem_bytes("1ubq-uniprot.json"),
      "#{files}/download/1ubq_updated.cif" => gz(UBQ_CIF),
      "#{files}/1ubq.ccp4"                 => chem_bytes("1ubq.ccp4"),
    })
    c = BS::PDBeClient.new(f)
    c.summary("1UBQ").title.should start_with "STRUCTURE OF UBIQUITIN"
    c.uniprot_mappings("1ubq").uniprot_position("A", 10).should eq({"P0CG48", 618})
    c.mappings("1ubq").segments.size.should eq 1
    c.updated_structure("1ubq").atoms.size.should eq BS::MMCIFFile.read(UBQ_CIF).atoms.size
    c.density_map("1ubq").extent.should eq({60, 48, 36})
  end

  it "passes network and parse errors through" do
    c = BS::PDBeClient.new(FakeFetcher.new({"#{api}/pdb/entry/summary/1ubq" => "{".to_slice.dup}))
    expect_raises(Bio::ParseError) { c.summary("1ubq") }
    expect_raises(Bio::NetworkError) { c.uniprot_mappings("1ubq") }
  end

  network_it "reads the live summary and SIFTS mapping of 1UBQ" do
    c = BS::PDBeClient.new
    c.summary("1UBQ").title.should contain "UBIQUITIN"
    c.uniprot_mappings("1UBQ").uniprot_position("A", 10).should eq({"P0CG48", 618})
  end

  network_it "reads the live density map of 1UBQ" do
    m = BS::PDBeClient.new.density_map("1UBQ")
    m.cell.a.should be_close(50.84, 1e-3)
    m.stats.rms.should be > 0
  end
end

describe Bio::Structure::EMDBClient do
  api = "https://www.ebi.ac.uk/emdb/api/entry"
  map_url = "https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-2500/map/emd_2500.map.gz"

  it "builds the URLs from any form of the ID" do
    c = BS::EMDBClient.new(FakeFetcher.new({} of String => Bytes))
    c.entry_url("2500").should eq "#{api}/EMD-2500"
    c.entry_url("emd_2500").should eq "#{api}/EMD-2500"
    c.map_url("EMD-2500").should eq map_url
    c.map_url("EMD-12345").should eq "https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-12345/map/emd_12345.map.gz"
    expect_raises(ArgumentError) { c.entry_url("../1") }
    expect_raises(ArgumentError) { c.map_url("EMD-12") }
  end

  it "reads the entry and the map from recorded responses" do
    f = FakeFetcher.new({"#{api}/EMD-2500" => chem_bytes("emd-2500.json"), map_url => gz(chem_bytes("1ubq.ccp4"))})
    c = BS::EMDBClient.new(f)
    c.entry("EMD-2500").resolution.should eq 25.0
    c.map("2500").extent.should eq({60, 48, 36}) # the recorded body stands in for the map
  end

  it "downloads a map once, stores the bytes as served, and refuses to store what is not a map" do
    with_tmpdir do |dir|
      body = gz(chem_bytes("1ubq.ccp4"))
      f = FakeFetcher.new({map_url => body})
      c = BS::EMDBClient.new(f)
      path = c.download_map("EMD-2500", dir)
      path.should eq File.join(dir, "emd_2500.map.gz")
      File.read(path).to_slice.should eq body
      c.download_map("EMD-2500", dir).should eq path
      f.urls.size.should eq 1
      c.download_map("EMD-2500", dir, overwrite: true)
      f.urls.size.should eq 2
    end
    with_tmpdir do |dir|
      c = BS::EMDBClient.new(FakeFetcher.new({map_url => "<html>maintenance</html>".to_slice.dup}))
      expect_raises(Bio::ParseError) { c.download_map("EMD-2500", dir) }
      Dir.exists?(dir).should be_false
    end
    with_tmpdir do |dir|
      truncated = chem_bytes("1ubq.ccp4")[0, 5000]
      c = BS::EMDBClient.new(FakeFetcher.new({map_url => truncated}))
      expect_raises(Bio::ParseError, /Truncated/) { c.download_map("EMD-2500", dir) }
      Dir.glob(File.join(dir, "*")).should be_empty
    end
  end

  network_it "reads the live entry and map of EMD-2500 and the map's statistics agree with the entry's" do
    c = BS::EMDBClient.new
    entry = c.entry("EMD-2500")
    entry.resolution.should eq 25.0
    info = entry.map.not_nil!
    m = c.map("EMD-2500")
    m.extent.should eq info.dimensions
    m.cell.a.should be_close(info.cell[0], 1e-3)
    st = m.stats
    st.min.should be_close(info.minimum, 1e-4)
    st.max.should be_close(info.maximum, 1e-4)
    st.mean.should be_close(info.average, 1e-4)
    st.rms.should be_close(info.std, 1e-4)
  end
end

describe Bio::Structure::PDBMirror do
  base = "https://files.wwpdb.org/pub/pdb"

  it "builds the download URL for each layout and format" do
    m = BS::PDBMirror.new("x", fetcher: FakeFetcher.new({} of String => Bytes))
    m.url("1UBQ").should eq "#{base}/data/structures/divided/mmCIF/ub/1ubq.cif.gz"
    m.url("1UBQ", BS::MirrorLayout::Format::PDB).should eq "#{base}/data/structures/divided/pdb/ub/pdb1ubq.ent.gz"
    BS::PDBMirror.new("x", BS::MirrorLayout::Layout::All, FakeFetcher.new({} of String => Bytes)).url("1UBQ").should eq "#{base}/data/structures/all/mmCIF/1ubq.cif.gz"
    m.path("1UBQ").should eq "x/data/structures/divided/mmCIF/ub/1ubq.cif.gz"
  end

  it "downloads into the divided tree, keeps the gzip bytes, and reads each format" do
    with_tmpdir do |root|
      cif_gz = gz(UBQ_CIF)
      pdb_gz = gz(UBQ_PDB)
      f = FakeFetcher.new({
        "#{base}/data/structures/divided/mmCIF/ub/1ubq.cif.gz"  => cif_gz,
        "#{base}/data/structures/divided/pdb/ub/pdb1ubq.ent.gz" => pdb_gz,
      })
      m = BS::PDBMirror.new(root, fetcher: f)
      m.retrieve("1UBQ").should eq File.join(root, "data/structures/divided/mmCIF/ub/1ubq.cif.gz")
      File.read(m.path("1ubq")).to_slice.should eq cif_gz
      m.read("1ubq").atoms.size.should eq BS::MMCIFFile.read(UBQ_CIF).atoms.size
      m.read("1ubq", BS::MirrorLayout::Format::PDB).atoms.size.should eq BS::PDBFile.read(UBQ_PDB).atoms.size
      f.urls.size.should eq 2 # the cif was read from the mirror the second time
      m.layout.ids.should eq ["1UBQ"]
      m.layout.corrupt.should be_empty
    end
  end

  it "works in the all and flat layouts" do
    with_tmpdir do |root|
      cif_gz = gz(UBQ_CIF)
      [BS::MirrorLayout::Layout::All, BS::MirrorLayout::Layout::Flat].each do |layout|
        dir = File.join(root, layout.to_s)
        f = FakeFetcher.new({"#{base}/data/structures/all/mmCIF/1ubq.cif.gz" => cif_gz})
        m = BS::PDBMirror.new(dir, layout, f)
        File.file?(m.retrieve("1ubq")).should be_true
        m.layout.ids.should eq ["1UBQ"]
      end
      File.file?(File.join(root, "Flat", "1ubq.cif.gz")).should be_true
      File.file?(File.join(root, "All", "data/structures/all/mmCIF/1ubq.cif.gz")).should be_true
    end
  end

  it "reuses a present file unless told to overwrite" do
    with_tmpdir do |root|
      f = FakeFetcher.new({"#{base}/data/structures/divided/mmCIF/ub/1ubq.cif.gz" => gz(UBQ_CIF)})
      m = BS::PDBMirror.new(root, fetcher: f)
      m.retrieve("1ubq")
      m.retrieve("1ubq")
      f.urls.size.should eq 1
      m.retrieve("1ubq", overwrite: true)
      f.urls.size.should eq 2
    end
  end

  it "refuses and does not store a truncated, empty, or non-gzip response" do
    with_tmpdir do |root|
      url = "#{base}/data/structures/divided/mmCIF/ub/1ubq.cif.gz"
      good = gz(UBQ_CIF * 50)
      {good[0, good.size // 2] => /gzip/, "plain text".to_slice.dup => /not gzip/, gz("") => /Empty/, Bytes.empty => /not gzip/}.each do |body, pattern|
        m = BS::PDBMirror.new(root, fetcher: FakeFetcher.new({url => body}))
        expect_raises(Bio::ParseError, pattern) { m.retrieve("1ubq") }
        m.layout.exists?("1ubq").should be_false
        Dir.glob(File.join(root, "**", "*.part")).should be_empty
      end
    end
  end

  it "does not touch the network for a bad ID" do
    f = FakeFetcher.new({} of String => Bytes)
    m = BS::PDBMirror.new("x", fetcher: f)
    expect_raises(ArgumentError) { m.retrieve("../../etc") }
    f.urls.should be_empty
  end

  it "syncs only what is missing and reports failures without stopping" do
    with_tmpdir do |root|
      f = FakeFetcher.new({
        "#{base}/data/structures/divided/mmCIF/ub/1ubq.cif.gz" => gz(UBQ_CIF),
        "#{base}/data/structures/divided/mmCIF/cr/1crn.cif.gz" => "plain".to_slice.dup,
      })
      m = BS::PDBMirror.new(root, fetcher: f)
      m.retrieve("1ubq")
      f.urls.clear
      report = m.sync(%w[1ubq 1crn 9zzz bad!])
      report.present.should eq ["1UBQ"]
      report.downloaded.should be_empty
      report.failed.keys.sort.should eq %w[1crn 9zzz bad!]
      report.failed["9zzz"].should be_a Bio::NetworkError
      report.failed["1crn"].should be_a Bio::ParseError
      report.failed["bad!"].should be_a ArgumentError
      f.urls.should eq ["#{base}/data/structures/divided/mmCIF/cr/1crn.cif.gz", "#{base}/data/structures/divided/mmCIF/zz/9zzz.cif.gz"]
    end
  end

  it "reports downloads in the order requested" do
    with_tmpdir do |root|
      f = FakeFetcher.new({
        "#{base}/data/structures/divided/mmCIF/ub/1ubq.cif.gz" => gz(UBQ_CIF),
        "#{base}/data/structures/divided/mmCIF/ab/1abc.cif.gz" => gz("data_1ABC\n"),
      })
      r = BS::PDBMirror.new(root, fetcher: f).sync(%w[1ubq 1abc])
      r.downloaded.should eq %w[1UBQ 1ABC]
    end
  end

  describe "obsolete entries" do
    obsolete_url = "#{base}/data/status/obsolete.dat"

    it "downloads the list once, caches it under data/status, and answers questions" do
      with_tmpdir do |root|
        f = FakeFetcher.new({obsolete_url => chem_bytes("obsolete-excerpt.dat")})
        m = BS::PDBMirror.new(root, fetcher: f)
        m.obsolete?("116L").should be_true
        m.obsolete?("116l").should be_true
        m.obsolete?("1UBQ").should be_false
        m.replaced_by("116L").should eq ["216L"]
        m.replaced_by("179L").should eq [] of String
        m.replaced_by("1UBQ").should be_nil
        f.urls.size.should eq 1
        File.file?(File.join(root, "data/status/obsolete.dat")).should be_true
        # a second mirror object reads the cached file
        g = FakeFetcher.new({} of String => Bytes)
        BS::PDBMirror.new(root, fetcher: g).obsolete?("125D").should be_true
        g.urls.should be_empty
      end
    end

    it "lists local files that were withdrawn, without deleting them" do
      with_tmpdir do |root|
        f = FakeFetcher.new({obsolete_url => chem_bytes("obsolete-excerpt.dat")})
        m = BS::PDBMirror.new(root, fetcher: f)
        %w[116L 1UBQ 125D].each do |id|
          Dir.mkdir_p(File.dirname(m.path(id)))
          File.write(m.path(id), "x")
        end
        m.obsolete_present.should eq %w[116L 125D]
        File.file?(m.path("116L")).should be_true
      end
    end

    it "does not store an obsolete list that does not parse" do
      with_tmpdir do |root|
        m = BS::PDBMirror.new(root, fetcher: FakeFetcher.new({obsolete_url => "OBSLTE    bad\n".to_slice.dup}))
        expect_raises(Bio::ParseError) { m.obsolete? "1UBQ" }
        File.exists?(File.join(root, "data/status/obsolete.dat")).should be_false
      end
    end
  end

  network_it "downloads a small entry from the live archive and reads it" do
    with_tmpdir do |root|
      m = BS::PDBMirror.new(root)
      s = m.read("1CRN")
      s.atoms.size.should be > 300
      m.layout.ids.should eq ["1CRN"]
      m.obsolete?("116L").should be_true
    end
  end
end
