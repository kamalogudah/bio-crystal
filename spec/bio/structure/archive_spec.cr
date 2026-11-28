require "../../support/structure"

alias ML = Bio::Structure::MirrorLayout

private def chem(name : String) : String
  File.read(fixture_path("structure", "chemistry", name))
end

private def with_tmpdir(&)
  dir = File.join(Dir.tempdir, "bio-crystal-spec-#{Random::Secure.hex(6)}")
  begin
    yield dir
  ensure
    FileUtils.rm_rf(dir)
  end
end

private def touch(path : String, content : String = "x")
  Dir.mkdir_p(File.dirname(path))
  File.write(path, content)
end

private def gz(text : String) : Bytes
  io = IO::Memory.new
  Compress::Gzip::Writer.open(io) { |g| g << text }
  io.to_slice.dup
end

describe Bio::Structure::MirrorLayout do
  it "builds the divided paths the archive uses" do
    l = ML.new("/data/pdb")
    l.path("1UBQ").should eq "/data/pdb/data/structures/divided/mmCIF/ub/1ubq.cif.gz"
    l.path("1ubq", ML::Format::PDB).should eq "/data/pdb/data/structures/divided/pdb/ub/pdb1ubq.ent.gz"
    l.path("4HHB", ML::Format::PDBML).should eq "/data/pdb/data/structures/divided/XML/hh/4hhb.xml.gz"
    l.archive_path("1UBQ").should eq "data/structures/divided/mmCIF/ub/1ubq.cif.gz"
    l.archive_path("1UBQ", ML::Format::PDB).should eq "data/structures/divided/pdb/ub/pdb1ubq.ent.gz"
  end

  it "builds the all and flat paths" do
    a = ML.new("/data/pdb", ML::Layout::All)
    a.path("1UBQ").should eq "/data/pdb/data/structures/all/mmCIF/1ubq.cif.gz"
    a.path("1UBQ", ML::Format::PDB).should eq "/data/pdb/data/structures/all/pdb/pdb1ubq.ent.gz"
    a.archive_path("1UBQ").should eq "data/structures/all/mmCIF/1ubq.cif.gz"
    f = ML.new("/data/pdb", ML::Layout::Flat)
    f.path("1UBQ").should eq "/data/pdb/1ubq.cif.gz"
    f.path("1UBQ", ML::Format::PDB).should eq "/data/pdb/pdb1ubq.ent.gz"
    f.archive_path("1UBQ").should eq "data/structures/all/mmCIF/1ubq.cif.gz"
  end

  it "uses the two middle characters of the ID for the directory, also for IDs with digits and the boundary values" do
    l = ML.new("r")
    l.directory(ML::Format::MMCIF, "9ZZZ").should eq "r/data/structures/divided/mmCIF/zz"
    l.directory(ML::Format::MMCIF, "1A00").should eq "r/data/structures/divided/mmCIF/a0"
  end

  it "rejects anything that is not a PDB ID, so no path can escape the root" do
    l = ML.new("/data/pdb")
    ["", "1UB", "1UBQQ", "../etc", "1ub/", "ABCD", "1ub\n", "1UBQ/../x", " 1UBQ", "1ÜBQ"].each do |bad|
      expect_raises(ArgumentError, /Invalid PDB ID/) { l.path(bad) }
    end
    expect_raises(ArgumentError) { ML.check_id("abcd") }
    ML.check_id("1UbQ").should eq "1ubq"
  end

  it "lists the IDs present in each layout, sorted, ignoring other files" do
    with_tmpdir do |root|
      l = ML.new(root)
      %w[1UBQ 4HHB 1CRN].each { |id| touch(l.path(id)) }
      touch(l.path("1ABC", ML::Format::PDB))
      touch(File.join(root, "data/structures/divided/mmCIF/ub/readme.txt"))
      touch(File.join(root, "data/structures/divided/mmCIF/ub/2xyz.cif.gz")) # in the wrong subdirectory
      touch(File.join(root, "data/structures/divided/mmCIF/UPPER/1upp.cif.gz"))
      l.ids.should eq %w[1CRN 1UBQ 4HHB]
      l.ids(ML::Format::PDB).should eq ["1ABC"]
      l.ids(ML::Format::PDBML).should be_empty
      l.exists?("1ubq").should be_true
      l.exists?("9ZZZ").should be_false
    end
  end

  it "lists IDs in the all and flat layouts, and none for a missing directory" do
    with_tmpdir do |root|
      a = ML.new(File.join(root, "a"), ML::Layout::All)
      touch(a.path("1UBQ"))
      touch(a.path("1CRN"))
      a.ids.should eq %w[1CRN 1UBQ]
      f = ML.new(File.join(root, "f"), ML::Layout::Flat)
      touch(f.path("1UBQ"))
      touch(f.path("1UBQ", ML::Format::PDB))
      f.ids.should eq ["1UBQ"]
      f.ids(ML::Format::PDB).should eq ["1UBQ"]
      ML.new(File.join(root, "nothing")).ids.should be_empty
      ML.new(File.join(root, "nothing"), ML::Layout::All).ids.should be_empty
    end
  end

  it "finds files that are not valid gzip" do
    with_tmpdir do |root|
      l = ML.new(root)
      File.open(l.path("1UBQ").tap { |p| Dir.mkdir_p(File.dirname(p)) }, "wb") { |f| f.write(gz("data_1UBQ\n")) }
      touch(l.path("1CRN"), "not gzip at all")
      touch(l.path("2ABC"), "")
      File.open(l.path("3DEF").tap { |p| Dir.mkdir_p(File.dirname(p)) }, "wb") { |f| f.write(gz("")) }
      File.open(l.path("4HHB").tap { |p| Dir.mkdir_p(File.dirname(p)) }, "wb") { |f| f.write(gz("data_4HHB\n"*1000)[0, 20]) }
      l.corrupt.should eq %w[1CRN 2ABC 3DEF 4HHB]
    end
  end

  it "maps file names back to IDs" do
    ML::Format::MMCIF.id_of("1ubq.cif.gz").should eq "1ubq"
    ML::Format::MMCIF.id_of("1ubq.cif").should be_nil
    ML::Format::PDB.id_of("pdb1ubq.ent.gz").should eq "1ubq"
    ML::Format::PDB.id_of("1ubq.ent.gz").should be_nil
    ML::Format::PDBML.id_of("1ubq.xml.gz").should eq "1ubq"
    ML::Format::MMCIF.file_name("1ubq").should eq "1ubq.cif.gz"
  end
end

describe Bio::Structure::Obsolete do
  entries = BS::Obsolete.parse(chem("obsolete-excerpt.dat"))

  it "reads the entries of a real obsolete.dat excerpt, skipping the title line" do
    entries.size.should eq 12
    entries[0].id.should eq "116L"
    entries[0].date.should eq Time.utc(1994, 7, 31)
    entries[0].replaced_by.should eq ["216L"]
    entries[1].date.should eq Time.utc(1998, 4, 15)
  end

  it "reads entries with no successor and with a lower-case successor ID" do
    entries.find { |e| e.id == "179L" }.not_nil!.replaced_by.should be_empty
    entries.find { |e| e.id == "1BOV" }.not_nil!.replaced_by.should eq ["2XSC"]
  end

  it "maps two-digit years on either side of the 1971 start of the archive" do
    list = BS::Obsolete.parse("OBSLTE    15-JUL-26 12HH     36OF\nOBSLTE    01-JAN-71 1ABC\nOBSLTE    31-DEC-70 2ABC     3ABC 4ABC\n")
    list[0].date.should eq Time.utc(2026, 7, 15)
    list[1].date.should eq Time.utc(1971, 1, 1)
    list[2].date.should eq Time.utc(2070, 12, 31)
    list[2].replaced_by.should eq %w[3ABC 4ABC]
  end

  it "rejects malformed records with the line number" do
    e = expect_raises(Bio::ParseError, /no date and ID/) { BS::Obsolete.parse("title\nOBSLTE    31-JUL-94\n") }
    e.line_number.should eq 2
    e.format.should eq "obsolete.dat"
    expect_raises(Bio::ParseError, /Bad date/) { BS::Obsolete.parse("OBSLTE    31-JULY-94 116L\n") }
    expect_raises(Bio::ParseError, /Bad month/) { BS::Obsolete.parse("OBSLTE    31-XXX-94 116L\n") }
    expect_raises(Bio::ParseError, /Bad date/) { BS::Obsolete.parse("OBSLTE    31-FEB-94 116L\n") }
    expect_raises(Bio::ParseError, /Bad PDB ID/) { BS::Obsolete.parse("OBSLTE    31-JUL-94 116LX\n") }
  end

  it "gives no entries for empty text" do
    BS::Obsolete.parse("").should be_empty
    BS::Obsolete.parse(" LIST OF OBSOLETE COORDINATE ENTRIES AND SUCCESSORS\n").should be_empty
  end
end

describe Bio::Structure::EMDB do
  it "normalises identifiers and rejects the rest" do
    {"EMD-2500" => "EMD-2500", "emd_2500" => "EMD-2500", "2500" => "EMD-2500", "EMD-12345" => "EMD-12345", " 1001 " => "EMD-1001"}.each do |input, expected|
      BS::EMDB.check_id(input).should eq expected
    end
    ["", "EMD-", "EMD-123", "EMD-123456", "EMD-25a0", "../2500", "2500/x", "EMD-2500?x=1", "EMD--2500"].each do |bad|
      expect_raises(ArgumentError, /Invalid EMDB ID/) { BS::EMDB.check_id(bad) }
    end
  end

  describe "the entry document (EMD-2500)" do
    e = BS::EMDB.parse_entry(chem("emd-2500.json"))

    it "reads the entry-level fields" do
      e.id.should eq "EMD-2500"
      e.title.should eq "Substrate Recruitment Pathways in the Yeast Exosome by Electron Microscopy"
      e.method.should eq "singleParticle"
      e.resolution.should eq 25.0
      e.resolution_method.should eq "FSC 0.5 CUT-OFF"
      e.status.should eq "REL"
      e.deposition_date.not_nil!.should start_with "20"
      e.fitted_pdb_ids.should be_empty
    end

    it "reads the map description in the units of the API" do
      m = e.map.not_nil!
      m.file.should eq "emd_2500.map.gz"
      m.format.should eq "CCP4"
      m.data_type.should eq "IMAGE STORED AS FLOATING POINT NUMBER (4 BYTES)"
      m.dimensions.should eq({90, 90, 90})
      m.cell.should eq({270.0, 270.0, 270.0, 90.0, 90.0, 90.0})
      m.pixel_size.should eq({3.0, 3.0, 3.0})
      m.minimum.should eq -6.85323524
      m.maximum.should eq 17.96258926
      m.average.should eq 0.0
      m.std.should eq 0.99999934
      m.size_kbytes.should eq 2849
    end
  end

  it "rejects malformed documents with the format name" do
    expect_raises(Bio::ParseError, /Invalid EMDB JSON/) { BS::EMDB.parse_entry("{") }
    expect_raises(Bio::ParseError, /not an object/) { BS::EMDB.parse_entry("[]") }
    expect_raises(Bio::ParseError, /no emdb_id/) { BS::EMDB.parse_entry("{}") }
    expect_raises(Bio::ParseError, /no dimensions/) { BS::EMDB.parse_entry(%({"emdb_id":"EMD-1000","map":{}})) }
    e = expect_raises(Bio::ParseError, /no statistics/) do
      BS::EMDB.parse_entry(%({"emdb_id":"EMD-1000","map":{"dimensions":{"col":1,"row":1,"sec":1},"spacing":{"x":1,"y":1,"z":1},"pixel_spacing":{"x":{"valueOf_":"1"},"y":{"valueOf_":"1"},"z":{"valueOf_":"1"}},"cell":{"a":{"valueOf_":"1"}}}}))
    end
    e.format.should eq "EMDB"
  end

  it "accepts an entry without a map" do
    e = BS::EMDB.parse_entry(%({"emdb_id":"EMD-1000"}))
    e.map.should be_nil
    e.title.should eq ""
    e.resolution.should be_nil
  end
end

describe Bio::Structure::PDBe do
  it "validates and lower-cases IDs" do
    BS::PDBe.check_id("1UBQ").should eq "1ubq"
    ["1ub", "abcd", "1ubq/", "../a"].each { |bad| expect_raises(ArgumentError) { BS::PDBe.check_id(bad) } }
  end

  it "reads the entry summary (1UBQ)" do
    s = BS::PDBe.parse_summary(chem("1ubq-summary.json"))
    s.id.should eq "1UBQ"
    s.title.should eq "STRUCTURE OF UBIQUITIN REFINED AT 1.8 ANGSTROMS RESOLUTION"
    s.methods.should eq ["X-ray diffraction"]
    s.deposition_date.should eq "19870102"
    s.release_date.should eq "19870416"
    s.revision_date.should eq "20240214"
    s.authors.should eq ["Vijay-Kumar, S.", "Bugg, C.E.", "Cook, W.J."]
    s.entity_counts["polypeptide"].should eq 1
    s.entity_counts["water"].should eq 1
    s.assemblies.should eq [{"1", "monomer"}]
  end

  it "rejects malformed summaries" do
    expect_raises(Bio::ParseError, /Invalid PDBe JSON/) { BS::PDBe.parse_summary("[") }
    expect_raises(Bio::ParseError, /not an object/) { BS::PDBe.parse_summary("3") }
    expect_raises(Bio::ParseError, /empty/) { BS::PDBe.parse_summary("{}") }
    expect_raises(Bio::ParseError, /no summary/) { BS::PDBe.parse_summary(%({"1abc":[]})) }
  end
end
