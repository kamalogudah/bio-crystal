require "../../support/structure"

private def block(text)
  BS::CIF.parse(text).first
end

describe BS::CIF do
  it "reads items, loops, comments, quotes, and text fields" do
    b = block(<<-CIF)
      # leading comment
      data_TEST
      _entry.id   TEST
      _a.single 'two words'   # trailing comment
      _a.other "it's"
      _a.long
      ;first line
      second line
      ;
      loop_
      _atom.id
      _atom.name
      1 "O5'"
      2 'C1''
      3 ?
      DATA_NEXT
      _x.y 1
      CIF
    blocks = BS::CIF.parse(File.read(fixture_path("structure", "disorder.cif")))
    blocks.size.should eq 1
    b.name.should eq "TEST"
    b.value("_entry.id").should eq "TEST"
    b.value("_a.single").should eq "two words"
    b.value("_a.other").should eq "it's"
    b.value("_a.long").should eq "first line\nsecond line"
    atoms = b["atom"]
    atoms.size.should eq 3
    atoms.column("name").should eq ["O5'", "C1'", "?"]
    atoms.present(2, "name").should be_nil
    atoms.present(1, "id").should eq "2"
    BS::CIF.parse("data_A\n_x.y 1\ndata_B\n_x.y 2\n").map(&.value("_x.y")).should eq ["1", "2"]
  end

  it "treats tags and keywords as case-insensitive" do
    b = block("DATA_X\nLOOP_\n_Atom_Site.ID\n_Atom_Site.Cartn_X\n1 2.5\n")
    b["ATOM_SITE"][0, "cartn_x"].should eq "2.5"
    b["_atom_site"]?.should_not be_nil
  end

  it "keeps a semicolon inside a line as data" do
    block("data_X\n_a.b x;y\n").value("_a.b").should eq "x;y"
  end

  it "rejects malformed input with line numbers" do
    expect_raises(Bio::ParseError, /Unterminated quoted/) { BS::CIF.parse("data_X\n_a.b 'oops\n") }
    expect_raises(Bio::ParseError, /Unterminated text field/) { BS::CIF.parse("data_X\n_a.b\n;never closed\n") }
    expect_raises(Bio::ParseError, /do not fill/) { BS::CIF.parse("data_X\nloop_\n_a.x\n_a.y\n1 2 3\n") }
    expect_raises(Bio::ParseError, /has no value/) { BS::CIF.parse("data_X\n_a.b\n") }
    expect_raises(Bio::ParseError, /outside a data block/) { BS::CIF.parse("_a.b 1\n") }
    expect_raises(Bio::ParseError, /no tags/) { BS::CIF.parse("data_X\nloop_\n1 2\n") }
    ex = expect_raises(Bio::ParseError) { BS::CIF.parse("data_X\n_a.b 1\n\nstray\n") }
    ex.line_number.should eq 4
  end

  it "quotes values for writing" do
    BS::CIF.quote("plain").should eq "plain"
    BS::CIF.quote("two words").should eq "'two words'"
    BS::CIF.quote("O5'").should eq %("O5'")
    BS::CIF.quote("'x").should eq %("'x")
    BS::CIF.quote("").should eq "?"
    BS::CIF.quote(".").should eq "'.'"
    BS::CIF.quote("_tag").should eq "'_tag'"
    BS::CIF.quote("data_x").should eq "'data_x'"
    expect_raises(ArgumentError) { BS::CIF.quote("a\nb") }
    expect_raises(ArgumentError) { BS::CIF.quote(%(a 'b" c)) }
  end

  it "reports missing columns and rows" do
    b = block("data_X\nloop_\n_a.x\n1\n2\n")
    expect_raises(KeyError, /no column/) { b["a"][0, "nope"] }
    expect_raises(IndexError) { b["a"][5, "x"] }
    b["a"][5, "x"]?.should be_nil
    expect_raises(KeyError) { b["missing"] }
  end
end

describe BS::MMCIFFile do
  it "chooses chain IDs from auth or label asym IDs" do
    text = StructureSpec.fixture("disorder.cif")
    auth = BS::MMCIFFile.read(text)
    auth[0].chains.map(&.id).should eq ["A"]
    auth[0]["A"][{"W", 101, ' '}].label_asym_id.should eq "B"
    auth[0]["A"][{"H_ZN", 102, ' '}].label_asym_id.should eq "C"
    auth[0]["A"][{" ", 1, ' '}].auth_asym_id.should eq "A"
    label = BS::MMCIFFile.read(text, chain: BS::MMCIFFile::Chains::Label)
    label[0].chains.map(&.id).should eq ["A", "B", "C"]
    label[0]["B"].residues.first.auth_asym_id.should eq "A"
    label[0]["B"].residues.map(&.id).should eq [{"W", 101, ' '}]
  end

  it "selects a data block and reports a missing one" do
    two = "data_A\n_entry.id A\ndata_B\n_entry.id B\n"
    BS::MMCIFFile.read(two, block: "B").id.should eq "B"
    expect_raises(KeyError) { BS::MMCIFFile.read(two, block: "C") }
    expect_raises(Bio::ParseError, /No data block/) { BS::MMCIFFile.read("# nothing\n") }
  end

  it "reports rows with missing columns or bad numbers" do
    expect_raises(Bio::ParseError, /lacks required columns/) { BS::MMCIFFile.read("data_X\nloop_\n_atom_site.id\n1\n") }
    head = "data_X\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
    expect_raises(Bio::ParseError, /Invalid Cartn_y.*row 1/) { BS::MMCIFFile.read(head + "1 CA GLY A 1 1.0 abc 3.0\n") }
    expect_raises(Bio::ParseError, /Invalid residue number/) { BS::MMCIFFile.read(head + "1 CA GLY A x 1.0 2.0 3.0\n") }
    expect_raises(Bio::ParseError, /Missing Cartn_x/) { BS::MMCIFFile.read(head + "1 CA GLY A 1 ? 2.0 3.0\n") }
  end

  it "reads atom_site without optional columns" do
    head = "data_X\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.auth_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
    s = BS::MMCIFFile.read(head + "1 CA GLY A 7 1.0 2.0 3.0\n")
    a = s[0]["A"][7]["CA"]
    {a.occupancy, a.bfactor, a.element, a.altloc}.should eq({1.0, 0.0, "C", ' '})
    s.models.first.serial.should eq 1
  end

  it "skips atom sites of an entry with none" do
    BS::MMCIFFile.read("data_X\n_entry.id X\n").models.should be_empty
  end
end
