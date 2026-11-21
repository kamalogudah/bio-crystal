require "../../support/structure"

private def sig(s)
  StructureSpec.signature(s)
end

describe "structure round trips" do
  disorder = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))

  it "round-trips disorder, altlocs, insertion codes, models, and cell through PDB" do
    text = BS::PDBFile.to_s(disorder)
    again = BS::PDBFile.read(text)
    sig(again).should eq sig(disorder)
    again.cell.should eq disorder.cell
    again.header["title"].should eq disorder.header["title"]
    again[0]["A"][2]["CA"].anisou.should eq disorder[0]["A"][2]["CA"].anisou
    again[0]["A"][3].as(BS::DisorderedResidue).resnames.should eq ["SER", "PRO"]
    again[0]["A"][2]["OG"].as(BS::DisorderedAtom).altlocs.should eq ['A', 'B']
    # writing is stable
    BS::PDBFile.to_s(again).should eq text
  end

  it "round-trips through mmCIF" do
    text = BS::MMCIFFile.to_s(disorder)
    again = BS::MMCIFFile.read(text)
    sig(again).should eq sig(disorder)
    again.cell.should eq disorder.cell
    again[0]["A"][2]["CA"].anisou.should eq disorder[0]["A"][2]["CA"].anisou
    BS::MMCIFFile.to_s(again).should eq text
  end

  it "converts PDB to mmCIF to PDB without change" do
    via = BS::MMCIFFile.read(BS::MMCIFFile.to_s(disorder))
    sig(BS::PDBFile.read(BS::PDBFile.to_s(via))).should eq sig(disorder)
  end

  it "renumbers serials by default and keeps them on request" do
    renumbered = BS::PDBFile.to_s(disorder)
    renumbered.lines.select(&.starts_with?("ATOM")).first(3).map(&.[6, 5].strip).should eq %w[1 2 3]
    kept = BS::PDBFile.to_s(disorder, preserve_serials: true)
    BS::PDBFile.read(kept).atoms(true).map(&.serial).should eq disorder.atoms(true).map(&.serial)
  end

  it "writes TER between polymer and heterogens and no MODEL lines for one model" do
    text = BS::PDBFile.to_s(disorder)
    text.lines.index!(&.starts_with?("TER")).should be < text.lines.index!(&.starts_with?("HETATM"))
    one = BS::Structure.new("1ABC")
    one.add(BS::Model.new(0))
    one[0].add(BS::Chain.new("A"))
    BS::PDBFile.to_s(one).should_not contain("MODEL")
  end

  it "refuses multi-character chain IDs in PDB but keeps them in mmCIF" do
    s = BS::Structure.new("1ABC")
    s.add(BS::Model.new(0))
    s[0].add(BS::Chain.new("AA"))
    r = BS::Residue.new({" ", 1, ' '}, "GLY")
    r.add(BS::Atom.new("CA", BS::Vec3.new(1, 2, 3), element: "C", serial: 1))
    s[0]["AA"].add(r)
    expect_raises(ArgumentError, /single column/) { BS::PDBFile.to_s(s) }
    BS::MMCIFFile.read(BS::MMCIFFile.to_s(s))[0]["AA"][1]["CA"].coord.should eq BS::Vec3.new(1, 2, 3)
  end

  it "quotes atom names with primes in mmCIF" do
    s = BS::Structure.new("1ABC")
    s.add(BS::Model.new(0))
    s[0].add(BS::Chain.new("A"))
    r = BS::Residue.new({" ", 1, ' '}, "A")
    r.add(BS::Atom.new("O5'", BS::Vec3.new(1, 2, 3), element: "O", serial: 1))
    r.add(BS::Atom.new("C1'", BS::Vec3.new(2, 2, 3), element: "C", serial: 2))
    s[0]["A"].add(r)
    text = BS::MMCIFFile.to_s(s)
    text.should contain %( "O5'" )
    BS::MMCIFFile.read(text)[0]["A"][1].atoms.map(&.name).should eq ["O5'", "C1'"]
  end

  it "round-trips the real fixtures to the PDB precision" do
    %w[1CRN 1UBQ].each do |id|
      s = BS::PDBFile.read_file(fixture_path("pdb", "#{id}.pdb"))
      {BS::PDBFile.read(BS::PDBFile.to_s(s)), BS::MMCIFFile.read(BS::MMCIFFile.to_s(s))}.each do |t|
        t.atoms.size.should eq s.atoms.size
        t.atoms.zip(s.atoms).each do |a, b|
          a.coord.close?(b.coord, 1e-9).should be_true
          {a.name, a.parent.resname, a.bfactor}.should eq({b.name, b.parent.resname, b.bfactor})
        end
      end
    end
  end

  it "keeps the 1UBQ waters as hetero field W" do
    s = BS::PDBFile.read_file(fixture_path("pdb", "1UBQ.pdb"))
    s[0]["A"].residues.count(&.water?).should eq 58
    BS::MMCIFFile.read(BS::MMCIFFile.to_s(s))[0]["A"].residues.count(&.water?).should eq 58
  end

  describe "BS.read" do
    it "chooses the format from the extension or content" do
      %w[disorder.pdb disorder.cif disorder.xml disorder.bcif].each do |f|
        sig(BS.read(fixture_path("structure", f))).should eq sig(disorder)
      end
    end

    it "sniffs content for unknown extensions and unpacks gzip" do
      dir = File.join(Dir.tempdir, "bio-crystal-spec-#{Random::Secure.hex(4)}")
      Dir.mkdir_p(dir)
      begin
        File.write(File.join(dir, "x.txt"), StructureSpec.fixture("disorder.cif"))
        sig(BS.read(File.join(dir, "x.txt"))).should eq sig(disorder)
        File.write(File.join(dir, "y.dat"), StructureSpec.fixture("disorder.xml"))
        sig(BS.read(File.join(dir, "y.dat"))).should eq sig(disorder)
        File.open(File.join(dir, "z.cif.gz"), "w") do |f|
          Compress::Gzip::Writer.open(f) { |gz| gz << StructureSpec.fixture("disorder.cif") }
        end
        sig(BS.read(File.join(dir, "z.cif.gz"))).should eq sig(disorder)
      ensure
        FileUtils.rm_rf(dir)
      end
    end
  end
end
