require "../../support/structure"

private def tool(name)
  File.read(fixture_path("structure", "tools", name))
end

describe BS::DSSP do
  it "parses residues, chain breaks, icodes, and disulphide cysteines" do
    t = BS::DSSP.parse(tool("example.dssp"))
    t.size.should eq 6 # the chain-break line is skipped
    m = t[{"A", {" ", 1, ' '}}]
    {m.aa, m.ss, m.acc, m.phi, m.psi}.should eq({'M', '-', 100, nil, 127.6}) # blank structure reads '-', phi 360 is undefined
    q = t[{"A", {" ", 2, ' '}}]
    {q.ss, q.bp1, q.acc, q.phi, q.psi}.should eq({'E', 35, 66, -111.2, 129.8})
    t[{"A", {" ", 3, 'A'}}].aa.should eq 'I'
    t[{"A", {" ", 4, ' '}}].aa.should eq 'C' # lower case marks a bridged cysteine
    t[{"A", {" ", 5, ' '}}].ss.should eq 'H'
    t[{"A", {" ", 7, ' '}}].psi.should be_nil
    t[{"A", {" ", 7, ' '}}].index.should eq 6
  end

  it "gives accessibility relative to the maximum for the residue type" do
    t = BS::DSSP.parse(tool("example.dssp"))
    t[{"A", {" ", 1, ' '}}].relative_acc.not_nil!.should be_close(100 / 224.0, 1e-12) # M
    t[{"A", {" ", 5, ' '}}].relative_acc.not_nil!.should be_close(40 / 104.0, 1e-12)  # G
    t[{"A", {" ", 4, ' '}}].relative_acc.not_nil!.should be_close(0.0, 1e-12)         # C
    BS::DSSP::Entry.new(1, 'X', 'H', 0, 0, 10, nil, nil).relative_acc.should be_nil
  end

  it "rejects output without a table or with bad numbers" do
    expect_raises(Bio::ParseError, /No DSSP residue table/) { BS::DSSP.parse("nothing here\n") }
    hdr = "  #  RESIDUE AA STRUCTURE BP1 BP2  ACC\n"
    bad = "    1    1 A M  E".ljust(34) + " xxx".ljust(30)
    expect_raises(Bio::ParseError, /accessibility/) { BS::DSSP.parse(hdr + bad + "\n") }
    expect_raises(Bio::ParseError, /residue number/) { BS::DSSP.parse(hdr + "    1  x  A M  E".ljust(40) + "\n") }
  end

  it "reports a missing program" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    expect_raises(Bio::CommandError) { BS::DSSP.run(s, command: ["bio-crystal-no-such-dssp", "{in}", "{out}"]) }
  end

  it "runs a program that writes output, with the input written as PDB" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    dssp_text = tool("example.dssp")
    script = "cp #{Process.quote(fixture_path("structure", "tools", "example.dssp"))} \"$2\" && grep -c ^ATOM \"$1\" > \"$2.count\""
    t = BS::DSSP.run(s, command: ["sh", "-c", script, "sh", "{in}", "{out}"])
    t.size.should eq 6
    dssp_text.should contain("DSSP")
  end

  it "reports a program that wrote no output" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    expect_raises(Bio::ParseError, /no output/) { BS::DSSP.run(s, command: ["true", "{in}", "{out}"]) }
  end

  it "needs a model to run" do
    expect_raises(ArgumentError, /no model/) { BS::DSSP.run(BS::Structure.new("x"), command: ["true"]) }
  end
end

describe BS::NACCESS do
  it "parses per-residue accessibilities" do
    t = BS::NACCESS.parse(tool("example.rsa"))
    t.size.should eq 4
    e = t[{"A", {" ", 1, ' '}}]
    {e.resname, e.all_abs, e.all_rel, e.side_abs, e.main_rel, e.polar_rel}.should eq({"MET", 120.5, 64.2, 90.1, 80.1, 40.0})
    t[{"A", {" ", 3, 'A'}}].all_abs.should eq 0.0
    t[{"B", {" ", 10, ' '}}].resname.should eq "GLY"
  end

  it "rejects empty and malformed output" do
    expect_raises(Bio::ParseError, /No NACCESS/) { BS::NACCESS.parse("REM only remarks\n") }
    expect_raises(Bio::ParseError, /Expected 10 values/) { BS::NACCESS.parse("RES MET A   1    1.0 2.0\n") }
    expect_raises(Bio::ParseError, /Invalid value/) { BS::NACCESS.parse("RES MET A   1    1.0 x 3 4 5 6 7 8 9 10\n") }
    expect_raises(Bio::ParseError, /too short/) { BS::NACCESS.parse("RES MET\n") }
  end

  it "runs a program through the command template" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    script = "cp #{Process.quote(fixture_path("structure", "tools", "example.rsa"))} input.rsa"
    BS::NACCESS.run(s, command: ["sh", "-c", script, "sh", "{in}"]).size.should eq 4
    expect_raises(Bio::CommandError) { BS::NACCESS.run(s, command: ["bio-crystal-no-such-naccess", "{in}"]) }
  end
end

describe BS::PSEA do
  it "reads the first p-sea block" do
    BS::PSEA.parse(tool("example.sea")).should eq "ccaaaaaaaccbbbbbccbbaa"
  end

  it "rejects missing blocks and unknown letters" do
    expect_raises(Bio::ParseError, /No >p-sea/) { BS::PSEA.parse(">other\nabc\n") }
    expect_raises(Bio::ParseError, /Unexpected assignment 'x'/) { BS::PSEA.parse(">p-sea\nabx\n") }
    BS::PSEA.parse(">p-sea\n\n").should eq ""
  end

  it "runs a program through the command template" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    script = "cp #{Process.quote(fixture_path("structure", "tools", "example.sea"))} input.sea"
    BS::PSEA.run(s, command: ["sh", "-c", script, "sh", "{in}"]).size.should eq 22
  end
end

describe "temporary files for tools" do
  it "removes the temporary directory afterwards, even on failure" do
    s = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
    seen = nil
    begin
      BS::Tools.with_pdb_file(s) do |dir, path|
        seen = dir
        File.exists?(path).should be_true
        File.read(path).should contain("ATOM")
        File.read(path).should_not contain("MODEL")
        raise "boom"
      end
    rescue ex
      ex.message.should eq "boom"
    end
    Dir.exists?(seen.not_nil!).should be_false
  end
end
