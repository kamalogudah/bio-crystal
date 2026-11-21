require "../../support/structure"

private def crystal_fixture(name : String) : String
  File.read(fixture_path("structure", "crystal", name))
end

private def max_deviation(a : Array(BS::Atom), b : Array(BS::Atom)) : Float64
  a.size.should eq b.size
  a.zip(b).max_of { |x, y| (x.coord - y.coord).norm }
end

describe BS::Assembly do
  describe ".expand" do
    it "expands lists, ranges, and products" do
      BS::Assembly.expand("1").should eq [["1"]]
      BS::Assembly.expand("1,2,3").should eq [["1"], ["2"], ["3"]]
      BS::Assembly.expand("(1-3)").should eq [["1"], ["2"], ["3"]]
      BS::Assembly.expand("(1,3-5,9)").should eq [["1"], ["3"], ["4"], ["5"], ["9"]]
      BS::Assembly.expand("(1-2)(3-4)").should eq [["1", "3"], ["1", "4"], ["2", "3"], ["2", "4"]]
      BS::Assembly.expand("(X0)(1-2)").should eq [["X0", "1"], ["X0", "2"]]
      BS::Assembly.expand("(1,2)(3)(4,5)").should eq [["1", "3", "4"], ["1", "3", "5"], ["2", "3", "4"], ["2", "3", "5"]]
      BS::Assembly.expand(" ( 1 - 2 ) ").should eq [["1"], ["2"]]
      BS::Assembly.expand("'1,2'").should eq [["1"], ["2"]]
      BS::Assembly.expand("(5-5)").should eq [["5"]]
      BS::Assembly.expand("(1-60)").size.should eq 60
      BS::Assembly.expand("(1-60)(61-88)").size.should eq 60 * 28
    end

    it "rejects malformed expressions" do
      ["", "()", "(1-)", "(-3)", "(3-1)", "(1,)", "(,1)", "(1", "1)", "(1)(", "(1)x", "(a-c)", "()()", "(1)(2"].each do |bad|
        expect_raises(Bio::ParseError) { BS::Assembly.expand(bad) }
      end
    end
  end

  describe "from a PDB file's REMARK 350" do
    it "reads operators, chains, and details" do
      s = BS::PDBFile.read(crystal_fixture("1AIE.pdb"))
      s.assemblies.size.should eq 1
      a = s.assemblies[0]
      a.id.should eq "1"
      a.details.to_s.downcase.should contain "tetrameric"
      a.generators.size.should eq 1
      g = a.generators[0]
      {g.chain_ids, g.kind}.should eq({["A"], BS::Assembly::ChainKind::Auth})
      g.operators.size.should eq 4
      g.operators[0].identity?.should be_true
      g.operators[1].rotation.to_a.should eq [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]]
      g.operators[1].translation.to_a.should eq [0.0, 45.5, 0.0]
      a.size.should eq 4
      a.operators.map(&.name).should eq ["1", "2", "3", "4"]
    end

    it "reads a monomer that lists only the identity" do
      s = BS::PDBFile.read(File.read(fixture_path("pdb", "1CRN.pdb")))
      a = s.assemblies.first
      a.operators.size.should eq 1
      a.operators[0].identity?.should be_true
      a.details.to_s.downcase.should contain "monomeric"
      a.build(s).atoms.size.should eq s.atoms.size
    end

    it "builds the published assembly's coordinates" do
      s = BS::PDBFile.read(crystal_fixture("1AIE.pdb"))
      built = s.assemblies[0].build(s)
      reference = BS::PDBFile.read(crystal_fixture("1AIE-assembly1.pdb")) # RCSB's own generated coordinates, 3 decimals
      max_deviation(built.atoms, reference.atoms).should be < 1.5e-3
      reference[0].chains.size.should eq 1 # PDB-format assembly files reuse one chain ID, so the reader merges the copies
      built[0].chains.size.should eq 4
      built.atoms.map(&.name).should eq reference.atoms.map(&.name)
    end

    it "has no assemblies when the file has no REMARK 350" do
      BS::PDBFile.read("ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C\n").assemblies.should be_empty
    end

    it "handles several biomolecules, continuation lines, and several APPLY blocks" do
      text = <<-PDB
        REMARK 350 BIOMOLECULE: 1
        REMARK 350 APPLY THE FOLLOWING TO CHAINS: A, B,
        REMARK 350                    AND CHAINS: C
        REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
        REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
        REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
        REMARK 350 BIOMOLECULE: 2
        REMARK 350 APPLY THE FOLLOWING TO CHAINS: A
        REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
        REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
        REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
        REMARK 350   BIOMT1   2  1.000000  0.000000  0.000000       10.00000
        REMARK 350   BIOMT2   2  0.000000  1.000000  0.000000        0.00000
        REMARK 350   BIOMT3   2  0.000000  0.000000  1.000000        0.00000
        REMARK 350 APPLY THE FOLLOWING TO CHAINS: B
        REMARK 350   BIOMT1   1  0.000000 -1.000000  0.000000        0.00000
        REMARK 350   BIOMT2   1  1.000000  0.000000  0.000000        0.00000
        REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
        ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C
        PDB
      s = BS::PDBFile.read(text)
      s.assemblies.map(&.id).should eq ["1", "2"]
      s.assemblies[0].generators[0].chain_ids.should eq ["A", "B", "C"]
      s.assemblies[1].generators.map(&.chain_ids).should eq [["A"], ["B"]]
      s.assemblies[1].generators.map(&.operators.size).should eq [2, 1]
      s.assemblies[1].size.should eq 3
      s.assemblies[1].generators[1].operators[0].rotation.to_a.should eq [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]
    end

    it "reports BIOMT rows that are incomplete, out of order, or not numbers" do
      head = "REMARK 350 BIOMOLECULE: 1\nREMARK 350 APPLY THE FOLLOWING TO CHAINS: A\n"
      row = ->(k : Int32, serial : Int32) { "REMARK 350   BIOMT#{k}   #{serial}  1.000000  0.000000  0.000000        0.00000\n" }
      expect_raises(Bio::ParseError, /rows 1, 2, 3/) { BS::PDBFile.read(head + row.call(1, 1) + row.call(2, 1)) }
      expect_raises(Bio::ParseError, /rows 1, 2, 3/) { BS::PDBFile.read(head + row.call(1, 1) + row.call(3, 1) + row.call(2, 1)) }
      expect_raises(Bio::ParseError, /rows 1, 2, 3/) { BS::PDBFile.read(head + row.call(1, 1) + row.call(2, 2) + row.call(3, 1)) }
      err = expect_raises(Bio::ParseError, /Invalid BIOMT number/) { BS::PDBFile.read(head + "REMARK 350   BIOMT1   1  1.0  x  0.0  0.0\n") }
      err.line_number.should eq 3
    end
  end

  describe "from an mmCIF file's _pdbx_struct_assembly" do
    it "reads generators, label chains, and the operator list" do
      s = BS::MMCIFFile.read(crystal_fixture("1AIE.cif"))
      a = s.assemblies[0]
      g = a.generators[0]
      {g.chain_ids, g.kind, g.operators.size}.should eq({["A", "B"], BS::Assembly::ChainKind::Label, 4})
      g.operators.map(&.name).should eq ["1", "2", "3", "4"]
      g.operators[3].translation.to_a.should eq [0.0, 45.5, 0.0]
      s.symmetry_operations.should be_empty # this entry lists no operators of its own
    end

    it "builds the published assemblies' coordinates, in the published order" do
      {"1AIE" => 1220, "3SSI" => 0}.each do |id, atoms|
        s = BS::MMCIFFile.read(crystal_fixture("#{id}.cif"))
        built = s.assemblies[0].build(s)
        reference = BS::MMCIFFile.read(crystal_fixture("#{id}-assembly1.cif"))
        built.atoms.size.should eq reference.atoms.size
        built.atoms.size.should eq atoms unless atoms == 0
        max_deviation(built.atoms, reference.atoms).should be < 1e-3
        built.atoms.map(&.name).should eq reference.atoms.map(&.name)
        built.residues.map(&.resname).should eq reference.residues.map(&.resname)
        # Waters (label chain B) ride along with chain A and come out in the same chain.
        built[0].chains.map(&.id).should eq(s.assemblies[0].operators.size.times.map { |k| k == 0 ? "A" : "A-#{k + 1}" }.to_a)
      end
    end

    it "agrees with the PDB route for the same entry" do
      from_pdb = BS::PDBFile.read(crystal_fixture("1AIE.pdb"))
      from_cif = BS::MMCIFFile.read(crystal_fixture("1AIE.cif"))
      max_deviation(from_pdb.assemblies[0].build(from_pdb).atoms, from_cif.assemblies[0].build(from_cif).atoms).should be < 1.5e-3
    end

    it "builds from a structure read with label chain IDs" do
      s = BS::MMCIFFile.read(crystal_fixture("1AIE.cif"), chain: BS::MMCIFFile::Chains::Label)
      built = s.assemblies[0].build(s)
      built.atoms.size.should eq 1220
      built[0].chains.first.id.should eq "A"
    end

    it "gives a structure with no assembly categories an empty list" do
      BS::MMCIFFile.read(StructureSpec.fixture("disorder.cif")).assemblies.should be_empty
    end

    it "composes product expressions as matrix products, the first factor applied last" do
      text = <<-CIF
        data_x
        loop_
        _pdbx_struct_assembly.id
        _pdbx_struct_assembly.details
        1 'two of three'
        loop_
        _pdbx_struct_assembly_gen.assembly_id
        _pdbx_struct_assembly_gen.oper_expression
        _pdbx_struct_assembly_gen.asym_id_list
        1 '(1,2)(3)' A
        loop_
        _pdbx_struct_oper_list.id
        _pdbx_struct_oper_list.matrix[1][1]
        _pdbx_struct_oper_list.matrix[1][2]
        _pdbx_struct_oper_list.matrix[1][3]
        _pdbx_struct_oper_list.vector[1]
        _pdbx_struct_oper_list.matrix[2][1]
        _pdbx_struct_oper_list.matrix[2][2]
        _pdbx_struct_oper_list.matrix[2][3]
        _pdbx_struct_oper_list.vector[2]
        _pdbx_struct_oper_list.matrix[3][1]
        _pdbx_struct_oper_list.matrix[3][2]
        _pdbx_struct_oper_list.matrix[3][3]
        _pdbx_struct_oper_list.vector[3]
        1 1 0 0 0  0 1 0 0  0 0 1 0
        2 1 0 0 10 0 1 0 0  0 0 1 0
        3 0 -1 0 0 1 0 0 0  0 0 1 0
        CIF
      a = BS::MMCIFFile.read(text).assemblies[0]
      a.details.should eq "two of three"
      ops = a.operators
      ops.map(&.name).should eq ["1x3", "2x3"]
      p = BS::Vec3.new(1, 2, 3)
      # Operator 3 (rotate 90 degrees about z) first, then 2 (translate by 10 in x).
      ops[1].transform.apply(p).close?(BS::Vec3.new(-2 + 10, 1, 3)).should be_true
      ops[0].transform.apply(p).close?(BS::Vec3.new(-2, 1, 3)).should be_true
    end

    it "reports an unknown operator, a missing operator list, and bad matrix cells" do
      gen = "data_x\nloop_\n_pdbx_struct_assembly_gen.assembly_id\n_pdbx_struct_assembly_gen.oper_expression\n_pdbx_struct_assembly_gen.asym_id_list\n1 %s A\n"
      expect_raises(Bio::ParseError, /oper_list/) { BS::MMCIFFile.read(gen % "1") }
      cols = (1..3).flat_map { |i| (1..3).map { |j| "_pdbx_struct_oper_list.matrix[#{i}][#{j}]" } + ["_pdbx_struct_oper_list.vector[#{i}]"] }
      ops = ->(row : String) { "loop_\n_pdbx_struct_oper_list.id\n#{cols.join("\n")}\n#{row}\n" }
      expect_raises(Bio::ParseError, /operator "2"/) { BS::MMCIFFile.read(gen % "2" + ops.call("1 1 0 0 0 0 1 0 0 0 0 1 0")) }
      expect_raises(Bio::ParseError, /is not a number/) { BS::MMCIFFile.read(gen % "1" + ops.call("1 1 0 0 0 0 1 0 0 0 0 x 0")) }
      expect_raises(Bio::ParseError, /lacks/) { BS::MMCIFFile.read(gen % "1" + ops.call("1 1 0 0 0 0 1 0 0 0 0 ? 0")) }
      expect_raises(Bio::ParseError, /Reversed range/) { BS::MMCIFFile.read(gen % "'(3-1)'" + ops.call("1 1 0 0 0 0 1 0 0 0 0 1 0")) }
    end
  end

  describe "#build" do
    s = BS::PDBFile.read(crystal_fixture("1AIE.pdb"))

    it "names copies like RCSB, or from a pool of single characters" do
      a = s.assemblies[0]
      a.build(s)[0].chains.map(&.id).should eq ["A", "A-2", "A-3", "A-4"]
      pooled = a.build(s, naming: BS::Assembly::ChainNaming::Pool)
      pooled[0].chains.map(&.id).should eq ["A", "B", "C", "D"]
      # The pooled result is writable as PDB and reads back to the same coordinates.
      back = BS::PDBFile.read(BS::PDBFile.to_s(pooled))
      back.chains.map(&.id).should eq ["A", "B", "C", "D"]
      max_deviation(back.atoms, pooled.atoms).should be < 1e-3
      expect_raises(ArgumentError, /single column/) { BS::PDBFile.to_s(a.build(s)) }
    end

    it "does not reuse an ID a later chain already has, and falls back to suffixes when the pool is empty" do
      a = BS::Assembly.new("1", [BS::Assembly::Generator.new(["A", "B"], [BS::Assembly::Operator.new("1", BS::Mat3.identity, BS::Vec3::ZERO),
                                                                          BS::Assembly::Operator.new("2", BS::Mat3.identity, BS::Vec3.new(5, 0, 0))],
        BS::Assembly::ChainKind::Auth)])
      two = BS::Structure.new("t")
      m = two.add(BS::Model.new(0))
      {"A", "B"}.each do |cid|
        c = m.add(BS::Chain.new(cid))
        r = c.add(BS::Residue.new({" ", 1, ' '}, "ALA"))
        r.add(BS::Atom.new("CA", BS::Vec3.new(1, 2, 3), element: "C"))
      end
      out = a.build(two, naming: BS::Assembly::ChainNaming::Pool)
      out[0].chains.map(&.id).should eq ["A", "B", "C", "D"] # C and D, not B again
      many = BS::Assembly.new("1", [BS::Assembly::Generator.new(["A"], Array.new(70) { |k| BS::Assembly::Operator.new(k.to_s, BS::Mat3.identity, BS::Vec3.new(k, 0, 0)) },
        BS::Assembly::ChainKind::Auth)])
      ids = many.build(two, naming: BS::Assembly::ChainNaming::Pool)[0].chains.map(&.id)
      ids.uniq.size.should eq 70                 # 62 single characters, minus the original B in use, minus the original A: 60 free; the rest are suffixed
      ids.count { |i| i.size == 1 }.should eq 61 # the original A and the 60 pool characters
      ids.last.should eq "A-70"
    end

    it "renumbers atom serials from 1 and leaves the source untouched" do
      before = s.atoms.map(&.coord)
      built = s.assemblies[0].build(s)
      built.atoms(true).map(&.serial).should eq((1..built.atoms(true).size).to_a)
      s.atoms.map(&.coord).should eq before
      built.id.should eq "1AIE-assembly1"
      built.cell.should be_nil
    end

    it "builds from the requested model and rejects a missing one or a missing chain" do
      nmr = BS::PDBFile.read(File.read(fixture_path("pdb", "2MAG.pdb")))
      nmr.size.should be > 1
      a = BS::Assembly.new("1", [BS::Assembly::Generator.new(["A"], [BS::Assembly::Operator.new("1", BS::Mat3.identity, BS::Vec3::ZERO)], BS::Assembly::ChainKind::Auth)])
      first = a.build(nmr, model: 0)
      third = a.build(nmr, model: 2)
      first.atoms.size.should eq nmr[0].atoms.size
      (first.atoms.first.coord - third.atoms.first.coord).norm.should be > 0.0
      third.atoms.first.coord.close?(nmr[2].atoms.first.coord).should be_true
      expect_raises(IndexError, /no model 99/) { a.build(nmr, model: 99) }
      missing = BS::Assembly.new("2", [BS::Assembly::Generator.new(["Z"], [BS::Assembly::Operator.new("1", BS::Mat3.identity, BS::Vec3::ZERO)], BS::Assembly::ChainKind::Auth)])
      expect_raises(KeyError, /chain Z/) { missing.build(nmr) }
    end

    it "keeps alternate locations and disordered residues" do
      d = BS::PDBFile.read(StructureSpec.fixture("disorder.pdb"))
      a = BS::Assembly.new("1", [BS::Assembly::Generator.new(d.chains.map(&.id), [BS::Assembly::Operator.new("1", BS::Mat3.identity, BS::Vec3.new(1, 2, 3))],
        BS::Assembly::ChainKind::Auth)])
      d.size.should eq 2 # the fixture has two models; only the first is built
      out = a.build(d)
      out.size.should eq 1
      out.atoms(true).size.should eq d[0].atoms(true).size
      out.atoms(true).count(&.altloc.!=(' ')).should eq d[0].atoms(true).count(&.altloc.!=(' '))
      out.atoms(true).count(&.altloc.!=(' ')).should be > 0
      out.atoms.first.coord.close?(d.atoms.first.coord + BS::Vec3.new(1, 2, 3)).should be_true
      out[0]["A"].residues.map(&.class).should eq d[0]["A"].residues.map(&.class) # disordered residues stay disordered
    end
  end
end
