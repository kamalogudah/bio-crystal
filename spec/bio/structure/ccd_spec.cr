require "../../support/structure"

alias CCD = Bio::Structure::CCD

private def chem(name : String) : String
  File.read(fixture_path("structure", "chemistry", name))
end

private def block(extra_atoms = "", bonds = "A1 A2 SING N", id = "TST") : String
  <<-CIF
  data_#{id}
  _chem_comp.id #{id}
  _chem_comp.name "test"
  _chem_comp.type NON-POLYMER
  _chem_comp.formula "C2"
  _chem_comp.formula_weight 24.022
  loop_
  _chem_comp_atom.comp_id
  _chem_comp_atom.atom_id
  _chem_comp_atom.type_symbol
  _chem_comp_atom.charge
  _chem_comp_atom.pdbx_aromatic_flag
  _chem_comp_atom.pdbx_leaving_atom_flag
  _chem_comp_atom.model_Cartn_x
  _chem_comp_atom.model_Cartn_y
  _chem_comp_atom.model_Cartn_z
  #{id} A1 C 0 N N 0.000 0.000 0.000
  #{id} A2 C 0 N N 1.500 0.000 0.000
  #{extra_atoms}
  loop_
  _chem_comp_bond.comp_id
  _chem_comp_bond.atom_id_1
  _chem_comp_bond.atom_id_2
  _chem_comp_bond.value_order
  _chem_comp_bond.pdbx_aromatic_flag
  #{id} #{bonds}
  CIF
end

describe CCD do
  describe "ATP (RCSB ligand file)" do
    atp = CCD.parse(chem("ATP.cif")).first

    it "reads the component record" do
      atp.id.should eq "ATP"
      atp.name.should eq "ADENOSINE-5'-TRIPHOSPHATE"
      atp.type.should eq "NON-POLYMER"
      atp.formula.should eq "C10 H16 N5 O13 P3"
      atp.formula_weight.should eq 507.181
      atp.formal_charge.should eq 0
      atp.parent.should be_nil
      atp.three_letter_code.should eq "ATP"
      atp.polymer_linking?.should be_false
      atp.water?.should be_false
    end

    it "reads every atom and bond of the file" do
      atp.atoms.size.should eq 47 # `grep -c '^ATP ' ` of the atom loop
      atp.bonds.size.should eq 49
      atp.atom("PG").element.should eq "P"
      atp.atom("O5'").element.should eq "O"
      atp.atom("PG").model.not_nil!.x.should eq 46.107
      atp.atom("PG").ideal.not_nil!.z.should eq -6.85
      atp.atom?("XX").should be_nil
      expect_raises(KeyError) { atp.atom("XX") }
    end

    it "agrees with the dictionary's own formula and mass" do
      atp.computed_formula.should eq atp.formula
      mass = atp.atoms.sum { |a| BS::Atom::ELEMENT_MASS[a.element] }
      mass.should be_close(atp.formula_weight.not_nil!, 0.05)
    end

    it "reads bond orders and neighbours" do
      atp.bond_order("PG", "O1G").should eq CCD::Order::Double
      atp.bond_order("O1G", "PG").should eq CCD::Order::Double # either order
      atp.bond_order("PG", "O3B").should eq CCD::Order::Single
      atp.bond_order("PG", "PA").should be_nil
      atp.bond_order("PG", "O1G").not_nil!.to_i.should eq 2
      atp.neighbors("PG").should eq ["O1G", "O2G", "O3G", "O3B"]
      atp.bonds.count { |b| b.order.double? }.should eq 7 # as counted in the bond loop of the file: three P=O and four in the adenine rings
      atp.bonds.any?(&.aromatic).should be_true
    end

    it "reads descriptors" do
      atp.smiles.should eq "O=P(O)(O)OP(=O)(O)OP(=O)(O)OCC3OC(n2cnc1c(ncnc12)N)C(O)C3O"
      atp.inchi_key.should eq "ZKHQWZAMYRWXGA-KQYNXXCUSA-N"
      atp.inchi.not_nil!.should start_with "InChI=1S/C10H16N5O13P3/"
      atp.descriptor("SMILES", "CACTVS").not_nil!.should contain "[CH]"
      atp.descriptor("SMILES_CANONICAL", "OpenEye").not_nil!.should contain "[C@H]"
      atp.descriptor("nothing").should be_nil
    end
  end

  describe "the 20 amino acids and water" do
    comps = CCD.parse(chem("amino-acids-and-water.cif"))

    it "reads 21 blocks" do
      comps.map(&.id).should eq %w[ALA ARG ASN ASP CYS GLN GLU GLY HIS HOH ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL]
    end

    it "has atom lists that reproduce each declared formula and mass" do
      comps.each do |c|
        c.computed_formula.should eq(c.formula), "formula of #{c.id}"
        mass = c.atoms.sum { |a| BS::Atom::ELEMENT_MASS[a.element] }
        mass.should be_close(c.formula_weight.not_nil!, 0.05)
      end
    end

    it "classifies the polymer-linking components" do
      water, amino = comps.partition { |c| c.id == "HOH" }
      water.first.water?.should be_true
      water.first.peptide?.should be_false
      amino.size.should eq 20
      amino.all?(&.peptide?).should be_true
      amino.all?(&.polymer_linking?).should be_true
      amino.none?(&.nucleotide?).should be_true
    end

    it "gives the standard heavy-atom bond counts (atoms - 1 + rings) of the side chains" do
      by_id = comps.to_h { |c| {c.id, c} }
      heavy_bonds = ->(c : CCD::Component) { c.bonds.count { |b| c.atom(b.atom_1).element != "H" && c.atom(b.atom_2).element != "H" } }
      heavy_atoms = ->(c : CCD::Component) { c.atoms.count { |a| a.element != "H" } }
      # a tree has atoms - 1 bonds; every ring adds one. OXT is included (free amino acid).
      {"ALA" => 0, "GLY" => 0, "PRO" => 1, "PHE" => 1, "TYR" => 1, "TRP" => 2, "HIS" => 1, "ARG" => 0, "CYS" => 0}.each do |id, rings|
        heavy_bonds.call(by_id[id]).should eq(heavy_atoms.call(by_id[id]) - 1 + rings), id
      end
    end
  end

  describe "malformed files" do
    it "accepts a minimal component" do
      c = CCD.parse(block).first
      c.atoms.size.should eq 2
      c.bonds.first.order.should eq CCD::Order::Single
      c.atom("A2").model.should eq BS::Vec3.new(1.5, 0.0, 0.0)
      c.atom("A2").ideal.should be_nil
    end

    it "returns nothing for empty text" do
      CCD.parse("").should be_empty
      CCD.parse_one("").should be_nil
    end

    it "rejects a block without an ID" do
      expect_raises(Bio::ParseError, /no _chem_comp.id/) { CCD.parse("data_X\n_chem_comp.name test\n") }
    end

    it "rejects a bond to an undefined atom" do
      expect_raises(Bio::ParseError, /does not define/) { CCD.parse(block(bonds: "A1 A9 SING N")) }
    end

    it "rejects an unknown bond order" do
      expect_raises(Bio::ParseError, /order/) { CCD.parse(block(bonds: "A1 A2 DOUBLE N")) }
    end

    it "rejects duplicate atoms" do
      expect_raises(Bio::ParseError, /duplicate atom A1/) { CCD.parse(block(extra_atoms: "TST A1 C 0 N N 2.0 0.0 0.0")) }
    end

    it "rejects a coordinate that is not a number" do
      expect_raises(Bio::ParseError, /coordinate/) { CCD.parse(block(extra_atoms: "TST A3 C 0 N N 2.0 abc 0.0")) }
    end

    it "rejects a charge or weight that is not a number" do
      expect_raises(Bio::ParseError, /charge/) { CCD.parse(block(extra_atoms: "TST A3 C x N N 2.0 0.0 0.0")) }
      expect_raises(Bio::ParseError, /weight/) { CCD.parse(block.sub("24.022", "heavy")) }
    end

    it "reports tokenizer errors with the format name of the CIF layer" do
      expect_raises(Bio::ParseError) { CCD.parse("data_X\nloop_\n_a.b\n_a.c\n1\n") }
    end

    it "reads from an IO and from a file" do
      CCD.parse(IO::Memory.new(chem("ATP.cif"))).first.id.should eq "ATP"
      CCD.parse_file(fixture_path("structure", "chemistry", "ATP.cif")).first.id.should eq "ATP"
    end
  end
end
