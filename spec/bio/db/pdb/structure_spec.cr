require "./pdb_spec_helper"

# BioRuby's test_pdb.rb cases for Bio::PDB, the hierarchy (TestResidue,
# TestHeterogen, TestChain, TestModel, the finder tests), and TestUtils,
# restated on wwPDB entries 1CRN, 1UBQ, and 2MAG (imported byte for byte;
# see LICENSES/provenance.md) and on original lines. Expected geometry is
# the output of BioRuby 2.0.6 on the same files.

private C = Bio::PDB::Coordinate

private THR1 = [
  atom_line(1, "N", "THR", "A", 1, 17.047, 14.099, 3.625, "N"),
  atom_line(2, "CA", "THR", "A", 1, 16.967, 12.784, 4.338, "C"),
  atom_line(3, "C", "THR", "A", 1, 15.685, 12.755, 5.133, "C"),
  atom_line(4, "O", "THR", "A", 1, 15.268, 13.825, 5.594, "O"),
]

private def thr1_atoms : Array(Bio::PDB::Record::ATOM)
  THR1.map { |line| Bio::PDB::Record::ATOM.from_line(line) }
end

describe Bio::PDB do
  describe "1CRN (crambin)" do
    crambin = pdb_fixture("1CRN.pdb")

    it "reads the header fields (test_accession, test_classification, test_definition, ...)" do
      {crambin.entry_id, crambin.accession, crambin.classification}.should eq({"1CRN", "1CRN", "PLANT PROTEIN"})
      crambin.definition.should eq("WATER STRUCTURE OF A HYDROPHOBIC PROTEIN AT ATOMIC RESOLUTION. " \
                                   "PENTAGON RINGS OF WATER MOLECULES IN CRYSTALS OF CRAMBIN")
      crambin.version.should eq(9)
      crambin.keywords.should eq(["PLANT SEED PROTEIN", "PLANT PROTEIN"])
      crambin.authors.should eq(["W.A.HENDRICKSON", "M.M.TEETER"])
      crambin.inspect.should eq(%(#<Bio::PDB entry_id="1CRN">))
      crambin.format_name.should eq("PDB")
    end

    it "reads the SEQRES sequence of each chain (test_seqres)" do
      crambin.seqres.should eq({"A" => Bio::Sequence::AA.new("TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN")})
      crambin.seqres("A").should eq(crambin.seqres["A"])
      crambin.seqres("B").should be_nil
    end

    it "reads helices, sheets, and disulfide bonds (test_helix, test_sheet, test_ssbond, test_turn)" do
      crambin.helix.map { |h| {h.helix_id, h.init_seq_num, h.end_seq_num, h.helix_class, h.comment, h.length} }
        .should eq([{"H1", 7, 19, 1, "3/10 CONFORMATION RES 17,19", 13}, {"H2", 23, 30, 1, "DISTORTED 3/10 AT RES 30", 8}])
      crambin.helix("H2").not_nil!.init_res_name.should eq("GLU")
      crambin.helix("1").should be_nil
      crambin.sheet.map(&.map { |s| {s.strand, s.sheet_id, s.init_seq_num, s.sense} })
        .should eq([[{1, "S1", 1, 0}, {2, "S1", 32, -1}]])
      crambin.sheet("S1").size.should eq(1)
      crambin.sheet("S2").should be_empty
      crambin.ssbond.map { |b| {b.ser_num, b.chain_id1, b.seq_num1, b.seq_num2, b.sym1, b.sym2} }
        .should eq([{1, "A", 3, 40, "1555", "1555"}, {2, "A", 4, 32, "1555", "1555"}, {3, "A", 16, 26, "1555", "1555"}])
      crambin.turn.should be_empty
      crambin.turn("1").should be_nil
    end

    it "reads database references (test_dbref)" do
      dbref = crambin.dbref.first
      {dbref.id_code, dbref.chain_id, dbref.seq_begin, dbref.seq_end, dbref.database, dbref.db_accession,
       dbref.db_id_code, dbref.dbseq_begin, dbref.dbseq_end}.should eq({"1CRN", "A", 1, 46, "UNP", "P01542", "CRAM_CRAAB", 1, 46})
      crambin.dbref("A").should eq([dbref])
      crambin.dbref("B").should be_empty
    end

    it "groups remarks by number (test_remark)" do
      crambin.remark.keys.first(4).should eq([1, 2, 3, 4])
      resolution = crambin.remark(2).first.as(Bio::PDB::Record::Remark2::ANGSTROMS)
      {resolution.remark_num, resolution.sub_record, resolution.resolution}.should eq({2, "RESOLUTION.", 1.5})
      crambin.remark_text(3).first(3).should eq(["REFINEMENT.", "  PROGRAM     : PROLSQ", "  AUTHORS     : KONNERT,HENDRICKSON"])
      crambin.remark(999).should be_empty
    end

    it "reads the primary citation (test_jrnl)" do
      crambin.jrnl.keys.should eq(["AUTH", "TITL", "REF", "REFN", "PMID", "DOI"])
      crambin.jrnl("TITL").size.should eq(1)
      crambin.jrnl("TITL").first.lines.size.should eq(3)
      crambin.jrnl("EDIT").should be_empty
      crambin.reference.should eq(Bio::Reference.new(authors: ["M.M.TEETER"],
        title: "WATER STRUCTURE OF A HYDROPHOBIC PROTEIN AT ATOMIC RESOLUTION: PENTAGON RINGS OF WATER " \
               "MOLECULES IN CRYSTALS OF CRAMBIN.",
        journal: "PROC.NATL.ACAD.SCI.USA", volume: "81", pages: "6014", year: 1984, pubmed: "16593516",
        doi: "10.1073/PNAS.81.19.6014"))
    end

    it "lists every record in order and by name (test_record)" do
      crambin.data.first.should be_a(Bio::PDB::Record::HEADER)
      crambin.data.last.should be_a(Bio::PDB::Record::End)
      crambin.record("CONECT").map(&.as(Bio::PDB::Record::CONECT).serial).to_a
        .should eq([[20, 282], [26, 229], [116, 188], [188, 116], [229, 26], [282, 20]])
      crambin.record("TITLE").size.should eq(1)
      crambin.record("NOPE").should be_empty
      crambin.record.keys.first(3).should eq(["HEADER", "TITLE", "COMPND"])
      crambin.record["ATOM"].size.should eq(327)
    end

    it "builds one model of one chain (test_each, test_bracket)" do
      crambin.models.size.should eq(1)
      model = crambin.models.first
      model.serial.should be_nil
      crambin[nil].should be(model)
      expect_raises(KeyError, "No model 1") { crambin[1] }
      model.chains.map(&.id).to_a.should eq(["A"])
      chain = model["A"]
      {chain.residues.size, model.residues.size, model.atoms.size, crambin.atoms.size}.should eq({46, 46, 327, 327})
      chain["16"].res_name.should eq("CYS")
      chain.aaseq.should eq(crambin.seqres("A"))
      chain.heterogens.should be_empty
      model.solvents.should be_empty
    end

    it "links each level to its parent" do
      model = crambin.models.first
      atom = model.atoms.first
      atom.residue.not_nil!.chain.not_nil!.model.not_nil!.structure.should be(crambin)
      model.structure.should be(crambin)
    end

    it "attaches the TER record to the atom before it" do
      last = crambin.atoms.last
      {last.serial, last.ter.try(&.serial), last.ter.try(&.res_name)}.should eq({327, 328, "ASN"})
      crambin.atoms.first.ter.should be_nil
    end

    it "computes geometry as BioRuby does (test_geometricCentre, test_centreOfGravity, test_distance, test_dihedral_angle)" do
      model = crambin.models.first
      centre = model.geometric_centre
      {centre.x, centre.y, centre.z}.each_with_index { |v, i| v.should be_close([9.268829, 9.787284, 6.967089][i], 1e-6) }
      gravity = model.centre_of_gravity
      gravity.to_a.zip([9.300310, 9.774834, 6.977825]) { |v, e| v.should be_close(e, 1e-6) }
      ca = model.find_atom(&.name.==("CA"))
      ca.size.should eq(46)
      Bio::PDB::Utils.distance(ca[0], ca[1]).should be_close(3.793881, 1e-6)
      Bio::PDB::Utils.dihedral_angle(ca[0], ca[1], ca[2], ca[3]).should be_close(-3.009165043, 1e-9)
    end

    it "writes the coordinates back (test_to_s)" do
      text = crambin.to_s
      text.lines(chomp: false).first.should eq("ATOM      1  N   THR A   1      17.047  14.099   3.625  1.00 13.79           N  \n")
      text.ends_with?("TER\nEND\n").should be_true
      crambin.atoms.each { |atom| atom.to_s.should eq(atom.lines[0].ljust(80) + "\n") }
    end
  end

  describe "1UBQ (ubiquitin, with waters)" do
    ubiquitin = pdb_fixture("1UBQ.pdb")
    model = ubiquitin.models.first

    it "keeps waters as heterogens and solvents" do
      {model.residues.size, model.atoms.size, model.heterogens.size, model.hetatms.size}.should eq({76, 602, 58, 58})
      model.solvents.size.should eq(58)
      model.solvents.first.should be_a(Bio::PDB::Heterogen)
      chain = model["A"]
      water = chain.get_heterogen_by_id("77").not_nil!
      {water.res_name, water.hetatm?, water.heterogen_id, water.hetatms.size}.should eq({"HOH", true, "77", 1})
      chain.get_residue_by_id("77").should be_nil
      chain["76"].res_name.should eq("GLY")
      ubiquitin.find_hetatm { |atom| atom.occupancy == 0.5 }.map(&.serial).should contain(661)
    end

    it "attaches TER to the last residue atom, not to a water" do
      model.atoms.last.ter.try(&.serial).should eq(603)
      model.hetatms.none?(&.ter).should be_true
    end

    it "groups a five-stranded sheet" do
      ubiquitin.sheet.map(&.size).should eq([5])
      ubiquitin.sheet("BET").first.map(&.sense).should eq([0, -1, 1, -1, -1])
      ubiquitin.helix.map(&.helix_class).should eq([1, 5])
      ubiquitin.helix.map(&.comment).should eq([nil, nil])
    end

    it "computes geometry as BioRuby does" do
      model.geometric_centre.to_a.zip([30.305686, 28.818968, 15.380218]) { |v, e| v.should be_close(e, 1e-6) }
      model.centre_of_gravity.to_a.zip([30.317414, 28.774719, 15.353039]) { |v, e| v.should be_close(e, 1e-6) }
      ca = model.find_atom(&.name.==("CA"))
      Bio::PDB::Utils.dihedral_angle(ca[0], ca[1], ca[2], ca[3]).should be_close(3.090033065, 1e-9)
    end
  end

  describe "2MAG (ten NMR models)" do
    magainin = pdb_fixture("2MAG.pdb")

    it "starts a model at each MODEL record (test_each_model)" do
      magainin.models.map(&.serial).to_a.should eq((1..10).to_a)
      magainin.map(&.serial).should eq((1..10).to_a)
      serials = [] of Int32?
      magainin.each_model { |model| serials << model.serial }
      serials.should eq((1..10).to_a)
      magainin[3].serial.should eq(3)
      magainin.find_model { |model| model.serial.not_nil!.even? }.map(&.serial).should eq([2, 4, 6, 8, 10])
    end

    it "gives every model its own chains, residues, and heterogens" do
      magainin.models.each do |model|
        {model.chains.size, model.residues.size, model.atoms.size, model.hetatms.size}.should eq({1, 23, 356, 3})
        model["A"].model.should be(model)
        model.heterogens.map(&.id).should eq(["24"])
      end
      {magainin.chains.size, magainin.residues.size, magainin.atoms.size, magainin.hetatms.size, magainin.heterogens.size}
        .should eq({10, 230, 3560, 30, 10})
      magainin.models[0].atoms.first.xyz.should_not eq(magainin.models[1].atoms.first.xyz)
      magainin.find_chain(&.id.==("A")).size.should eq(10)
      magainin.find_residue(&.res_name.==("GLY")).size.should eq(40)
      magainin.find_heterogen(&.res_name.==("NH2")).size.should eq(10)
      magainin.each_heterogen { |heterogen| heterogen.chain.not_nil!.model.not_nil!.structure.should be(magainin) }
    end

    it "computes geometry over the first model as BioRuby does" do
      first = magainin.models.first
      first.geometric_centre.to_a.zip([-0.808053, -0.144365, 0.085767]) { |v, e| v.should be_close(e, 1e-6) }
      first.centre_of_gravity.to_a.zip([-0.081610, 0.128005, 0.360645]) { |v, e| v.should be_close(e, 1e-6) }
      ca = first.find_atom(&.name.==("CA"))
      Bio::PDB::Utils.distance(ca[0], ca[1]).should be_close(3.764860, 1e-6)
      Bio::PDB::Utils.dihedral_angle(ca[0], ca[1], ca[2], ca[3]).should be_close(0.912965691, 1e-9)
    end

    it "reads the records around the models" do
      magainin.record("ENDMDL").size.should eq(10)
      magainin.record("NUMMDL").first.as(Bio::PDB::Record::Default).text.should eq("10")
      link = magainin.record("LINK").first.as(Bio::PDB::Record::LINK)
      {link.name1, link.res_name1, link.res_seq1, link.name2, link.res_name2, link.res_seq2, link.sym1}
        .should eq({"C", "SER", 23, "N", "NH2", 24, "1555"})
      magainin.seqres("A").should eq(Bio::Sequence::AA.new("GIGKFLHSAKKFGKAFVGEIMNSX"))
      magainin.models.first["A"].aaseq.to_s.should eq("GIGKFLHSAKKFGKAFVGEIMNS")
      magainin.reference.not_nil!.title.not_nil!.should start_with("TWO-DIMENSIONAL 1H NMR EXPERIMENTS SHOW THAT THE 23-RESIDUE MAGAININ ")
    end

    it "writes each model between MODEL and ENDMDL" do
      text = magainin.to_s
      text.lines(chomp: false).count("ENDMDL\n").should eq(10)
      text.lines(chomp: false).first.should eq("MODEL     1\n")
      text.should contain("TER\nHETATM  357  N   NH2 A  24")
    end
  end

  describe "model boundaries" do
    one = atom_line(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C")
    two = atom_line(2, "CA", "GLY", "A", 2, 1.0, 0.0, 0.0, "C")

    it "gives a file without coordinates one empty model (test_each)" do
      {"", " ", "HEADER    TEST\n"}.each do |text|
        structure = Bio::PDB.new(text)
        structure.models.size.should eq(1)
        structure.models.first.serial.should be_nil
        structure.models.first.chains.should be_empty
      end
    end

    it "keeps coordinates before the first MODEL as a model without a serial" do
      structure = Bio::PDB.new([one, "MODEL        1", two, "ENDMDL"].join('\n'))
      structure.models.map(&.serial).to_a.should eq([nil, 1])
      structure.models.map(&.atoms.size).to_a.should eq([1, 1])
    end

    it "keeps an empty model and adds coordinates after ENDMDL to the model it ended" do
      structure = Bio::PDB.new(["MODEL        1", "ENDMDL", "MODEL        2", one, "ENDMDL", two, "END"].join('\n'))
      structure.models.map(&.serial).to_a.should eq([1, 2])
      structure.models.map(&.atoms.size).to_a.should eq([0, 2])
    end

    it "adds no empty model after the last ENDMDL" do
      Bio::PDB.new(["MODEL        1", one, "ENDMDL"].join('\n')).models.size.should eq(1)
    end

    it "reads CRLF and CR line ends and skips empty lines" do
      {"\r\n", "\r", "\n\n"}.each do |eol|
        structure = Bio::PDB.new(["HEADER    TEST", one, two].join(eol))
        structure.atoms.map(&.serial).should eq([1, 2])
        structure.entry_id.should be_nil
      end
      Bio::PDB.new([one, "", two].join('\n')).atoms.last.line_number.should eq(3)
    end
  end

  describe "grouping atoms" do
    it "groups by chain, then by residue ID, in order of first appearance" do
      lines = [
        atom_line(1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"),
        atom_line(2, "N", "GLY", "B", 1, 0.0, 0.0, 1.0, "N"),
        atom_line(3, "CA", "ALA", "A", 1, 0.0, 1.0, 0.0, "C"),
        atom_line(4, "N", "SER", "A", 52, 1.0, 0.0, 0.0, "N"),
        atom_line(5, "N", "SER", "A", 52, 1.0, 1.0, 0.0, "N", i_code: "A"),
        atom_line(6, "N", "XYZ", " ", 3, 2.0, 0.0, 0.0, "N"),
      ]
      model = Bio::PDB.new(lines.join('\n')).models.first
      model.chains.map(&.id).to_a.should eq(["A", "B", nil])
      chain = model["A"]
      chain.residues.map(&.id).to_a.should eq(["1", "52", "52A"])
      chain["1"].atoms.map(&.serial).to_a.should eq([1, 3])
      chain["52A"].i_code.should eq("A")
      model[nil].aaseq.to_s.should eq("X")
      model[" "].should be(model[nil])
      model["Z"]?.should be_nil
      expect_raises(KeyError, %(No chain "Z" in model nil)) { model["Z"] }
    end

    it "keeps heterogens apart from residues with the same ID" do
      lines = [atom_line(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C"),
               atom_line(2, "O", "HOH", "A", 1, 1.0, 0.0, 0.0, "O", record: "HETATM"),
               atom_line(3, "ZN", "ZN", "A", 2, 2.0, 0.0, 0.0, "ZN", record: "HETATM")]
      chain = Bio::PDB.new(lines.join('\n')).models.first["A"]
      chain["1"].res_name.should eq("ALA")
      chain.get_heterogen_by_id("1").not_nil!.res_name.should eq("HOH")
      chain.heterogens.map(&.res_name).to_a.should eq(["HOH", "ZN"])
      chain.hetatms.map(&.hetatm?).should eq([true, true])
      chain.model.not_nil!.solvents.map(&.id).should eq(["1"])
    end

    it "attaches SIGATM, ANISOU, SIGUIJ, and TER to the atom before them" do
      lines = [
        atom_line(1, "N", "ALA", "A", 7, 23.484, -35.866, 44.510, "N"),
        pdb_line("ANISOU", {7 => "    1", 14 => "N", 18 => "ALA", 22 => "A", 23 => "   7", 29 => "   2406   1892   1614    198    519   -328"}),
        pdb_line("SIGUIJ", {7 => "    1", 14 => "N", 18 => "ALA", 22 => "A", 23 => "   7", 29 => "     10     10     10     10     10     10"}),
        pdb_line("SIGATM", {7 => "    1", 14 => "N", 18 => "ALA", 22 => "A", 23 => "   7", 31 => "   0.040   0.030   0.030  0.00  0.00"}),
        atom_line(2, "CA", "ALA", "A", 7, 23.849, -34.509, 44.904, "C"),
        pdb_line("SIGUIJ", {7 => "    2", 29 => "     10"}),
        pdb_line("TER", {7 => "    3", 18 => "ALA", 22 => "A", 23 => "   7"}),
      ]
      structure = Bio::PDB.new(lines.join('\n'))
      first, second = structure.atoms
      first.anisou.not_nil!.u11.should eq(2406)
      first.anisou.not_nil!.u23.should eq(-328)
      first.siguij.not_nil!.sigma_u11.should eq(10)
      first.sigatm.not_nil!.sig_x.should eq(0.04)
      first.ter.should be_nil
      {second.anisou, second.siguij, second.sigatm}.should eq({nil, nil, nil})
      second.ter.not_nil!.serial.should eq(3)
      structure.data.map(&.record_name).to_a.should eq(["ATOM", "ANISOU", "SIGUIJ", "SIGATM", "ATOM", "SIGUIJ", "TER"])
    end

    it "reads hybrid-36 serial and residue numbers and writes them back" do
      line = atom_line(1, "CA", "ALA", "A", 1, 1.0, 2.0, 3.0, "C").sub("    1  CA ", "A0000  CA ").sub("ALA A   1", "ALA AA000")
      atom = Bio::PDB::Record::ATOM.from_line(line)
      {atom.serial, atom.res_seq}.should eq({100_000, 10_000})
      atom.to_s.should eq(line.ljust(80) + "\n")
      Bio::PDB::Hybrid36.decode?("a0000", 5).should eq(100_000 + 26 * 36**4)
      Bio::PDB::Hybrid36.decode?("99999", 5).should eq(99_999)
      Bio::PDB::Hybrid36.decode?("A00 0", 5).should be_nil
      Bio::PDB::Hybrid36.encode(100_000 + 26 * 36**4 + 35, 5).should eq("a000z")
      expect_raises(ArgumentError) { Bio::PDB::Hybrid36.encode(100_000 + 52 * 36**4, 5) }
    end
  end

  describe "SEQRES sequences (test_seqres)" do
    it "reads RNA, DNA, and unknown residues" do
      rna = pdb_line("SEQRES", {8 => "  1", 12 => "X", 14 => "  39", 20 => "  U   C   C   C   C   C   G   U   G   C   C   C   A"})
      Bio::PDB.new(rna).seqres.should eq({"X" => Bio::Sequence::NA.new("ucccccgugccca")})
      dna = pdb_line("SEQRES", {8 => "  1", 12 => "B", 14 => "  4", 20 => " DA  DC  DG  DT"})
      Bio::PDB.new(dna).seqres("B").should eq(Bio::Sequence::NA.new("acgt"))
      odd = pdb_line("SEQRES", {8 => "  1", 12 => "C", 14 => "   3", 20 => "  N PSU   A"})
      Bio::PDB.new(odd).seqres("C").should eq(Bio::Sequence::NA.new("nna"))
      protein = pdb_line("SEQRES", {8 => "  1", 12 => "A", 14 => "   3", 20 => "MSE ALA UNK"})
      Bio::PDB.new(protein).seqres("A").should eq(Bio::Sequence::AA.new("XAX"))
    end

    it "joins the lines of a chain and starts a new record for each chain" do
      lines = [pdb_line("SEQRES", {8 => "  1", 12 => "A", 14 => "  14", 20 => (["GLY"] * 13).join(' ')}),
               pdb_line("SEQRES", {8 => "  2", 12 => "A", 14 => "  14", 20 => "ALA"}),
               pdb_line("SEQRES", {8 => "  1", 12 => "B", 14 => "   1", 20 => "TRP"})]
      structure = Bio::PDB.new(lines.join('\n'))
      structure.record("SEQRES").size.should eq(2)
      structure.seqres.should eq({"A" => Bio::Sequence::AA.new("GGGGGGGGGGGGGA"), "B" => Bio::Sequence::AA.new("W")})
    end
  end

  describe "remarks (test_remark)" do
    text = ["REMARK   1 REFERENCE 1", "REMARK   1  AUTH   C.H.CHEN,G.R.BUDAS,E.N.CHURCHILL,M.H.DISATNIK",
            "REMARK   2 ", "REMARK   3", "REMARK 350 BIOMOLECULE: 1", "REMARK 350   CHAINS: A"].join('\n')
    structure = Bio::PDB.new(text)

    it "drops only a blank first line" do
      remark1 = structure.remark(1)
      remark1.first.as(Bio::PDB::Record::Remark1::EFER).ref_num.should eq(1)
      auth = remark1[1].as(Bio::PDB::Record::Remark1::AUTH)
      {auth.remark_num, auth.sub_record, auth.author_list}.should eq({1, "AUTH", ["C.H.CHEN", "G.R.BUDAS", "E.N.CHURCHILL", "M.H.DISATNIK"]})
      structure.remark(2).should be_empty
      structure.remark(3).should be_empty
      structure.remark_text(350).should eq(["BIOMOLECULE: 1", "  CHAINS: A"])
      structure.remark.keys.should eq([1, 2, 3, 350])
    end
  end

  describe "sheets (test_sheet)" do
    it "groups consecutive strands of each sheet" do
      lines = [
        pdb_line("SHEET", {8 => "  2", 12 => "BS8", 15 => " 3", 18 => "LYS", 23 => " 639", 29 => "LYS", 34 => " 648", 39 => "-1",
                           42 => "  N ", 46 => "PHE", 51 => " 643", 57 => "  O ", 61 => "HIS", 66 => " 662"}),
        pdb_line("SHEET", {8 => "  3", 12 => "BS8", 15 => " 3", 18 => "ASN", 23 => " 596", 29 => "VAL", 34 => " 600", 39 => "-1"}),
        pdb_line("SHEET", {8 => "  1", 12 => "  A", 15 => " 2", 18 => "ILE", 22 => "A", 23 => "  22", 29 => "ILE", 33 => "A", 34 => "  24"}),
      ]
      structure = Bio::PDB.new(lines.join('\n'))
      structure.sheet.map(&.map(&.strand)).should eq([[2, 3], [1]])
      strand = structure.sheet("BS8").first.first
      {strand.sheet_id, strand.num_strands, strand.init_res_name, strand.init_chain_id, strand.init_seq_num, strand.init_i_code,
       strand.end_seq_num, strand.sense, strand.cur_atom, strand.cur_res_name, strand.cur_res_seq, strand.prev_atom,
       strand.prev_res_name, strand.prev_res_seq, strand.prev_i_code}
        .should eq({"BS8", 3, "LYS", nil, 639, nil, 648, -1, "N", "PHE", 643, "O", "HIS", 662, nil})
      structure.sheet("A").first.first.init_chain_id.should eq("A")
    end
  end

  describe "errors" do
    it "raises on a malformed coordinate, with the line and entry ID" do
      bad = atom_line(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C").sub("   0.000   0.000   0.000", "   x.000   0.000   0.000")
      error = expect_raises(Bio::ParseError, /Expected a number in columns 31-38, found "x.000"/) do
        Bio::PDB.new("HEADER    TEST                                    01-JAN-00   1ABC\n#{bad}")
      end
      {error.format, error.line_number, error.entry_id}.should eq({"PDB", 2_i64, "1ABC"})
    end

    it "raises on a missing coordinate, serial, or residue number" do
      line = atom_line(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C")
      expect_raises(Bio::ParseError, /Missing coordinate in columns 47-54/) { Bio::PDB.new(line[0, 46]) }
      expect_raises(Bio::ParseError, /columns 7-11, found ""/) { Bio::PDB.new(line.sub("    1  CA", "       CA")) }
      expect_raises(Bio::ParseError, /columns 23-26, found "1x"/) { Bio::PDB.new(line.sub("A   1", "A  1x")) }
    end

    it "raises on a malformed number in another record" do
      error = expect_raises(Bio::ParseError, /columns 22-25, found "x"/) do
        Bio::PDB.new(pdb_line("HELIX", {8 => "  1", 12 => " H1", 16 => "ILE", 20 => "A", 22 => "   x"}))
      end
      {error.line_number, error.entry_id}.should eq({1_i64, nil})
    end
  end
end

describe "Bio::PDB hierarchy" do
  describe Bio::PDB::Residue do
    it "takes its atoms and becomes their residue (TestResidue)" do
      atoms = thr1_atoms
      residue = Bio::PDB::Residue.new("THR", 1, nil, atoms)
      {residue.res_name, residue.res_seq, residue.i_code, residue.id, residue.residue_id}.should eq({"THR", 1, nil, "1", "1"})
      residue.atoms.to_a.should eq(atoms)
      residue.map(&.name).should eq(["N", "CA", "C", "O"])
      names = [] of String
      residue.each_atom { |atom| names << atom.name }
      names.should eq(["N", "CA", "C", "O"])
      atoms.all?(&.residue.same?(residue)).should be_true
      residue["CA"].serial.should eq(2)
      residue["CB"]?.should be_nil
      expect_raises(KeyError, %(No atom "CB" in residue 1)) { residue["CB"] }
      residue.hetatm?.should be_false
      residue.find_atom(&.element.==("C")).map(&.name).should eq(["CA", "C"])
      Bio::PDB::Residue.residue_id(atoms.first).should eq("1")
      Bio::PDB::Residue.get_residue_id_from_atom(atoms.first).should eq("1")
    end

    it "writes and inspects itself (test_to_s, test_inspect)" do
      residue = Bio::PDB::Residue.new("THR", 1, "", thr1_atoms)
      residue.to_s.should eq(THR1.join { |line| line.ljust(80) + "\n" })
      residue.inspect.should eq(%(#<Bio::PDB::Residue res_name="THR" id="1" chain.id=nil res_seq=1 i_code=nil atoms.size=4>))
    end

    it "sorts by number, then insertion code, and is equal only to itself (test_sort)" do
      residues = [Bio::PDB::Residue.new("ALA", 7, "A"), Bio::PDB::Residue.new("ALA", 6, "B"), Bio::PDB::Residue.new("ALA", 7, "C"),
                  Bio::PDB::Residue.new("ALA", 7)]
      residues.sort.map(&.id).should eq(["6B", "7", "7A", "7C"])
      Bio::PDB::Residue.new("ALA", 7).should_not eq(Bio::PDB::Residue.new("ALA", 7))
      (Bio::PDB::Residue.new("ALA", 7) <=> Bio::PDB::Residue.new("GLY", 7)).should eq(0)
    end

    it "refuses an atom that belongs to another residue" do
      atoms = thr1_atoms
      Bio::PDB::Residue.new("THR", 1, nil, atoms)
      expect_raises(ArgumentError, "Atom 1 already belongs to residue 1") { Bio::PDB::Residue.new("THR", 2, nil, atoms[0, 1]) }
    end
  end

  describe Bio::PDB::Heterogen do
    it "is a residue of HETATM records (TestHeterogen)" do
      lines = [atom_line(30583, "O1", "EDO", "A", 701, -1.516, -26.859, 49.587, "O", record: "HETATM"),
               atom_line(30584, "C2", "EDO", "A", 701, -0.275, -28.124, 51.219, "C", record: "HETATM")]
      atoms = lines.map { |line| Bio::PDB::Record::HETATM.from_line(line) }
      atoms.first.should be_a(Bio::PDB::Record::HETATM)
      heterogen = Bio::PDB::Heterogen.new("EDO", 701, nil, atoms)
      {heterogen.hetatm?, heterogen.heterogen_id, heterogen.hetatms.size}.should eq({true, "701", 2})
      serials = [] of Int32
      heterogen.each_hetatm { |atom| serials << atom.serial }
      serials.should eq([30583, 30584])
      heterogen["C2"].hetatm?.should be_true
      heterogen.to_s.lines(chomp: false).first.should eq("HETATM30583  O1  EDO A 701      -1.516 -26.859  49.587  1.00 20.00           O  \n")
      heterogen.inspect.should start_with(%(#<Bio::PDB::Heterogen res_name="EDO" id="701"))
    end
  end

  describe Bio::PDB::Chain do
    it "looks residues and heterogens up by ID (TestChain)" do
      residues = [Bio::PDB::Residue.new("ALA", 7, "1"), Bio::PDB::Residue.new("ALA", 6, "2"), Bio::PDB::Residue.new("ALA", 7, "3")]
      ligand = Bio::PDB::Heterogen.new("EDO", 1, "2")
      chain = Bio::PDB::Chain.new("A", residues, [ligand])
      {chain.id, chain.chain_id}.should eq({"A", "A"})
      chain["71"].should be(residues[0])
      chain.get_residue_by_id("62").should be(residues[1])
      chain.get_heterogen_by_id("12").should be(ligand)
      chain["12"]?.should be_nil
      expect_raises(KeyError, %(No residue "99" in chain "A")) { chain["99"] }
      residues.all?(&.chain.same?(chain)).should be_true
      ligand.chain.should be(chain)
      chain.map(&.id).should eq(["71", "62", "73"])
      chain.to_a.sort.map(&.id).should eq(["62", "71", "73"])
      ids = [] of String
      chain.each_heterogen { |heterogen| ids << heterogen.id }
      ids.should eq(["12"])
      chain.find_residue(&.res_seq.==(7)).size.should eq(2)
      chain.find_heterogen(&.res_name.==("EDO")).should eq([ligand])
    end

    it "writes one letter per residue (test_aaseq, test_atom_seq)" do
      chain = Bio::PDB::Chain.new("A", [Bio::PDB::Residue.new("ALA", 7), Bio::PDB::Residue.new("TRP", 9),
                                        Bio::PDB::Residue.new("A", 10), Bio::PDB::Residue.new("XYZ", 11)])
      chain.aaseq.should eq(Bio::Sequence::AA.new("AWXX"))
      chain.atom_seq.should eq(chain.aaseq)
    end

    it "keeps the first of two residues with one ID" do
      first, second = Bio::PDB::Residue.new("ALA", 1), Bio::PDB::Residue.new("GLY", 1)
      chain = Bio::PDB::Chain.new("A", [first, second])
      chain["1"].should be(first)
      chain.residues.size.should eq(2)
    end

    it "writes, inspects, and sorts itself (test_to_s, test_inspect, test_comp)" do
      chain = Bio::PDB::Chain.new("A", [Bio::PDB::Residue.new("ALA", 7)], [Bio::PDB::Heterogen.new("EDO", 1)])
      chain.to_s.should eq("TER\n")
      chain.inspect.should eq(%(#<Bio::PDB::Chain id="A" model.serial=nil residues.size=1 heterogens.size=1 aaseq="A">))
      [Bio::PDB::Chain.new("B"), Bio::PDB::Chain.new(nil), Bio::PDB::Chain.new("A")].sort.map(&.id).should eq([nil, "A", "B"])
      Bio::PDB::Chain.new("A").should_not eq(Bio::PDB::Chain.new("A"))
    end

    it "refuses a residue that belongs to another chain" do
      residue = Bio::PDB::Residue.new("ALA", 1)
      Bio::PDB::Chain.new("A", [residue])
      expect_raises(ArgumentError, %(Residue 1 already belongs to chain "A")) { Bio::PDB::Chain.new("B", [residue]) }
    end
  end

  describe Bio::PDB::Model do
    it "looks chains up by ID (TestModel)" do
      chains = [Bio::PDB::Chain.new("1"), Bio::PDB::Chain.new("2"), Bio::PDB::Chain.new("3")]
      model = Bio::PDB::Model.new(1, chains)
      {model.serial, model.model_serial}.should eq({1, 1})
      model["1"].should be(chains[0])
      chains.all?(&.model.same?(model)).should be_true
      model.map(&.id).should eq(["1", "2", "3"])
      ids = [] of String?
      model.each_chain { |chain| ids << chain.id }
      ids.should eq(["1", "2", "3"])
      model.find_chain(&.id.==("2")).should eq([chains[1]])
      model.inspect.should eq("#<Bio::PDB::Model serial=1 chains.size=3>")
      model.to_s.should eq("MODEL     1\nTER\nTER\nTER\nENDMDL\n")
      Bio::PDB::Model.new.to_s.should eq("")
    end

    it "sorts by serial number (test_comp)" do
      models = [Bio::PDB::Model.new(2), Bio::PDB::Model.new(1), Bio::PDB::Model.new(nil), Bio::PDB::Model.new(3)]
      models.sort.map(&.serial).should eq([nil, 1, 2, 3])
      Bio::PDB::Model.new(1).should_not eq(Bio::PDB::Model.new(1))
    end

    it "builds a structure (test_addModel, test_each, test_each_model)" do
      models = [Bio::PDB::Model.new(1), Bio::PDB::Model.new(2), Bio::PDB::Model.new(3)]
      structure = Bio::PDB.new(models: models)
      structure.map(&.serial).should eq([1, 2, 3])
      structure[2].should be(models[1])
      models.all?(&.structure.same?(structure)).should be_true
      structure.entry_id.should be_nil
      structure.to_s.should eq("MODEL     1\nENDMDL\nMODEL     2\nENDMDL\nMODEL     3\nENDMDL\nEND\n")
      expect_raises(ArgumentError, "Model 1 already belongs to a structure") { Bio::PDB.new(models: models.first(1)) }
    end
  end

  describe "finders (TestModelFinder, TestChainFinder, TestResidueFinder, TestAtomFinder, TestHetatmFinder, TestHeterogenFinder)" do
    lines = [atom_line(1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"), atom_line(2, "CA", "ALA", "A", 1, 1.0, 0.0, 0.0, "C"),
             atom_line(3, "N", "GLY", "B", 1, 2.0, 0.0, 0.0, "N"),
             atom_line(4, "O", "HOH", "B", 9, 3.0, 0.0, 0.0, "O", record: "HETATM")]
    text = ["MODEL        1", lines, "ENDMDL", "MODEL        2", lines, "ENDMDL"].flatten.join('\n')
    structure = Bio::PDB.new(text)

    it "visits every level of every model" do
      structure.find_model(&.serial.==(2)).map(&.serial).should eq([2])
      chains = [] of String?
      structure.each_chain { |chain| chains << chain.id }
      chains.should eq(["A", "B", "A", "B"])
      structure.chains.size.should eq(4)
      structure.residues.map(&.res_name).should eq(["ALA", "GLY", "ALA", "GLY"])
      structure.find_residue(&.res_name.==("GLY")).size.should eq(2)
      structure.atoms.map(&.serial).should eq([1, 2, 3, 1, 2, 3])
      structure.find_atom(&.name.==("N")).size.should eq(4)
      structure.heterogens.map(&.id).should eq(["9", "9"])
      structure.find_heterogen(&.res_name.==("HOH")).size.should eq(2)
      structure.hetatms.map(&.serial).should eq([4, 4])
      structure.find_hetatm(&.element.==("O")).size.should eq(2)
      model = structure.models.first
      {model.residues.size, model.atoms.size, model.heterogens.size, model.hetatms.size}.should eq({2, 3, 1, 1})
      chain = model["B"]
      {chain.atoms.size, chain.hetatms.size}.should eq({1, 1})
      chain.find_atom(&.name.==("N")).size.should eq(1)
      chain.find_hetatm(&.name.==("O")).size.should eq(1)
    end
  end
end

describe Bio::PDB::Utils do
  it "takes the centre of a residue (test_geometricCentre, test_centreOfGravity)" do
    residue = Bio::PDB::Residue.new("THR", 1, nil, thr1_atoms)
    residue.geometric_centre.to_a.zip([16.24175, 13.36575, 4.6725]) { |v, e| v.should be_close(e, 1e-9) }
    # Masses 14, 12, 12, 16 (N, C, C, O).
    expected = [{17.047, 14.099, 3.625}, {16.967, 12.784, 4.338}, {15.685, 12.755, 5.133}, {15.268, 13.825, 5.594}]
      .zip([14, 12, 12, 16]).map { |(xyz, m)| C.new(xyz[0] * m, xyz[1] * m, xyz[2] * m) }.sum(C.new(0, 0, 0)) / 54
    residue.centre_of_gravity.to_a.zip(expected.to_a) { |v, e| v.should be_close(e, 1e-9) }
  end

  it "raises for an empty selection or an element without a mass" do
    expect_raises(ArgumentError, "No atoms to take the centre of") { Bio::PDB::Residue.new("X", 1).geometric_centre }
    expect_raises(ArgumentError, "No atoms to take the centre of gravity of") { Bio::PDB::Residue.new("X", 1).centre_of_gravity }
    zinc = Bio::PDB::Record::HETATM.from_line(atom_line(9, "ZN", "ZN", "A", 1, 0.0, 0.0, 0.0, "ZN", record: "HETATM"))
    expect_raises(ArgumentError, %(No mass for element "ZN" (atom 9))) { Bio::PDB::Heterogen.new("ZN", 1, nil, [zinc]).centre_of_gravity }
  end

  it "measures distances between atoms, coordinates, and number triples (test_distance)" do
    a, b = thr1_atoms
    expected = Math.sqrt(0.08**2 + 1.315**2 + 0.713**2)
    Bio::PDB::Utils.distance(a, b).should be_close(expected, 1e-12)
    Bio::PDB::Utils.distance([17.047, 14.099, 3.625], {16.967, 12.784, 4.338}).should be_close(expected, 1e-12)
    Bio::PDB::Utils.distance(a.xyz, b).should be_close(expected, 1e-12)
    a.xyz.distance(b).should be_close(expected, 1e-12)
    expect_raises(ArgumentError, "A coordinate needs 3 values, not 2") { Bio::PDB::Utils.distance([1, 2], a) }
  end

  it "measures dihedral angles with the IUPAC sign (test_dihedral_angle)" do
    trans = {C.new(1, 1, 0), C.new(0, 0, 0), C.new(0, 0, 1), C.new(-1, -1, 1)}
    Bio::PDB::Utils.rad2deg(Bio::PDB::Utils.dihedral_angle(*trans)).abs.should be_close(180.0, 1e-5)
    gauche = {C.new(1, 0, 0), C.new(0, 0, 0), C.new(0, 0, 1), C.new(0.5, Math.sqrt(3) / 2, 1)}
    Bio::PDB::Utils.rad2deg(Bio::PDB::Utils.dihedral_angle(*gauche)).should be_close(60.0, 1e-9)
    mirrored = gauche.map { |p| C.new(p.x, -p.y, p.z) }
    Bio::PDB::Utils.rad2deg(Bio::PDB::Utils.dihedral_angle(*mirrored)).should be_close(-60.0, 1e-9)
    cis = {C.new(1, 0, 0), C.new(0, 0, 0), C.new(0, 0, 1), C.new(1, 0, 1)}
    Bio::PDB::Utils.dihedral_angle(*cis).should be_close(0.0, 1e-9)
    random = Random.new(2024)
    50.times do
      points = Array.new(4) { C.new(random.rand(-5.0..5.0), random.rand(-5.0..5.0), random.rand(-5.0..5.0)) }
      Bio::PDB::Utils.dihedral_angle(points[0], points[1], points[2], points[3])
        .should be_close(iupac_dihedral(points[0], points[1], points[2], points[3]), 1e-9)
    end
  end

  it "raises for points on one line" do
    expect_raises(ArgumentError, /three of the points are on one line/) do
      Bio::PDB::Utils.dihedral_angle(C.new(0, 0, 0), C.new(1, 0, 0), C.new(2, 0, 0), C.new(2, 1, 0))
    end
  end

  it "converts radians, takes arc cosines, and finds planes (test_rad2deg)" do
    Bio::PDB::Utils.rad2deg(3.14159265358979).should be_close(180.0, 1e-10)
    Bio::PDB::Utils.acos(0.5).should be_close(Math.acos(0.5), 1e-15)
    a, b, c, d = Bio::PDB::Utils.calculate_plane(C.new(0, 0, 1), C.new(1, 0, 1), C.new(0, 1, 1))
    {a, b, c, d}.should eq({0.0, 0.0, 1.0, -1.0})
    Bio::PDB::Utils.to_xyz({1, 2, 3}).should eq(C.new(1, 2, 3))
    Bio::PDB::Utils.convert_to_xyz(C.new(1, 2, 3)).should eq(C[1, 2, 3])
  end
end

describe Bio::PDB::Coordinate do
  it "does vector arithmetic" do
    a, b = C.new(1, 2, 2), C.new(0, 1, 0)
    {a.x, a.y, a.z, a[2]}.should eq({1.0, 2.0, 2.0, 2.0})
    a.r.should eq(3.0)
    (a + b).should eq(C.new(1, 3, 2))
    (a - b).should eq(C.new(1, 1, 2))
    (-a).should eq(C.new(-1, -2, -2))
    (a * 2).should eq(C.new(2, 4, 4))
    (a / 2).should eq(C.new(0.5, 1, 1))
    a.dot(b).should eq(2.0)
    a.cross(b).should eq(C.new(-2, 0, 1))
    a.to_a.should eq([1.0, 2.0, 2.0])
    a.xyz.should eq(a)
    a.to_s.should eq("Coordinate[1.0, 2.0, 2.0]")
    expect_raises(IndexError) { a[3] }
  end
end
