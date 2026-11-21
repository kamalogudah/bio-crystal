require "./pdb_spec_helper"

# Bio::PDB::ChemicalComponent has no upstream test; BioRuby 2.0.6's class
# reads every line as a default record (its definition table is keyed by
# symbols but looked up by strings), so these original entries check the
# ported definitions instead.

private def component_lines(id : String, name : String, synonyms : String?, formula : String,
                            bonds : Hash(String, Array(String))) : Array(String)
  lines = [pdb_line("RESIDUE", {11 => id, 16 => bonds.size.to_s.rjust(5)})]
  bonds.each do |atom, others|
    fields = {13 => atom, 19 => others.size.to_s.rjust(2)}
    others.each_with_index { |other, i| fields[22 + 5 * i] = other }
    lines << pdb_line("CONECT", fields)
  end
  lines << "END"
  lines << pdb_line("HET", {8 => id, 21 => bonds.size.to_s.rjust(5)})
  lines << pdb_line("HETNAM", {12 => id, 16 => name})
  lines << pdb_line("HETSYN", {12 => id, 16 => synonyms}) if synonyms
  lines << pdb_line("FORMUL", {13 => id, 20 => formula})
  lines
end

private EDO = component_lines("EDO", "1,2-ETHANEDIOL", "ETHYLENE GLYCOL; GLYCOL", "C2 H6 O2",
  {"C1" => ["O1", "C2", "H11", "H12"], "O1" => ["C1", "HO1"], "C2" => ["C1", "O2", "H21", "H22"], "O2" => ["C2", "HO2"]})

private HOH = component_lines("HOH", "WATER", nil, "H2 O1", {"O" => ["H1", "H2"], "H1" => ["O"], "H2" => ["O"]})

describe Bio::PDB::ChemicalComponent do
  edo = Bio::PDB::ChemicalComponent.new(EDO.join('\n'))

  it "reads the component's records" do
    edo.entry_id.should eq("EDO")
    edo.hetnam.should eq("1,2-ETHANEDIOL")
    edo.hetsyn.should eq(["ETHYLENE GLYCOL", "GLYCOL"])
    edo.formul.should eq("C2 H6 O2")
    edo.conect.should eq({"C1" => ["O1", "C2", "H11", "H12"], "O1" => ["C1", "HO1"], "C2" => ["C1", "O2", "H21", "H22"],
                          "O2" => ["C2", "HO2"]})
    edo.inspect.should eq(%(#<Bio::PDB::ChemicalComponent entry_id="EDO">))
  end

  it "reads each record with the dictionary's layouts" do
    residue = edo.record("RESIDUE").first.as(Bio::PDB::ChemicalComponent::Record::RESIDUE)
    {residue.het_id, residue.num_het_atoms}.should eq({"EDO", 4})
    conect = edo.record("CONECT").first.as(Bio::PDB::ChemicalComponent::Record::CONECT)
    {conect.name, conect.num, conect.other_atoms}.should eq({"C1", 4, ["O1", "C2", "H11", "H12"]})
    edo.record("HET").first.as(Bio::PDB::Record::HET).num_het_atoms.should eq(4)
    edo.record("END").first.should be_a(Bio::PDB::Record::End)
    edo.record.keys.should eq(["RESIDUE", "CONECT", "END", "HET", "HETNAM", "HETSYN", "FORMUL"])
    edo.data.size.should eq(10)
    edo.record("NOPE").should be_empty
  end

  it "joins HETSYN continuation lines" do
    lines = EDO.reject(&.starts_with?("HETSYN")) +
            [pdb_line("HETSYN", {12 => "EDO", 16 => "ETHYLENE GLYCOL;"}), pdb_line("HETSYN", {9 => " 2", 12 => "EDO", 16 => " GLYCOL"})]
    Bio::PDB::ChemicalComponent.new(lines.join('\n')).hetsyn.should eq(["ETHYLENE GLYCOL", "GLYCOL"])
  end

  it "gives nil and empty values for missing records" do
    water = Bio::PDB::ChemicalComponent.new(HOH.join('\n'))
    water.hetsyn.should be_empty
    bare = Bio::PDB::ChemicalComponent.new(pdb_line("RESIDUE", {11 => "UNL", 16 => "    0"}))
    {bare.entry_id, bare.hetnam, bare.formul, bare.hetsyn, bare.conect}.should eq({"UNL", nil, nil, [] of String, {} of String => Array(String)})
    Bio::PDB::ChemicalComponent.new("").entry_id.should be_nil
  end

  it "reads the blank-line separated entries of a dictionary" do
    text = (EDO + [""] + HOH + ["", ""]).join('\n')
    Bio::PDB::ChemicalComponent.parse_all(text).map(&.entry_id).should eq(["EDO", "HOH"])
    entries = Bio::PDB::ChemicalComponent::Reader.new(IO::Memory.new(text)).to_a
    entries.map(&.hetnam).should eq(["1,2-ETHANEDIOL", "WATER"])
    entries.last.data.first.line_number.should eq(EDO.size + 2)
  end

  it "raises on a malformed atom count, with the line number and component" do
    lines = EDO.dup
    lines[2] = lines[2].sub(" 2 C1 ", " x C1 ")
    error = expect_raises(Bio::ParseError, /columns 19-20, found "x"/) { Bio::PDB::ChemicalComponent.new(lines.join('\n')) }
    {error.format, error.line_number, error.entry_id}.should eq({"PDB", 3_i64, "EDO"})
  end
end
