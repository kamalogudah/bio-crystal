require "../../support/structure"

private def crystal_fixture(name : String) : String
  File.read(fixture_path("structure", "crystal", name))
end

private def structure_of(name : String) : BS::Structure
  if name == "1CRN"
    BS::PDBFile.read(File.read(fixture_path("pdb", "1CRN.pdb")))
  else
    BS::MMCIFFile.read(crystal_fixture("#{name}.cif"))
  end
end

# A structure around one backbone chain.
private def around(chain : BS::Chain) : BS::Structure
  s = BS::Structure.new("t")
  s.add(BS::Model.new(0)).add(chain)
  s
end

# The numbers in the header of a DSSP file: the first `count` integers of the line carrying *label*.
private def header_ints(text : String, label : String) : Array(Int32)
  line = text.lines.find(&.includes?(label)) || fail("no #{label} line")
  line[0, 90].split.compact_map(&.to_i?)
end

# angle difference with 360 meaning "undefined"
private def angle_close?(a : Float64, b : Float64, tol : Float64) : Bool
  return a == b if a == 360.0 || b == 360.0
  d = (a - b).abs
  {d, 360.0 - d}.min <= tol
end

# Entries compared with DSSP 4.6.1 (the databank's output for the same PDB entries): the five structures
# cover one chain with a helix and a sheet (1CRN), a mixed sheet with a parallel and a bulge-joined
# ladder (1UBQ), an alpha/beta protein (1PGA), two sheets and a polyproline stretch (3SSI), and a helix
# with alternate locations (1AIE).
REFERENCES = {"1CRN" => "1crn", "1UBQ" => "1ubq", "1PGA" => "1pga", "3SSI" => "3ssi", "1AIE" => "1aie"}

describe BS::DSSP do
  describe "native assignment against DSSP 4.6.1" do
    REFERENCES.each do |entry, file|
      it "reproduces the classic output for #{entry}" do
        ref_text = crystal_fixture("#{file}.dssp")
        ref = BS::DSSP.read(ref_text)
        mine = BS::DSSP.compute(structure_of(entry))
        mine.rows.size.should eq ref.rows.size
        mine.residues.size.should eq ref.residues.size
        diffs = Hash(String, Array(Int32)).new { |h, k| h[k] = [] of Int32 }
        mine.rows.zip(ref.rows).each do |a, b|
          a.index.should eq b.index
          a.chain_break.should eq b.chain_break
          next if a.chain_break
          {a.number, a.insertion_code, a.chain, a.aa}.should eq({b.number, b.insertion_code, b.chain, b.aa})
          # Every discrete column agrees exactly.
          {% for f in %w[ss pp turns bend chirality ladders bp1 bp2 sheet] %}
            diffs[{{ f }}] << a.index unless a.{{ f.id }} == b.{{ f.id }}
          {% end %}
          # Hydrogen-bond partners agree; energies to the 0.1 kcal/mol DSSP prints.
          4.times do |k|
            diffs["hbond partner"] << a.index unless a.hbonds[k][0] == b.hbonds[k][0]
            diffs["hbond energy"] << a.index unless (a.hbonds[k][1] - b.hbonds[k][1]).abs <= 0.1001
          end
          diffs["acc"] << a.index unless (a.acc - b.acc).abs <= 8
          diffs["tco"] << a.index unless (a.tco - b.tco).abs <= 0.011
          {% for f in %w[kappa alpha phi psi] %}
            diffs[{{ f }}] << a.index unless angle_close?(a.{{ f.id }}, b.{{ f.id }}, 0.3)
          {% end %}
          diffs["ca"] << a.index unless a.ca.close?(b.ca, 0.087)
        end
        diffs.should eq({} of String => Array(Int32))
        mine.ss_string.should eq ref.ss_string
        # Total accessible area within 0.5%, mean per-residue error under 2 square angstroms.
        ref_area = ref_text.lines.find(&.includes?("ACCESSIBLE SURFACE")).not_nil![0, 9].to_f
        (mine.area - ref_area).abs.should be < 0.005 * ref_area
        errors = mine.residues.zip(ref.residues).map { |a, b| (a.acc - b.acc).abs }
        (errors.sum / errors.size).should be < 2.0
      end

      it "reproduces the statistics in the header of #{entry}" do
        ref_text = crystal_fixture("#{file}.dssp")
        r = BS::DSSP.compute(structure_of(entry))
        n = r.residues.size
        header_ints(ref_text, "TOTAL NUMBER OF RESIDUES")[0, 5].should eq [n, r.chains, *r.ss_bridges.to_a]
        header_ints(ref_text, "O(I)-->H-N(J)")[0].should eq r.hbonds_total
        header_ints(ref_text, "IN     PARALLEL BRIDGES")[0].should eq r.hbonds_parallel
        header_ints(ref_text, "IN ANTIPARALLEL BRIDGES")[0].should eq r.hbonds_antiparallel
        (-5..5).each do |k|
          header_ints(ref_text, "O(I)-->H-N(I#{k < 0 ? "-" : "+"}#{k.abs})")[0].should eq r.hbond_offsets[k + 5]
        end
        header_ints(ref_text, "RESIDUES PER ALPHA HELIX").should eq r.helix_histogram
        header_ints(ref_text, "PARALLEL BRIDGES PER LADDER")[0, 30].should eq r.parallel_histogram
        header_ints(ref_text, "ANTIPARALLEL BRIDGES PER LADDER").should eq r.antiparallel_histogram
        header_ints(ref_text, "LADDERS PER SHEET").should eq r.sheet_histogram
      end

      it "reads #{entry}'s file and writes the same residue table back, byte for byte" do
        text = crystal_fixture("#{file}.dssp")
        table = ->(t : String) { t.lines.skip_while { |l| !l.starts_with?("  #  RESIDUE") } }
        table.call(BS::DSSP.read(text).to_s).should eq table.call(text)
      end
    end

    it "keeps the sheet-per-ladder numbering and the second slot where DSSP does (1UBQ)" do
      r = BS::DSSP.compute(structure_of("1UBQ"))
      row = ->(n : Int32) { r["A", n] }
      # Residue 7 belongs to the parallel ladder 'b' only, which DSSP lists as the second partner.
      {row.call(7).ladders, row.call(7).bp1, row.call(7).bp2}.should eq({[' ', 'b'], 0, 69})
      # Residue 4 has two partners, in ladder order.
      {row.call(4).ladders, row.call(4).bp1, row.call(4).bp2}.should eq({['A', 'b'], 14, 66})
      # The lone bridge 22/55 is its own sheet and the last ladder.
      {row.call(22).ss, row.call(22).ladders[0], row.call(22).sheet}.should eq({'B', 'E', 'B'})
    end
  end

  describe "idealised backbones" do
    ss = ->(angles : Array({Float64, Float64})) { BS::DSSP.compute(around(build_backbone(angles))).ss_string }

    it "calls an ideal alpha helix H, a 3-10 helix G, a pi helix I, and keeps the ends loops" do
      ss.call([{-57.0, -47.0}] * 12).should eq "-HHHHHHHHHH-"
      ss.call([{-49.0, -26.0}] * 9).should eq "-GGGGGGT-"
      ss.call([{-57.0, -70.0}] * 12).should eq "-IIIIIIIIII-"
    end

    it "does not call a single strand a strand, since no residue has a partner" do
      ss.call([{-120.0, 130.0}] * 8).should eq "--------"
    end

    it "calls three consecutive polyproline-II residues P" do
      r = BS::DSSP.compute(around(build_backbone([{-75.0, 145.0}] * 8)))
      r.ss_string.should eq "-PPPPPP-"
      r.residues.map(&.pp).join.should eq " >>XX<< "
      # The first residue has no phi, so these have only two residues in the window: too short.
      ss.call([{-75.0, 145.0}] * 3 + [{-120.0, -150.0}] * 3).should eq "------"
      ss.call([{-75.0, 145.0}] * 4 + [{-120.0, -150.0}] * 2).should eq "-PPP--"
    end

    it "has the window edges exactly: within 29 degrees counts, 30 does not" do
      ss.call([{-75.0 + 28.0, 145.0}] * 8).should eq "-PPPPPP-"
      ss.call([{-75.0 + 31.0, 145.0}] * 8).should_not contain 'P'
    end

    it "gives hydrogen-bond partners of a helix: CO(i) to NH(i+4)" do
      r = BS::DSSP.compute(around(build_backbone([{-57.0, -47.0}] * 12)))
      row = r.residues[5]
      # O(i)-->H-N(i+4): the second field, offset 4, energy about -2.2 for this ideal helix.
      row.hbonds[1][0].should eq 4
      row.hbonds[1][1].should be_close(-2.2, 0.5)
      # N-H-->O(i-4)
      row.hbonds[0][0].should eq(-4)
      row.turns[1].should_not eq ' ' # it takes part in a 4-turn
      row.hbonds[1][1].should be < -2.0
    end

    it "marks the first residue and prolines as having no N-H donor" do
      r = BS::DSSP.compute(structure_of("1CRN"))
      first = r.residues.first
      first.hbonds[0].should eq({0, 0.0})
      first.hbonds[2].should eq({0, 0.0})
      pro = r["A", 5] # PRO 5
      pro.aa.should eq 'P'
      pro.hbonds[0].should eq({0, 0.0})
      pro.hbonds[2].should eq({0, 0.0})
    end
  end

  describe "chains and breaks" do
    it "breaks at a gap and at a new chain, numbering break lines like DSSP" do
      chain = build_backbone([{-57.0, -47.0}] * 10)
      chain.delete({" ", 5, ' '}) # a missing residue: a gap
      s = around(chain)
      r = BS::DSSP.compute(s)
      r.rows.map(&.chain_break).should eq [false, false, false, false, true, false, false, false, false, false]
      r.rows[4].new_chain.should be_false
      r.rows.map(&.index).should eq((1..10).to_a)
      r.rows[5].number.should eq 6
      r.residues.size.should eq 9
      # No hydrogen bond, turn, or helix crosses the gap.
      r.ss_string.should_not contain 'H'
      # Two chains: a new-chain break line, and the energy offsets count the lines.
      other = build_backbone([{-57.0, -47.0}] * 8, chain_id: "B")
      other.transform!(BS::Transform.new(BS::Mat3.identity, BS::Vec3.new(30, 0, 0)))
      two = around(build_backbone([{-57.0, -47.0}] * 8))
      two[0].add(other)
      r2 = BS::DSSP.compute(two)
      r2.rows[8].chain_break.should be_true
      r2.rows[8].new_chain.should be_true
      r2.rows[9].chain.should eq "B"
      r2.chains.should eq 2
      r2.segments("H").map(&.chain).uniq.should eq ["A", "B"]
    end

    it "writes and re-reads a chain-break line" do
      chain = build_backbone([{-57.0, -47.0}] * 10)
      chain.delete({" ", 5, ' '})
      r = BS::DSSP.compute(around(chain))
      text = r.to_s
      text.lines.count(&.[13]?.==('!')).should eq 1
      back = BS::DSSP.read(text)
      back.rows.map(&.chain_break).should eq r.rows.map(&.chain_break)
      back.to_s.lines.last(10).should eq text.lines.last(10)
    end

    it "skips residues that lack a backbone atom, leaving a gap" do
      chain = build_backbone([{-57.0, -47.0}] * 10)
      chain[{" ", 4, ' '}].delete("O")
      r = BS::DSSP.compute(around(chain))
      r.residues.size.should eq 9
      r.rows.count(&.chain_break).should eq 1
    end

    it "ignores waters, ligands, and other models" do
      s = BS::PDBFile.read(File.read(fixture_path("pdb", "2MAG.pdb")))
      s.size.should be > 1
      first = BS::DSSP.compute(s, model: 0)
      third = BS::DSSP.compute(s, model: 2)
      first.residues.size.should eq third.residues.size
      first.residues.map(&.ca).should_not eq third.residues.map(&.ca)
      expect_raises(IndexError, /no model 99/) { BS::DSSP.compute(s, model: 99) }
      with_water = structure_of("1UBQ")
      BS::DSSP.compute(with_water).residues.size.should eq 76 # the 58 waters are not residues
    end

    it "rejects a model with no amino acid backbone" do
      s = BS::Structure.new("e")
      s.add(BS::Model.new(0)).add(BS::Chain.new("A"))
      expect_raises(ArgumentError, /no amino acid/) { BS::DSSP.compute(s) }
      water = BS::Residue.new({"W", 1, ' '}, "HOH")
      water.add(BS::Atom.new("O", BS::Vec3.new(1, 2, 3), element: "O"))
      s[0]["A"].add(water)
      expect_raises(ArgumentError, /no amino acid/) { BS::DSSP.compute(s) }
    end

    it "handles one, two, and three residues" do
      [1, 2, 3].each do |n|
        r = BS::DSSP.compute(around(build_backbone([{-57.0, -47.0}] * n)))
        r.residues.size.should eq n
        r.ss_string.should eq "-" * n
        r.residues.each { |row| row.bp1.should eq 0 }
      end
    end
  end

  describe "the result" do
    r = BS::DSSP.compute(structure_of("1CRN"))

    it "gives strings, segments, and lookups" do
      r.ss_string.should eq "-EE-SSHHHHHHHHHHHTTT--HHHHHHHHS-EE-SSS---GGG--"
      r.aa_string.should eq "TTabPSIVARSNFNVcRLPGTPEAIcATYTGbIIIPGATaPGDYAN" # bonded cysteines are lowercase letters
      r.ss_string("A").should eq r.ss_string
      r.ss_string("Z").should eq ""
      r["A", 7].ss.should eq 'H'
      r["A", 7, 'A']?.should be_nil
      r["B", 7]?.should be_nil
      expect_raises(KeyError, /No residue B7/) { r["B", 7] }
      segs = r.segments
      segs.first(3).map { |s| {s.first, s.last, s.ss, s.length} }.should eq [{2, 3, 'E', 2}, {5, 6, 'S', 2}, {7, 17, 'H', 11}]
      r.segments("H").map { |s| {s.first, s.last} }.should eq [{7, 17}, {23, 30}]
      r.segments("GH").size.should eq 3
      r.segments("P").should be_empty
    end

    it "gives relative accessibility and the wrapper's entries" do
      r.residues.first.relative_acc.not_nil!.should be_close(r.residues.first.acc / 172.0, 1e-12) # THR
      BS::DSSP::Row.new.relative_acc.should be_nil
      entries = r.to_entries
      entries.size.should eq 46
      e = entries[{"A", {" ", 7, ' '}}]
      {e.aa, e.ss, e.index}.should eq({'I', 'H', 7})
      entries[{"A", {" ", 1, ' '}}].ss.should eq '-'
      entries[{"A", {" ", 1, ' '}}].phi.should be_nil
      # The wrapper's own parser reads our file to the same entries.
      parsed = BS::DSSP.parse(r.to_s)
      parsed.keys.should eq entries.keys
      parsed.each { |k, p| {p.ss, p.bp1, p.bp2, p.acc}.should eq({entries[k].ss, entries[k].bp1, entries[k].bp2, entries[k].acc}) }
    end

    it "stores structure and accessibility on the residues" do
      s = structure_of("1CRN")
      r.annotate!(s)
      s[0]["A"][7]["CA"].parent.xtra["dssp_ss"].should eq "H"
      s[0]["A"][1].xtra["dssp_ss"].should eq "-"
      s[0]["A"][7].xtra["dssp_acc"].should eq r["A", 7].acc
      expect_raises(IndexError) { r.annotate!(s, 4) }
    end

    it "marks bonded cysteines with lowercase letters, one letter per pair" do
      r.aa_string.should eq "TTabPSIVARSNFNVcRLPGTPEAIcATYTGbIIIPGATaPGDYAN"
      r.residues.select(&.aa.lowercase?).map { |row| {row.number, row.aa} }.should eq [{3, 'a'}, {4, 'b'}, {16, 'c'}, {26, 'c'}, {32, 'b'}, {40, 'a'}]
      r.ss_bridges.should eq({3, 3, 0})
    end

    it "writes a header whose statistics a reader can check" do
      text = r.to_s
      text.lines.first.should start_with "==== Secondary Structure Definition by the program DSSP"
      text.lines.take_while { |l| !l.starts_with?("  #  RESIDUE") }.each { |l| l.size.should eq 128 } # header lines end in a dot in column 128
      header_ints(text, "TOTAL NUMBER OF RESIDUES")[0, 5].should eq [46, 1, 3, 3, 0]
      text.lines.find(&.includes?("ACCESSIBLE SURFACE")).not_nil![0, 9].to_f.should be_close(r.area, 0.05)
      back = BS::DSSP.read(text)
      back.area.should be_close(r.area, 0.05)
      back.header["id"].should eq "1crn"
      back.chains.should eq 1
    end
  end

  describe ".read" do
    it "reads the real file's chain, numbers, and coordinates" do
      r = BS::DSSP.read(crystal_fixture("1ubq.dssp"))
      r.rows.size.should eq 76
      first = r.rows.first
      {first.index, first.number, first.chain, first.aa, first.ss, first.acc, first.phi}.should eq({1, 1, "A", 'M', ' ', 53, 360.0})
      first.ca.should eq BS::Vec3.new(26.3, 25.4, 2.8)
      first.hbonds[1].should eq({16, -2.9})
      r.header["classification"].should eq "CHROMOSOMAL PROTEIN"
      r.header["id"].should eq "1ubq"
      r.header["date"].should eq "02-JAN-87"
    end

    it "reports a missing table and bad rows with their line numbers" do
      expect_raises(Bio::ParseError, /No DSSP residue table/) { BS::DSSP.read("HEADER\n") }
      head = "  #  RESIDUE AA STRUCTURE BP1 BP2  ACC\n"
      good = File.read_lines(fixture_path("structure", "crystal", "1crn.dssp")).find { |l| l.starts_with?("    2    2 A T") }.not_nil!
      BS::DSSP.read(head + good + "\n").residues.size.should eq 1
      {"x" => [0, 5, "Invalid residue index"], "y" => [5, 5, "Invalid residue number"], "bp" => [25, 4, "Invalid BP1"], "acc" => [34, 4, "Invalid accessibility"],
       "hb" => [39, 11, "Invalid hydrogen bond"], "tco" => [83, 8, "Invalid TCO"], "x-ca" => [115, 7, "Invalid X-CA"]}.each do |_, (at, width, message)|
        bad = good.dup
        at = at.as(Int32)
        width = width.as(Int32)
        bad = bad[0, at] + "?" * width + bad[(at + width)..]
        err = expect_raises(Bio::ParseError, Regex.new(message.as(String))) { BS::DSSP.read(head + bad + "\n") }
        err.line_number.should eq 2
      end
      # A short line is skipped like the wrapper does; a file ending after the header is an empty table.
      BS::DSSP.read(head + "short\n").residues.should be_empty
    end
  end
end
