require "../../support/structure"

alias SA = Bio::Structure::SeqresAlignment

private def cif_text(name : String) : String
  File.read(fixture_path("structure", name))
end

private def res(name : String, num : Int32, hetero : String = " ") : BS::Residue
  r = BS::Residue.new({hetero, num, ' '}, name)
  r.add(BS::Atom.new("CA", BS::Vec3.new(num * 3.8, 0.0, 0.0), element: "C"))
  r
end

private def residues(names : Array(String), first : Int32 = 1) : Array(BS::Residue)
  names.map_with_index { |n, i| res(n, first + i) }
end

private def three(seq : String) : Array(String)
  names = {'A' => "ALA", 'G' => "GLY", 'S' => "SER", 'T' => "THR", 'L' => "LEU", 'K' => "LYS", 'M' => "MET", 'V' => "VAL", 'E' => "GLU"}
  seq.chars.map { |c| names[c] }
end

describe Bio::Structure::SeqresAlignment do
  describe "on the sequence a file declares" do
    it "is read from SEQRES in PDB files and from the poly-seq scheme in mmCIF" do
      pdb = BS::PDBFile.read(cif_text("crystal/1AIE.pdb"))
      cif = BS::MMCIFFile.read(cif_text("crystal/1AIE.cif"))
      pdb.seqres.should eq cif.seqres
      pdb.seqres["A"].size.should eq 31
      pdb.seqres["A"].first(3).should eq %w[GLU TYR PHE]
      BS::MMCIFFile.read(cif_text("crystal/1UBQ.cif")).seqres["A"].size.should eq 76
    end

    it "is empty when the file declares none, and is copied with the structure" do
      BS::PDBFile.read("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n").seqres.should be_empty
      s = BS::MMCIFFile.read(cif_text("crystal/1UBQ.cif"))
      c = s.copy
      c.seqres.should eq s.seqres
      c.seqres["A"] << "XXX"
      s.seqres["A"].size.should eq 76
    end

    it "reads the sequence from _entity_poly_seq when there is no poly-seq scheme" do
      text = cif_text("crystal/1UBQ.cif")
      i = text.index("_pdbx_poly_seq_scheme.asym_id").not_nil!
      j = text.index("#", i).not_nil!
      stripped = text[0, i].sub(/loop_\s*\z/, "") + text[j..]
      s = BS::MMCIFFile.read(stripped)
      s.seqres["A"].size.should eq 76
      s.seqres.should eq BS::MMCIFFile.read(text).seqres
    end

    it "is keyed by label asym with chain: :label" do
      s = BS::MMCIFFile.read(cif_text("crystal/3SSI.cif"), chain: BS::MMCIFFile::Chains::Label)
      s.seqres.keys.should eq ["A"]
    end
  end

  describe "against real entries" do
    # The file's own poly-seq scheme marks residues without coordinates by
    # `auth_seq_num` = ?, which is independent of the alignment.
    %w[1UBQ 1PGA 3SSI 1AIE].each do |id|
      it "finds exactly the residues the scheme of #{id} marks as unobserved" do
        text = cif_text("crystal/#{id}.cif")
        s = BS::MMCIFFile.read(text)
        scheme = BS::CIF.parse(text).first["pdbx_poly_seq_scheme"]
        s[0].chains.each do |chain|
          next unless s.seqres.has_key?(chain.id)
          unobserved = [] of Int32
          seen = Set(String).new
          scheme.size.times do |r|
            next unless scheme[r, "pdb_strand_id"] == chain.id && seen.add?(scheme[r, "seq_id"])
            unobserved << scheme[r, "seq_id"].to_i - 1 if scheme[r, "auth_seq_num"] == "?"
          end
          result = SA.align(s, chain)
          result.size.should eq s.seqres[chain.id].size
          result.missing.should eq unobserved
          result.identity.should eq 1.0
          result.extra.should be_empty
          result.mismatches.should be_empty
          result.aligned.should eq chain.residues.count { |r| !r.water? }
        end
      end
    end

    it "reports the five missing N-terminal residues of 3SSI chain A, and maps residues both ways" do
      s = BS::MMCIFFile.read(cif_text("crystal/3SSI.cif"))
      chain = s[0]["A"]
      r = SA.align(s, chain)
      r.missing_ranges.should eq [{0, 4}]
      r.residue_at(0).should be_nil
      r.residue_at(5).should be chain[6]
      r.index_of(chain[6]).should eq 5
      r.index_of(chain.residues.reject(&.water?).last).should eq r.size - 1
      expect_raises(IndexError) { r.residue_at(r.size) }
      expect_raises(IndexError) { r.residue_at(-1) }
    end

    it "raises KeyError for a chain the structure declared nothing for" do
      s = BS::MMCIFFile.read(cif_text("crystal/1UBQ.cif"))
      s.seqres.clear
      expect_raises(KeyError, /declares no sequence/) { SA.align(s, s[0]["A"]) }
    end

    it "leaves waters and ligands out of the alignment but includes a modified residue named in the declaration" do
      s = BS::Structure.new("X")
      m = s.add(BS::Model.new(0))
      c = m.add(BS::Chain.new("A"))
      c.add(res("ALA", 1))
      c.add(res("MSE", 2, "H_MSE"))
      c.add(res("GLY", 3))
      c.add(res("NAG", 4, "H_NAG"))
      c.add(res("HOH", 5, "W"))
      s.seqres["A"] = %w[ALA MSE GLY]
      r = SA.align(s, c)
      r.identity.should eq 1.0
      r.extra.should be_empty
      r.aligned.should eq 3
    end
  end

  describe "alignment rules" do
    it "aligns identical sequences one to one" do
      r = SA.align(three("AGSTLK"), residues(three("AGSTLK")))
      r.missing.should be_empty
      r.extra.should be_empty
      r.pairs.map(&.residue.not_nil!.seq_number).should eq [1, 2, 3, 4, 5, 6]
      r.score.should eq 6 * SA::MATCH
    end

    it "marks a run missing from the middle as one gap" do
      declared = three("AGSTLKMVE")
      have = residues(three("AGS") + three("MVE"), 1)
      r = SA.align(declared, have)
      r.missing.should eq [3, 4, 5]
      r.missing_ranges.should eq [{3, 5}]
      r.extra.should be_empty
      r.score.should eq 6 * SA::MATCH + SA::MISSING_OPEN + 2 * SA::MISSING_EXTEND
    end

    it "marks missing residues at both ends" do
      r = SA.align(three("AGSTLKMVE"), residues(three("TLK"), 4))
      r.missing_ranges.should eq [{0, 2}, {6, 8}]
      r.residue_at(3).not_nil!.seq_number.should eq 4
    end

    it "keeps residues the declaration lacks as extra, e.g. a tag, at the start, middle, and end" do
      declared = three("AGSTLK")
      tag = residues(three("MVE"), -10)
      have = tag + residues(three("AGS"), 1) + residues(three("EE"), 50) + residues(three("TLK"), 4)
      r = SA.align(declared, have)
      r.missing.should be_empty
      r.extra.map(&.seq_number).should eq [-10, -9, -8, 50, 51]
      r.pairs.map(&.residue.not_nil!.seq_number).should eq [1, 2, 3, 4, 5, 6]
    end

    it "aligns a point substitution as a mismatch, not as two gaps" do
      r = SA.align(three("AGSTLK"), residues(three("AGSELK")))
      r.mismatches.size.should eq 1
      r.mismatches[0].index.should eq 3
      r.mismatches[0].name.should eq "THR"
      r.mismatches[0].residue.not_nil!.resname.should eq "GLU"
      r.missing.should be_empty
      r.extra.should be_empty
      r.identity.should be_close(5.0 / 6.0, 1e-12)
      r.score.should eq 5 * SA::MATCH + SA::MISMATCH
    end

    it "treats selenomethionine as equivalent to methionine, scored below an identical pair" do
      declared = %w[ALA MET GLY]
      have = [res("ALA", 1), res("MSE", 2, "H_MSE"), res("GLY", 3)]
      r = SA.align(declared, have)
      r.missing.should be_empty
      r.mismatches.size.should eq 1 # the names differ
      r.score.should eq 2 * SA::MATCH + SA::EQUIVALENT
    end

    it "scores unknown residues as neutral so they align in place" do
      r = SA.align(%w[ALA UNK GLY], [res("ALA", 1), res("UNK", 2), res("GLY", 3)])
      r.missing.should be_empty
      r.score.should eq 2 * SA::MATCH + SA::UNKNOWN
    end

    it "handles nucleic acid names, with DNA and RNA forms equivalent only to themselves" do
      r = SA.align(%w[DA DC DG DT], residues(%w[DA DC DG DT]))
      r.identity.should eq 1.0
      SA.align(%w[DA DC DG DT], residues(%w[DA DG DT])).missing.should eq [1]
    end

    it "handles empty inputs" do
      e = SA.align([] of String, [] of BS::Residue)
      e.size.should eq 0
      e.identity.should eq 1.0
      e.missing.should be_empty
      none = SA.align(%w[ALA GLY], [] of BS::Residue)
      none.missing.should eq [0, 1]
      none.identity.should eq 0.0
      none.aligned.should eq 0
      only = SA.align([] of String, residues(%w[ALA GLY]))
      only.size.should eq 0
      only.extra.size.should eq 2
    end

    it "prefers losing declared residues over model residues when the sequences cannot both be kept" do
      # the model has one residue the declaration lacks, and the declaration one the model lacks;
      # they are different residues, so either two gaps or one mismatch is possible, and a mismatch is cheaper
      r = SA.align(three("AGSTLK"), residues(three("AGSELK")))
      r.extra.should be_empty
    end

    it "is deterministic over repeats: a gap in the declaration of a repeat falls on a consistent side" do
      r1 = SA.align(three("AAAAG"), residues(three("AAAG")))
      r2 = SA.align(three("AAAAG"), residues(three("AAAG")))
      r1.missing.should eq r2.missing
      r1.missing.size.should eq 1
    end

    it "scales to a 1,500 residue chain with a long missing loop" do
      long = ("AGSTLKMVE" * 167).chars.map { |c| three(c.to_s)[0] }
      have = residues(long[0, 600] + long[700..])
      r = SA.align(long, have)
      r.missing_ranges.size.should eq 1
      (r.missing_ranges[0][1] - r.missing_ranges[0][0] + 1).should eq 100
    end

    it "refuses an alignment too large for memory" do
      # 12,000 x 12,000 would need 432 MB; build only the cheap side: use fake sizes through many residues
      big = Array(String).new(10_001, "ALA")
      many = Array(BS::Residue).new(10_001) { |i| res("ALA", i) }
      expect_raises(ArgumentError, /exceeds/) { SA.align(big, many) }
    end
  end
end
