require "../../support/structure"

alias SF = Bio::Structure::SIFTS

private def chem(name : String) : String
  File.read(fixture_path("structure", "chemistry", name))
end

private def doc(mappings : String, db : String = "UniProt", acc : String = "P00001") : String
  %({"1abc":{"#{db}":{"#{acc}":{"identifier":"TEST_HUMAN","mappings":[#{mappings}]}}}})
end

private def seg(chain : String = "A", rs : Int32 = 1, re : Int32 = 10, us : Int32? = 101, ue : Int32? = 110, asym : String = "A",
                as_ : Int32? = nil, ae : Int32? = nil) : String
  %({"entity_id":1,"chain_id":"#{chain}","struct_asym_id":"#{asym}","unp_start":#{us || "null"},"unp_end":#{ue || "null"},) +
    %("start":{"author_residue_number":#{as_ || rs},"author_insertion_code":"","residue_number":#{rs}},) +
    %("end":{"author_residue_number":#{ae || re},"author_insertion_code":"","residue_number":#{re}},"identity":1.0,"coverage":0.5})
end

describe Bio::Structure::SIFTS do
  describe "PDBe mapping JSON (1UBQ)" do
    m = SF.parse_mappings(chem("1ubq-uniprot.json"))

    it "reads the entry and its one segment" do
      m.pdb_id.should eq "1UBQ"
      m.databases.should eq ["UniProt"]
      m.segments.size.should eq 1
      s = m.segments[0]
      s.accession.should eq "P0CG48"
      s.identifier.should eq "UBC_HUMAN"
      s.chain_id.should eq "A"
      s.struct_asym_id.should eq "A"
      s.entity_id.should eq 1
      s.start.number.should eq 1
      s.end.number.should eq 76
      s.start.author_number.should eq 1
      s.start.author_insertion_code.should be_nil
      s.db_start.should eq 609
      s.db_end.should eq 684
      s.identity.should eq 1.0
      s.coverage.should eq 0.111
      s.linear?.should be_true
      s.size.should eq 76
    end

    it "maps residues to UniProt positions and back, at the ends and in the middle" do
      m.uniprot_position("A", 1).should eq({"P0CG48", 609})
      m.uniprot_position("A", 10).should eq({"P0CG48", 618})
      m.uniprot_position("A", 76).should eq({"P0CG48", 684})
      m.uniprot_position("A", 0).should be_nil
      m.uniprot_position("A", 77).should be_nil
      m.uniprot_position("B", 10).should be_nil
      m.structure_position("P0CG48", 609).should eq({"A", 1})
      m.structure_position("P0CG48", 684).should eq({"A", 76})
      m.structure_position("P0CG48", 608).should be_nil
      m.structure_position("P0CG48", 685).should be_nil
      m.structure_position("Q00000", 650).should be_nil
      (1..76).each { |n| m.structure_position("P0CG48", m.uniprot_position("A", n).not_nil![1]).should eq({"A", n}) }
    end

    it "matches the ubiquitin sequence: residue 1 is Met, UniProt 609 is the start of the 76-residue unit" do
      # the entry's mmCIF has the same 76 residues with label_seq_id 1..76
      s = BS::MMCIFFile.read(File.read(fixture_path("structure", "crystal", "1UBQ.cif")))
      a = m.annotate(s)
      a.size.should eq 76
      a.values.map(&.[1]).sort.should eq (609..684).to_a
      a.values.all? { |v| v[0] == "P0CG48" }.should be_true
      first = s[0]["A"][1]
      a[first].should eq({"P0CG48", 609})
      s[0]["A"].residues.reject(&.water?).all? { |r| a.has_key?(r) }.should be_true
      s[0]["A"].residues.select(&.water?).none? { |r| a.has_key?(r) }.should be_true
    end

    it "maps by author numbering for a structure that has no label ids" do
      s = BS::PDBFile.read(File.read(fixture_path("structure", "crystal", "1AIE.pdb")))
      mp = SF.parse_mappings(doc(seg(chain: "A", rs: 1, re: 31, us: 319, ue: 349, as_: 319, ae: 349), acc: "P04637"))
      a = mp.annotate(s)
      a.size.should eq s[0]["A"].residues.count { |r| 319 <= r.seq_number <= 349 }
      a.each { |r, v| v[1].should eq r.seq_number }
    end
  end

  describe "segments" do
    it "skips a segment whose ranges differ in length and keeps it listed" do
      m = SF.parse_mappings(doc(seg(rs: 1, re: 10, us: 101, ue: 105)))
      m.segments.size.should eq 1
      m.segments[0].linear?.should be_false
      m.uniprot_position("A", 3).should be_nil
      m.structure_position("P00001", 102).should be_nil
    end

    it "skips a segment without database positions (a domain database)" do
      m = SF.parse_mappings(doc(seg(us: nil, ue: nil), db: "Pfam", acc: "PF00001"))
      m.segments[0].db_start.should be_nil
      m.segments[0].linear?.should be_false
      m.databases.should eq ["Pfam"]
      m.segments("Pfam").size.should eq 1
      m.segments("UniProt").should be_empty
    end

    it "tells several segments of one chain apart, with a gap between them" do
      m = SF.parse_mappings(doc(seg(rs: 1, re: 5, us: 11, ue: 15) + "," + seg(rs: 20, re: 25, us: 40, ue: 45)))
      m.uniprot_position("A", 5).should eq({"P00001", 15})
      m.uniprot_position("A", 10).should be_nil
      m.uniprot_position("A", 20).should eq({"P00001", 40})
      m.structure_position("P00001", 41).should eq({"A", 21})
    end

    it "finds a residue by author chain when the asym ID differs" do
      m = SF.parse_mappings(doc(seg(chain: "H", asym: "C")))
      m.uniprot_position("H", 2).should eq({"P00001", 102})
      m.uniprot_position("C", 2).should eq({"P00001", 102})
      m.uniprot_position("A", 2).should be_nil
    end

    it "does not map by author number across a gap or an insertion code" do
      s = BS::Structure.new("T")
      c = s.add(BS::Model.new(0)).add(BS::Chain.new("A"))
      [1, 2, 4].each { |n| c.add(BS::Residue.new({" ", n, ' '}, "ALA")) } # author gap at 3
      m = SF.parse_mappings(doc(seg(rs: 1, re: 3, us: 11, ue: 13, as_: 1, ae: 4)))
      # author range 1..4 has four numbers but residue range 1..3 has three
      m.annotate(s).should be_empty
    end

    it "does not annotate waters or non-polymer ligands whose residue number overlaps a mapped range" do
      s = BS::Structure.new("T")
      c = s.add(BS::Model.new(0)).add(BS::Chain.new("A"))
      r1 = c.add(BS::Residue.new({" ", 1, ' '}, "ALA"))
      w1 = c.add(BS::Residue.new({"W", 1, ' '}, "HOH"))
      lig = c.add(BS::Residue.new({"H_ATP", 2, ' '}, "ATP"))
      cif_lig = c.add(BS::Residue.new({"H_MG", 3, ' '}, "MG"))
      cif_lig.label_asym_id = "B" # mmCIF non-polymer: label_asym_id present, label_seq_id nil
      m = SF.parse_mappings(doc(seg(rs: 1, re: 5, us: 101, ue: 105, as_: 1, ae: 5)))
      annotated = m.annotate(s)
      annotated.has_key?(r1).should be_true
      annotated.has_key?(w1).should be_false
      annotated.has_key?(lig).should be_false
      annotated.has_key?(cif_lig).should be_false
    end

    it "reads several databases from one document" do
      json = %({"1abc":{"UniProt":{"P1":{"identifier":"A_X","mappings":[#{seg}]}},"Pfam":{"PF1":{"mappings":[#{seg(us: nil, ue: nil)}]}}}})
      m = SF.parse_mappings(json)
      m.databases.sort.should eq ["Pfam", "UniProt"]
      m.segments.size.should eq 2
    end
  end

  describe "malformed JSON" do
    it "rejects text that is not JSON, and shapes that are not mappings" do
      expect_raises(Bio::ParseError, /Invalid SIFTS JSON/) { SF.parse_mappings("{") }
      expect_raises(Bio::ParseError, /not an object/) { SF.parse_mappings("[]") }
      expect_raises(Bio::ParseError, /empty/) { SF.parse_mappings("{}") }
      expect_raises(Bio::ParseError, /not an object/) { SF.parse_mappings(%({"1abc":[]})) }
      expect_raises(Bio::ParseError, /no mappings/) { SF.parse_mappings(%({"1abc":{"UniProt":{"P1":{}}}})) }
    end

    it "rejects a mapping without a chain or a range, or one that ends before it starts" do
      expect_raises(Bio::ParseError, /no chain_id/) { SF.parse_mappings(%({"1abc":{"UniProt":{"P1":{"mappings":[{"start":{},"end":{}}]}}}})) }
      expect_raises(Bio::ParseError, /no residue range/) { SF.parse_mappings(%({"1abc":{"UniProt":{"P1":{"mappings":[{"chain_id":"A"}]}}}})) }
      expect_raises(Bio::ParseError, /without residue_number/) do
        SF.parse_mappings(%({"1abc":{"UniProt":{"P1":{"mappings":[{"chain_id":"A","start":{"author_residue_number":1},"end":{"residue_number":2}}]}}}}))
      end
      expect_raises(Bio::ParseError, /before it starts/) { SF.parse_mappings(doc(seg(rs: 10, re: 5, us: 1, ue: 6))) }
    end

    it "carries the format name" do
      begin
        SF.parse_mappings("nope")
      rescue e : Bio::ParseError
        e.format.should eq "SIFTS"
      end
    end
  end

  describe "the per-chain ranges file" do
    rows = SF.parse_chain_ranges(chem("pdb_chain_uniprot-excerpt.tsv"))

    it "reads the rows of the SIFTS table, skipping the comment and header" do
      rows.size.should eq 6
      rows[0].should eq SF::ChainRange.new("101M", "A", "P02185", 1, 154, "0", "153", 1, 154)
      rows[2].pdb_end.should be_nil # blank PDB_END in the file
      rows[2].pdb_begin.should eq "41"
      rows[2].res_begin.should eq 42
      rows[2].db_end.should eq 164
      rows.map(&.pdb_id).uniq.should eq %w[101M 102L 102M 103L]
    end

    it "accepts commas, insertion codes, and None" do
      r = SF.parse_chain_ranges("PDB,CHAIN,SP_PRIMARY,RES_BEG,RES_END,PDB_BEG,PDB_END,SP_BEG,SP_END\n1abc,A,P1,1,3,10A,None,5,7\n")
      r.size.should eq 1
      r[0].pdb_begin.should eq "10A"
      r[0].pdb_end.should be_nil
    end

    it "rejects short rows and non-integer fields with the line number" do
      e = expect_raises(Bio::ParseError, /Expected 9 fields/) { SF.parse_chain_ranges("# c\n1abc\tA\tP1\t1\t2\n") }
      e.line_number.should eq 2
      e = expect_raises(Bio::ParseError, /not an integer/) { SF.parse_chain_ranges("1abc\tA\tP1\tx\t2\t1\t2\t1\t2\n") }
      e.line_number.should eq 1
      e.format.should eq "SIFTS"
    end

    it "gives no rows for empty text" do
      SF.parse_chain_ranges("").should be_empty
      SF.parse_chain_ranges("# only a comment\n\n").should be_empty
    end
  end
end
