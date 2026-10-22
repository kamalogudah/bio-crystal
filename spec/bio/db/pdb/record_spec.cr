require "./pdb_spec_helper"

# BioRuby's TestPDBRecord::Test* and TestDataType cases from test_pdb.rb:
# every record type read from original lines (built column by column with
# pdb_line) or from the 1CRN and 2MAG fixtures.

private def parse(line : String) : Bio::PDB::Record
  Bio::PDB::Record.parse_line(line)
end

private def records(*lines : String) : Slice(Bio::PDB::Record)
  Bio::PDB.new(lines.join('\n')).data
end

private def fixture_record(file : String, name : String) : Bio::PDB::Record
  pdb_fixture(file).record(name).first
end

describe Bio::PDB::Record do
  describe "field types (TestDataType)" do
    it "reads integers, reals, and text, nil when blank" do
      header = parse(pdb_line("HEADER", {11 => "PLANT PROTEIN"})).as(Bio::PDB::Record::HEADER)
      {header.classification, header.dep_date, header.id_code}.should eq({"PLANT PROTEIN", nil, nil})
      cryst = parse(pdb_line("CRYST1", {7 => "   1.250"})).as(Bio::PDB::Record::CRYST1)
      {cryst.a, cryst.b, cryst.z}.should eq({1.25, nil, nil})
    end

    it "splits lists at commas and semicolons, and specifications at colons" do
      keywds = parse(pdb_line("KEYWDS", {11 => "hoge, foo,  bar"})).as(Bio::PDB::Record::KEYWDS)
      keywds.keywds.should eq(["hoge", "foo", "bar"])
      expdta = parse(pdb_line("EXPDTA", {11 => "hoge; foo;  bar"})).as(Bio::PDB::Record::EXPDTA)
      expdta.technique.should eq(["hoge", "foo", "bar"])
      compnd = parse(pdb_line("COMPND", {11 => "hoge: 1; foo: 2; bar: 3; ec: 1.2.3.4: x; bare;"})).as(Bio::PDB::Record::COMPND)
      compnd.compound.should eq([{"hoge", "1"}, {"foo", "2"}, {"bar", "3"}, {"ec", "1.2.3.4: x"}, {"bare", nil}])
    end

    it "collects a field given in several column ranges" do
      conect = parse(pdb_line("CONECT", {7 => "  357  348  358       359"})).as(Bio::PDB::Record::CONECT)
      conect.serial.should eq([357, 348, 358, 359])
    end

    it "reads Fields.column of short lines" do
      Bio::PDB::Record::Fields.column("ABC", 2, 5).should eq("BC")
      Bio::PDB::Record::Fields.column("ABC", 4, 5).should be_nil
      Bio::PDB::Record::Fields.lenient_int(" 12A").should eq(12)
      Bio::PDB::Record::Fields.lenient_int("x").should eq(0)
    end
  end

  describe "continuation lines" do
    it "joins TITLE text, keeping the blank that starts a continuation line (TestTITLE)" do
      title = fixture_record("1CRN.pdb", "TITLE").as(Bio::PDB::Record::TITLE)
      title.lines.size.should eq(2)
      title.line_numbers.to_a.should eq([2_i64, 3_i64])
      title.continue?.should be_true
      title.title.should eq("WATER STRUCTURE OF A HYDROPHOBIC PROTEIN AT ATOMIC RESOLUTION. " \
                            "PENTAGON RINGS OF WATER MOLECULES IN CRYSTALS OF CRAMBIN")
    end

    it "joins JRNL TITL lines with a space, or none after a hyphen" do
      titl = records(pdb_line("JRNL", {13 => "TITL", 20 => "STRUCTURE-"}),
        pdb_line("JRNL", {13 => "TITL", 17 => " 2", 20 => "FUNCTION OF"}),
        pdb_line("JRNL", {13 => "TITL", 17 => " 3", 20 => "A PROTEIN"})).first.as(Bio::PDB::Record::Jrnl::TITL)
      titl.title.should eq("STRUCTURE-FUNCTION OF A PROTEIN")
    end

    it "does not repeat the het ID of a HETNAM continuation (TestHETNAM)" do
      hetnam = records(pdb_line("HETNAM", {12 => "NAG", 16 => "N-ACETYL-D-"}),
        pdb_line("HETNAM", {9 => " 2", 12 => "NAG", 16 => "GLUCOSAMINE"})).first.as(Bio::PDB::Record::HETNAM)
      {hetnam.het_id, hetnam.text}.should eq({"NAG", "N-ACETYL-D-GLUCOSAMINE"})
    end

    it "splits a list after joining its lines" do
      author = records(pdb_line("AUTHOR", {11 => "A.B.SMITH,C.D.JO"}),
        pdb_line("AUTHOR", {9 => " 2", 11 => "NES, E.F.GREEN"})).first.as(Bio::PDB::Record::AUTHOR)
      author.author_list.should eq(["A.B.SMITH", "C.D.JONES", "E.F.GREEN"])
    end

    it "starts a new record for continuation number 1 or another record type" do
      parts = records(pdb_line("TITLE", {11 => "ONE"}), pdb_line("TITLE", {9 => " 1", 11 => "TWO"}),
        pdb_line("KEYWDS", {11 => "X"}), pdb_line("TITLE", {9 => " 2", 11 => "THREE"}))
      parts.map(&.record_name).to_a.should eq(["TITLE", "TITLE", "KEYWDS", "TITLE"])
      parts.first.as(Bio::PDB::Record::TITLE).title.should eq("ONE")
    end

    it "collects values of every line for a field in several ranges (TestSEQRES)" do
      seqres = fixture_record("1CRN.pdb", "SEQRES").as(Bio::PDB::Record::SEQRES)
      {seqres.chain_id, seqres.num_res, seqres.res_name.size, seqres.res_name.first(3), seqres.res_name.last}
        .should eq({"A", 46, 46, ["THR", "THR", "CYS"], "ASN"})
      seqres.lines.size.should eq(4)
    end
  end

  describe "title section" do
    it "reads HEADER (TestHEADER)" do
      header = fixture_record("1CRN.pdb", "HEADER").as(Bio::PDB::Record::HEADER)
      {header.record_name, header.record_type, header.classification, header.dep_date, header.id_code}
        .should eq({"HEADER", "HEADER", "PLANT PROTEIN", "30-APR-81", "1CRN"})
      header.original_data.to_a.should eq(header.lines.to_a)
      header.continue?.should be_false
    end

    it "reads OBSLTE (TestOBSLTE)" do
      obslte = parse(pdb_line("OBSLTE", {12 => "31-JAN-94", 22 => "1MBP", 32 => "2MBP 3MBP", 72 => "9MBP"})).as(Bio::PDB::Record::OBSLTE)
      {obslte.rep_date, obslte.id_code, obslte.r_id_code}.should eq({"31-JAN-94", "1MBP", ["2MBP", "3MBP", "9MBP"]})
    end

    it "reads CAVEAT (TestCAVEAT)" do
      caveat = parse(pdb_line("CAVEAT", {12 => "1ABC", 20 => "INCORRECT CHIRALITY AT CA OF RESIDUE 12"})).as(Bio::PDB::Record::CAVEAT)
      {caveat.id_code, caveat.comment}.should eq({"1ABC", "INCORRECT CHIRALITY AT CA OF RESIDUE 12"})
    end

    it "reads COMPND and SOURCE (TestCOMPND, TestSOURCE)" do
      fixture_record("1CRN.pdb", "COMPND").as(Bio::PDB::Record::COMPND).compound
        .should eq([{"MOL_ID", "1"}, {"MOLECULE", "CRAMBIN"}, {"CHAIN", "A"}, {"ENGINEERED", "YES"}])
      fixture_record("2MAG.pdb", "SOURCE").as(Bio::PDB::Record::SOURCE).src_name.should eq([
        {"MOL_ID", "1"}, {"SYNTHETIC", "YES"}, {"ORGANISM_SCIENTIFIC", "XENOPUS LAEVIS"},
        {"ORGANISM_COMMON", "AFRICAN CLAWED FROG"}, {"ORGANISM_TAXID", "8355"},
        {"OTHER_DETAILS", "THE PEPTIDE WAS PREPARED BY SOLID-PHASE SYNTHESIS"},
      ])
    end

    it "reads KEYWDS, EXPDTA, and AUTHOR (TestKEYWDS, TestEXPDTA, TestAUTHOR)" do
      fixture_record("2MAG.pdb", "KEYWDS").as(Bio::PDB::Record::KEYWDS).keywds
        .should eq(["ANTIBIOTIC", "MAGAININ", "MEMBRANE", "AMPHIPATHIC HELIX", "MICELLE"])
      fixture_record("2MAG.pdb", "EXPDTA").as(Bio::PDB::Record::EXPDTA).technique.should eq(["SOLUTION NMR"])
      fixture_record("1CRN.pdb", "AUTHOR").as(Bio::PDB::Record::AUTHOR).author_list.should eq(["W.A.HENDRICKSON", "M.M.TEETER"])
    end

    it "reads REVDAT (TestREVDAT)" do
      revdat = pdb_fixture("1CRN.pdb").record("REVDAT")[2].as(Bio::PDB::Record::REVDAT)
      {revdat.mod_num, revdat.mod_date, revdat.mod_id, revdat.mod_type, revdat.record}
        .should eq({7, "11-JUL-12", "1CRN", 1, ["SCALE1", "VERSN", "HEADER"]})
      last = pdb_fixture("1CRN.pdb").record("REVDAT").last.as(Bio::PDB::Record::REVDAT)
      {last.mod_num, last.mod_type, last.record}.should eq({1, 0, [] of String})
    end

    it "reads SPRSDE (TestSPRSDE)" do
      sprsde = parse(pdb_line("SPRSDE", {12 => "17-JUL-84", 22 => "4HHB", 32 => "1HHB"})).as(Bio::PDB::Record::SPRSDE)
      {sprsde.sprsde_date, sprsde.id_code, sprsde.s_id_code}.should eq({"17-JUL-84", "4HHB", ["1HHB"]})
    end

    it "reads JRNL sub-records" do
      crambin = pdb_fixture("1CRN.pdb")
      auth = crambin.jrnl("AUTH").first.as(Bio::PDB::Record::Jrnl::AUTH)
      {auth.record_name, auth.sub_record, auth.author_list}.should eq({"JRNL", "AUTH", ["M.M.TEETER"]})
      ref = crambin.jrnl("REF").first.as(Bio::PDB::Record::Jrnl::REF)
      {ref.pub_name, ref.volume, ref.page, ref.year}.should eq({"PROC.NATL.ACAD.SCI.USA", "81", "6014", 1984})
      refn = crambin.jrnl("REFN").first.as(Bio::PDB::Record::Jrnl::REFN)
      {refn.astm, refn.country, refn.b_or_s, refn.isbn, refn.coden}.should eq({nil, nil, "ISSN", "0027-8424", nil})
      pmid = crambin.jrnl("PMID").first.as(Bio::PDB::Record::Jrnl::Default)
      {pmid.sub_record, pmid.text}.should eq({"PMID", "16593516"})
      edit = parse(pdb_line("JRNL", {13 => "EDIT", 20 => "A.EDITOR, B.EDITOR"})).as(Bio::PDB::Record::Jrnl::EDIT)
      edit.editor_list.should eq(["A.EDITOR", "B.EDITOR"])
      publ = parse(pdb_line("JRNL", {13 => "PUBL", 20 => "SPRINGER, BERLIN"})).as(Bio::PDB::Record::Jrnl::PUBL)
      publ.pub.should eq("SPRINGER, BERLIN")
    end

    it "reads REMARK 1 sub-records (TestRemark1)" do
      parsed = records(pdb_line("REMARK", {8 => "  1", 12 => "REFERENCE 2"}),
        pdb_line("REMARK", {8 => "  1", 13 => "AUTH", 20 => "A.AUTHOR"}),
        pdb_line("REMARK", {8 => "  1", 13 => "TITL", 20 => "A TITLE"}),
        pdb_line("REMARK", {8 => "  1", 13 => "EDIT", 20 => "AN EDITOR"}),
        pdb_line("REMARK", {8 => "  1", 13 => "REF", 20 => "J.MOL.BIOL.", 52 => "  12", 57 => "  345", 63 => "1999"}),
        pdb_line("REMARK", {8 => "  1", 13 => "PUBL", 20 => "A PUBLISHER"}),
        pdb_line("REMARK", {8 => "  1", 13 => "REFN", 25 => "JMOBAK", 33 => "UK", 36 => "ISSN", 41 => "0022-2836", 68 => "070"}),
        pdb_line("REMARK", {8 => "  1", 13 => "PMID", 20 => "1"}))
      parsed.map(&.class).to_a.should eq([Bio::PDB::Record::Remark1::EFER, Bio::PDB::Record::Remark1::AUTH,
                                          Bio::PDB::Record::Remark1::TITL, Bio::PDB::Record::Remark1::EDIT,
                                          Bio::PDB::Record::Remark1::REF, Bio::PDB::Record::Remark1::PUBL,
                                          Bio::PDB::Record::Remark1::REFN, Bio::PDB::Record::Remark1::Default])
      efer = parsed[0].as(Bio::PDB::Record::Remark1::EFER)
      {efer.remark_num, efer.sub_record, efer.ref_num}.should eq({1, "REFERENCE", 2})
      ref = parsed[4].as(Bio::PDB::Record::Remark1::REF)
      {ref.pub_name, ref.volume, ref.page, ref.year}.should eq({"J.MOL.BIOL.", "12", "345", 1999})
      refn = parsed[6].as(Bio::PDB::Record::Remark1::REFN)
      {refn.astm, refn.country, refn.b_or_s, refn.isbn, refn.coden}.should eq({"JMOBAK", "UK", "ISSN", "0022-2836", "070"})
      parsed[3].as(Bio::PDB::Record::Remark1::EDIT).editor_list.should eq("AN EDITOR")
      parsed[7].as(Bio::PDB::Record::Remark1::Default).sub_record.should eq("PMID")
    end

    it "reads REMARK 2 in either layout (TestRemark2)" do
      old = parse(pdb_line("REMARK", {8 => "  2", 12 => "RESOLUTION.", 23 => " 2.50", 29 => "ANGSTROMS."}))
      old.as(Bio::PDB::Record::Remark2::ANGSTROMS).resolution.should eq(2.5)
      current = fixture_record("1CRN.pdb", "REMARK")
      pdb_fixture("1CRN.pdb").remark(2).first.as(Bio::PDB::Record::Remark2::ANGSTROMS).resolution.should eq(1.5)
      current.as(Bio::PDB::Record::Remark1::Default).remark_num.should eq(1)
      na = pdb_fixture("2MAG.pdb").remark(2).first.as(Bio::PDB::Record::Remark2::NOT_APPLICABLE)
      {na.remark_num, na.sub_record, na.resolution, na.comment}.should eq({2, "RESOLUTION.", "NOT APPLICABLE.", nil})
      other = parse(pdb_line("REMARK", {8 => "  2", 12 => "RESOLUTION.", 24 => "UNKNOWN"})).as(Bio::PDB::Record::Remark2::Default)
      {other.sub_record, other.comment}.should eq({"RESOLUTION.", "UNKNOWN"})
    end

    it "reads other remarks (TestRemarkN)" do
      remark = parse(pdb_line("REMARK", {8 => "350", 12 => "BIOMOLECULE: 1"})).as(Bio::PDB::Record::RemarkN)
      {remark.remark_num, remark.text}.should eq({350, "BIOMOLECULE: 1"})
    end
  end

  describe "primary structure section" do
    it "reads DBREF (TestDBREF)" do
      dbref = parse(pdb_line("DBREF", {8 => "3INJ", 13 => "A", 15 => "   1", 19 => "A", 21 => " 500", 25 => "B", 27 => "UNP",
                                       34 => "P05091", 43 => "ALDH2_HUMAN", 56 => "   18", 61 => "C", 63 => "  517", 68 => "D"}))
        .as(Bio::PDB::Record::DBREF)
      {dbref.id_code, dbref.chain_id, dbref.seq_begin, dbref.insert_begin, dbref.seq_end, dbref.insert_end, dbref.database,
       dbref.db_accession, dbref.db_id_code, dbref.dbseq_begin, dbref.idbns_beg, dbref.dbseq_end, dbref.dbins_end}
        .should eq({"3INJ", "A", 1, "A", 500, "B", "UNP", "P05091", "ALDH2_HUMAN", 18, "C", 517, "D"})
    end

    it "reads SEQADV (TestSEQADV)" do
      seqadv = parse(pdb_line("SEQADV", {8 => "3ABC", 13 => "MET", 17 => "A", 19 => "  -1", 25 => "UNP", 30 => "P10725",
                                         50 => "EXPRESSION TAG"})).as(Bio::PDB::Record::SEQADV)
      {seqadv.id_code, seqadv.res_name, seqadv.chain_id, seqadv.seq_num, seqadv.i_code, seqadv.database, seqadv.db_id_code,
       seqadv.db_res, seqadv.db_seq, seqadv.conflict}.should eq({"3ABC", "MET", "A", -1, nil, "UNP", "P10725", nil, nil, "EXPRESSION TAG"})
    end

    it "reads MODRES (TestMODRES)" do
      modres = parse(pdb_line("MODRES", {8 => "2R0L", 13 => "ASN", 17 => "A", 19 => "  74", 25 => "ASN", 30 => "GLYCOSYLATION SITE"}))
        .as(Bio::PDB::Record::MODRES)
      {modres.id_code, modres.res_name, modres.chain_id, modres.seq_num, modres.std_res, modres.comment}
        .should eq({"2R0L", "ASN", "A", 74, "ASN", "GLYCOSYLATION SITE"})
    end
  end

  describe "heterogen section" do
    it "reads HET, HETNAM, HETSYN, and FORMUL (TestHET, TestHETNAM, TestHETSYN, TestFORMUL)" do
      het = fixture_record("2MAG.pdb", "HET").as(Bio::PDB::Record::HET)
      {het.het_id, het.chain_id, het.seq_num, het.i_code, het.num_het_atoms, het.text}.should eq({"NH2", "A", 24, nil, 3, nil})
      hetnam = fixture_record("2MAG.pdb", "HETNAM").as(Bio::PDB::Record::HETNAM)
      {hetnam.het_id, hetnam.text}.should eq({"NH2", "AMINO GROUP"})
      hetsyn = parse(pdb_line("HETSYN", {12 => "EDO", 16 => "ETHYLENE GLYCOL; ETHANEDIOL"})).as(Bio::PDB::Record::HETSYN)
      {hetsyn.het_id, hetsyn.het_synonyms}.should eq({"EDO", ["ETHYLENE GLYCOL", "ETHANEDIOL"]})
      formul = fixture_record("1UBQ.pdb", "FORMUL").as(Bio::PDB::Record::FORMUL)
      {formul.comp_num, formul.het_id, formul.continuation, formul.asterisk, formul.text}.should eq({2, "HOH", nil, "*", "58(H2 O)"})
    end
  end

  describe "secondary structure and connectivity sections" do
    it "reads HELIX and SHEET (TestHELIX, TestSHEET)" do
      helix = fixture_record("1CRN.pdb", "HELIX").as(Bio::PDB::Record::HELIX)
      {helix.ser_num, helix.helix_id, helix.init_res_name, helix.init_chain_id, helix.init_seq_num, helix.init_i_code,
       helix.end_res_name, helix.end_chain_id, helix.end_seq_num, helix.end_i_code, helix.helix_class, helix.comment, helix.length}
        .should eq({1, "H1", "ILE", "A", 7, nil, "PRO", "A", 19, nil, 1, "3/10 CONFORMATION RES 17,19", 13})
      sheet = fixture_record("1CRN.pdb", "SHEET").as(Bio::PDB::Record::SHEET)
      {sheet.strand, sheet.sheet_id, sheet.num_strands, sheet.init_res_name, sheet.end_res_name, sheet.sense, sheet.cur_atom}
        .should eq({1, "S1", 2, "THR", "CYS", 0, nil})
    end

    it "reads TURN (TestTURN)" do
      turn = parse(pdb_line("TURN", {8 => "  1", 12 => "S1A", 16 => "GLY", 20 => "A", 21 => "  10", 27 => "SER", 31 => "A", 32 => "  13",
                                     41 => "TYPE II"})).as(Bio::PDB::Record::TURN)
      {turn.seq, turn.turn_id, turn.init_res_name, turn.init_chain_id, turn.init_seq_num, turn.end_res_name, turn.end_seq_num, turn.comment}
        .should eq({1, "S1A", "GLY", "A", 10, "SER", 13, "TYPE II"})
      Bio::PDB.new(turn.lines[0]).turn("S1A").should eq(turn)
    end

    it "reads SSBOND and LINK (TestSSBOND, TestLINK)" do
      ssbond = fixture_record("1CRN.pdb", "SSBOND").as(Bio::PDB::Record::SSBOND)
      {ssbond.ser_num, ssbond.pep1, ssbond.chain_id1, ssbond.seq_num1, ssbond.i_code1, ssbond.pep2, ssbond.chain_id2,
       ssbond.seq_num2, ssbond.sym1, ssbond.sym2}.should eq({1, "CYS", "A", 3, nil, "CYS", "A", 40, "1555", "1555"})
      link = fixture_record("2MAG.pdb", "LINK").as(Bio::PDB::Record::LINK)
      {link.alt_loc1, link.chain_id1, link.i_code1, link.chain_id2, link.sym2}.should eq({nil, "A", nil, "A", "1555"})
    end

    it "reads HYDBND and SLTBRG (TestHYDBND, TestSLTBRG)" do
      hydbnd = parse(pdb_line("HYDBND", {13 => " O  ", 18 => "PHE", 22 => "A", 23 => "    2", 30 => " H  ", 36 => "A", 37 => "    4",
                                         44 => " N  ", 49 => "ARG", 53 => "A", 54 => "    4"})).as(Bio::PDB::Record::HYDBND)
      {hydbnd.name1, hydbnd.res_name1, hydbnd.chain1, hydbnd.res_seq1, hydbnd.name_h, hydbnd.chain_h, hydbnd.res_seq_h,
       hydbnd.name2, hydbnd.res_name2, hydbnd.chain_id2, hydbnd.res_seq2}.should eq({"O", "PHE", "A", 2, "H", "A", 4, "N", "ARG", "A", 4})
      sltbrg = parse(pdb_line("SLTBRG", {13 => " NZ ", 18 => "LYS", 22 => "A", 23 => "  53", 43 => " OD1", 48 => "ASP", 52 => "A",
                                         53 => "  70"})).as(Bio::PDB::Record::SLTBRG)
      {sltbrg.atom1, sltbrg.res_name1, sltbrg.res_seq1, sltbrg.atom2, sltbrg.res_name2, sltbrg.res_seq2}
        .should eq({"NZ", "LYS", 53, "OD1", "ASP", 70})
    end

    it "reads CISPEP (TestCISPEP)" do
      cispep = parse(pdb_line("CISPEP", {8 => "  1", 12 => "GLY", 16 => "A", 18 => " 116", 26 => "GLY", 30 => "A", 32 => " 117",
                                         44 => "  0", 54 => "18.50"})).as(Bio::PDB::Record::CISPEP)
      {cispep.ser_num, cispep.pep1, cispep.seq_num1, cispep.pep2, cispep.seq_num2, cispep.mod_num, cispep.measure}
        .should eq({1, "GLY", 116, "GLY", 117, 0, 18.5})
    end

    it "reads SITE (TestSITE)" do
      site = fixture_record("2MAG.pdb", "SITE").as(Bio::PDB::Record::SITE)
      {site.seq_num, site.site_id, site.num_res, site.res_name1, site.chain_id1, site.seq1, site.res_name2, site.seq2}
        .should eq({1, "AC1", 1, "SER", "A", 23, nil, nil})
    end
  end

  describe "crystallographic and coordinate transformation section" do
    it "reads CRYST1 (TestCRYST1)" do
      cryst = fixture_record("1CRN.pdb", "CRYST1").as(Bio::PDB::Record::CRYST1)
      {cryst.a, cryst.b, cryst.c, cryst.alpha, cryst.beta, cryst.gamma, cryst.s_group, cryst.z}
        .should eq({40.96, 18.65, 22.52, 90.0, 90.77, 90.0, "P 1 21 1", 2})
    end

    it "reads ORIGX1-3 and SCALE1-3 as types of their own (TestORIGX1, TestSCALE1, TestSCALE2, TestSCALE3)" do
      crambin = pdb_fixture("1CRN.pdb")
      origx = crambin.record("ORIGX1").first.as(Bio::PDB::Record::ORIGX1)
      {origx.on1, origx.on2, origx.on3, origx.tn}.should eq({1.0, 0.0, 0.0, 0.0})
      crambin.record("ORIGX3").first.class.should eq(Bio::PDB::Record::ORIGX3)
      crambin.record("ORIGX3").first.as(Bio::PDB::Record::ORIGX1).on3.should eq(1.0)
      scale = crambin.record("SCALE1").first.as(Bio::PDB::Record::SCALE1)
      {scale.sn1, scale.sn2, scale.sn3, scale.un}.should eq({0.024414, 0.0, 0.000328, 0.0})
      crambin.record("SCALE2").first.should be_a(Bio::PDB::Record::SCALE2)
    end

    it "reads MTRIX1-3 and TVECT (TestMTRIX1, TestMTRIX2, TestMTRIX3, TestTVECT)" do
      mtrix = records(pdb_line("MTRIX1", {8 => "  1", 11 => " -1.000000  0.000000  0.000000", 46 => "   0.00000", 60 => "1"}),
        pdb_line("MTRIX2", {8 => "  1", 11 => "  0.000000  1.000000  0.000000", 46 => "  10.50000"}),
        pdb_line("MTRIX3", {8 => "  1", 11 => "  0.000000  0.000000 -1.000000", 46 => "   0.00000"}))
      mtrix.map(&.class).to_a.should eq([Bio::PDB::Record::MTRIX1, Bio::PDB::Record::MTRIX2, Bio::PDB::Record::MTRIX3])
      first = mtrix[0].as(Bio::PDB::Record::MTRIX1)
      {first.serial, first.mn1, first.mn2, first.mn3, first.vn, first.i_given}.should eq({1, -1.0, 0.0, 0.0, 0.0, 1})
      mtrix[1].as(Bio::PDB::Record::MTRIX1).vn.should eq(10.5)
      tvect = parse(pdb_line("TVECT", {8 => "  1", 11 => "   0.00000   0.00000  28.30000", 41 => "SCREW AXIS"})).as(Bio::PDB::Record::TVECT)
      {tvect.serial, tvect.t1, tvect.t2, tvect.t3, tvect.text}.should eq({1, 0.0, 0.0, 28.3, "SCREW AXIS"})
    end
  end

  describe "coordinate section" do
    it "reads MODEL and ENDMDL (TestMODEL, TestENDMDL)" do
      magainin = pdb_fixture("2MAG.pdb")
      magainin.record("MODEL").map(&.as(Bio::PDB::Record::MODEL).serial).to_a.should eq((1..10).to_a)
      magainin.record("ENDMDL").first.should be_a(Bio::PDB::Record::ENDMDL)
    end

    it "reads ATOM (TestATOM)" do
      atom = Bio::PDB::Record::ATOM.from_line("ATOM      2  CA  ALA A   7      23.849 -34.509  44.904  1.00 27.89      SEG1 C1+")
      {atom.record_name, atom.serial, atom.name, atom.alt_loc, atom.res_name, atom.chain_id, atom.res_seq, atom.i_code}
        .should eq({"ATOM", 2, "CA", nil, "ALA", "A", 7, nil})
      {atom.x, atom.y, atom.z, atom.occupancy, atom.occ, atom.temp_factor, atom.bfac, atom.seg_id, atom.element, atom.charge}
        .should eq({23.849, -34.509, 44.904, 1.0, 1.0, 27.89, 27.89, "SEG1", "C", "1+"})
      atom.xyz.should eq(Bio::PDB::Coordinate.new(23.849, -34.509, 44.904))
      atom.to_a.should eq([23.849, -34.509, 44.904])
      atom.hetatm?.should be_false
      {atom.residue, atom.sigatm, atom.anisou, atom.siguij, atom.ter}.should eq({nil, nil, nil, nil, nil})
      later = Bio::PDB::Record::ATOM.from_line(atom.lines[0].sub("    2  CA", "    9  CA"))
      [later, atom].sort.map(&.serial).should eq([2, 9])
      atom.should_not eq(Bio::PDB::Record::ATOM.from_line(atom.lines[0]))
      atom.to_s.should eq("ATOM      2  CA  ALA A   7      23.849 -34.509  44.904  1.00 27.89      SEG1 C1+\n")
      atom.inspect.should eq(%(#<Bio::PDB::Record::ATOM serial=2 name="CA" res_name="ALA" chain_id="A" res_seq=7 xyz=Coordinate[23.849, -34.509, 44.904]>))
    end

    it "reads a short ATOM line with alternate location and insertion code" do
      atom = Bio::PDB::Record::ATOM.from_line("ATOM     10  CB ASER B  52A      1.000   2.000   3.000")
      {atom.alt_loc, atom.chain_id, atom.res_seq, atom.i_code, atom.occupancy, atom.temp_factor, atom.element}
        .should eq({"A", "B", 52, "A", nil, nil, nil})
      atom.to_s.should eq("ATOM     10  CB ASER B  52A      1.000   2.000   3.000  0.00  0.00              \n")
    end

    it "aligns atom names by element when writing (justify_atomname)" do
      {
        {"CA", "C", "ATOM"} => " CA ", {"CA", "CA", "HETATM"} => "CA  ", {"N", "", "ATOM"} => " N  ",
        {"1HB", "H", "ATOM"} => "1HB ", {"HB1", "H", "ATOM"} => " HB1", {"OXT", "", "ATOM"} => " OXT",
        {"FE", "", "HETATM"} => "FE  ", {"C1", "", "HETATM"} => " C1 ", {"MG", "", "ATOM"} => "MG  ",
        {"HG21", "H", "ATOM"} => "HG21",
      }.each do |(name, element, record), expected|
        line = pdb_line(record, {7 => "    1", 13 => name, 18 => "LIG", 22 => "A", 23 => "   1", 31 => "   0.000   0.000   0.000", 77 => element.rjust(2)})
        Bio::PDB::Record::ATOM.from_line(line).to_s[12, 4].should eq(expected)
      end
    end

    it "reads HETATM (TestHETATM)" do
      hetatm = parse(atom_line(30586, "C1", "EDO", "A", 702, 2.792, 7.449, 67.655, "C", record: "HETATM"))
      hetatm.should be_a(Bio::PDB::Record::HETATM)
      hetatm = hetatm.as(Bio::PDB::Record::HETATM)
      {hetatm.record_name, hetatm.serial, hetatm.res_name, hetatm.res_seq, hetatm.hetatm?}.should eq({"HETATM", 30586, "EDO", 702, true})
    end

    it "reads SIGATM, ANISOU, SIGUIJ, and TER (TestSIGATM, TestANISOU, TestSIGUIJ, TestTER)" do
      sigatm = parse(pdb_line("SIGATM", {7 => "  230", 14 => "N", 18 => "PRO", 22 => "A", 23 => "  15", 31 => "   0.040   0.030   0.030  0.00  0.00",
                                         77 => " N"})).as(Bio::PDB::Record::SIGATM)
      {sigatm.serial, sigatm.name, sigatm.res_seq, sigatm.sig_x, sigatm.sig_y, sigatm.sig_z, sigatm.sig_occ, sigatm.sig_temp, sigatm.element}
        .should eq({230, "N", 15, 0.04, 0.03, 0.03, 0.0, 0.0, "N"})
      anisou = parse(pdb_line("ANISOU", {7 => "  107", 14 => "N", 18 => "GLY", 22 => "A", 23 => "  13",
                                         29 => "   2406   1892   1614    198    519   -328", 77 => " N"})).as(Bio::PDB::Record::ANISOU)
      {anisou.serial, anisou.u11, anisou.u22, anisou.u33, anisou.u12, anisou.u13, anisou.u23}.should eq({107, 2406, 1892, 1614, 198, 519, -328})
      siguij = parse(pdb_line("SIGUIJ", {7 => "  107", 29 => "     10     11     12     13     14     15"})).as(Bio::PDB::Record::SIGUIJ)
      {siguij.sigma_u11, siguij.sigma_u23, siguij.name}.should eq({10, 15, nil})
      ter = fixture_record("1CRN.pdb", "TER").as(Bio::PDB::Record::TER)
      {ter.serial, ter.res_name, ter.chain_id, ter.res_seq, ter.i_code}.should eq({328, "ASN", "A", 46, nil})
    end
  end

  describe "connectivity and bookkeeping sections" do
    it "reads CONECT and MASTER (TestCONECT, TestMASTER)" do
      fixture_record("2MAG.pdb", "CONECT").as(Bio::PDB::Record::CONECT).serial.should eq([348, 357])
      master = fixture_record("1CRN.pdb", "MASTER").as(Bio::PDB::Record::MASTER)
      {master.num_remark, master.num_het, master.num_helix, master.num_sheet, master.num_turn, master.num_site,
       master.num_xform, master.num_coord, master.num_ter, master.num_conect, master.num_seq}
        .should eq({225, 0, 2, 2, 0, 0, 6, 327, 1, 6, 4})
    end

    it "reads END and unknown records (TestEnd, TestDefault)" do
      fixture_record("1CRN.pdb", "END").should be_a(Bio::PDB::Record::End)
      nummdl = fixture_record("2MAG.pdb", "NUMMDL").as(Bio::PDB::Record::Default)
      {nummdl.record_name, nummdl.text}.should eq({"NUMMDL", "10"})
      blank = parse(" ").as(Bio::PDB::Record::Default)
      {blank.record_name, blank.text}.should eq({"", nil})
    end
  end

  it "compares records by type and text" do
    a = parse(pdb_line("TITLE", {11 => "SAME"}))
    a.should eq(parse(pdb_line("TITLE", {11 => "SAME"})))
    a.should_not eq(parse(pdb_line("TITLE", {11 => "OTHER"})))
    a.hash.should eq(parse(pdb_line("TITLE", {11 => "SAME"})).hash)
    a.inspect.should eq(%(#<Bio::PDB::Record::TITLE "TITLE     SAME">))
  end

  it "chooses the record type of a line (get_record_class)" do
    {
      "HEADER    X"                => Bio::PDB::Record::HEADER,
      "JRNL        AUTH   X"       => Bio::PDB::Record::Jrnl::AUTH,
      "JRNL        DOI    X"       => Bio::PDB::Record::Jrnl::Default,
      "REMARK   1  TITL   X"       => Bio::PDB::Record::Remark1::TITL,
      "REMARK   1 REFERENCE 1"     => Bio::PDB::Record::Remark1::EFER,
      "REMARK   2 RESOLUTION. 2.0" => Bio::PDB::Record::Remark2::Default,
      "REMARK 465 MISSING"         => Bio::PDB::Record::RemarkN,
      "REMARK"                     => Bio::PDB::Record::RemarkN,
      "END"                        => Bio::PDB::Record::End,
      "ZZZZZZ"                     => Bio::PDB::Record::Default,
    }.each { |line, klass| Bio::PDB::Record.record_class(line).should eq(klass) }
  end
end
