require "../../spec_helper"

# spec/fixtures/clustalw/bioruby holds BioRuby's two ClustalW alignments
# (see LICENSES/provenance.md); spec/fixtures/alignment_tools holds original
# alignments in the layouts MAFFT, MUSCLE, and T-Coffee write.

private def tool_fixture(name : String) : String
  File.read(fixture_path("alignment_tools", name))
end

private EXAMPLE1_SEQ0 = "-MKNTLLKLGVCVSLLGITPFVSTISSVQAERTVEHKVIKNETGTISISQLNKNVWVHTELGYFSG-EAVPSNGLVLNTSKGLVLVDSSWDDKLTKELIEMVEKKFKKRVTDVIITHAHADRIGGMKTLKERGIKAHSTALTAELAKKNG--------------------YEEPLGDLQSVTNLKFGN----MKVETFYPGKGHTEDNIVVWLPQYQILAGGCLVKSASSKDLGNVADAYVNEWSTSIENVLKRYGNINLVVPGHGEVGDR-----GLLLHTLDLLK---------------------------------------------------------------------"

describe Bio::ClustalW::Report do
  describe "test_report.rb" do
    report = Bio::ClustalW::Report.open(fixture_path("clustalw", "bioruby", "example1.aln"))
    seqnos = Bio::ClustalW::Report.open(fixture_path("clustalw", "bioruby", "example1-seqnos.aln"))

    it "reads the header (test_header)" do
      report.header.should eq("CLUSTAL 2.0.9 multiple sequence alignment")
    end

    it "reads each sequence (test_sequence0, test_sequence1)" do
      first = report.get_sequence(0)
      {first.definition, first.entry_id}.should eq({"query", "query"})
      first.seq.should eq(EXAMPLE1_SEQ0)
      report.get_sequence(1).definition.should eq("gi|115023|sp|P10425|")
      report.get_sequence(1).seq.should start_with("MKKNTLLKVGLCVSLLGTTQFVSTISSVQASQKVEQIVIKNETGTISISQLNKNVWVHTELGYFNG-EAVPSNG")
      report.alignment.names.should eq(["query", "gi|115023|sp|P10425|", "gi|115030|sp|P25910|", "gi|2984094", "gi|282554|pir||S25844"])
    end

    it "gives the alignment's consensus (test_alignment)" do
      report.alignment.consensus_string[60..120].should eq("???????????SN?????????????D??????????L??????????????????H?H?D")
    end

    it "joins the conservation lines (test_match_line)" do
      report.match_line.should start_with("                                              .: :    *:   .     .     **. .   ..   ::*:       . * : : .        .: .* * *   *   :   * .  :     .     .                       *   :")
      report.match_line.size.should eq(report.alignment.length)
    end

    it "reads the alphabet given or guesses it (TestClustalWReportWith2ndArgument)" do
      report.alignment.alphabet.should eq(Bio::Alignment::Alphabet::Protein)
      text = File.read(fixture_path("clustalw", "bioruby", "example1.aln"))
      Bio::ClustalW::Report.new(text, alphabet: :nucleotide).alignment.alphabet.should eq(Bio::Alignment::Alphabet::Nucleotide)
    end

    it "reads -seqnos=on output to the same alignment, checking the counts (TestClustalWReportSeqnos)" do
      seqnos.alignment.should eq(report.alignment)
      seqnos.match_line.should eq(report.match_line)
    end
  end

  describe "other programs' ClustalW output" do
    it "reads T-Coffee's header and conservation line" do
      report = Bio::ClustalW::Report.new(tool_fixture("tcoffee.aln"))
      report.header.should start_with("CLUSTAL FORMAT for T-COFFEE")
      report.alignment.to_a.map(&.seq).should eq(["MKVLAAGIV-ALLLAAG", "MKVIAAG-VSALLLAAG", "MKVLAAGIVSALL-AAG"])
      report.match_line.should eq("***:***  .***.***")
    end

    it "reads MUSCLE's header and a block without a conservation line" do
      report = Bio::ClustalW::Report.new(tool_fixture("muscle.aln"))
      report.header.should eq("MUSCLE (3.8) multiple sequence alignment")
      report.alignment.names.should eq(["seqA", "seqB", "seqC"])
      report.alignment["seqC"].seq.should eq("MKVLAAGIVSALL-AAG")
      report.match_line.should eq("***:***  ." + " " * 7)
    end
  end

  describe "boundaries" do
    base = "CLUSTAL W (1.83) multiple sequence alignment\n\na    AC-GT 4\nb    ACAGT 5\n     ** **\n\na    TT 6\nb    T- 6\n     * \n"

    it "reads a minimal alignment with counts and a short conservation line" do
      report = Bio::ClustalW::Report.new(base)
      report.alignment.to_a.map(&.seq).should eq(["AC-GTTT", "ACAGTT-"])
      report.match_line.should eq("** *** ")
      report.alignment.alphabet.should eq(Bio::Alignment::Alphabet::Nucleotide)
    end

    it "raises with the line for malformed alignments" do
      expect_raises(Bio::ParseError, /Empty ClustalW alignment/) { Bio::ClustalW::Report.new("\n\n") }
      expect_raises(Bio::ParseError, /Expected a CLUSTAL header.*line 1/) { Bio::ClustalW::Report.new(">a\nACGT\n") }
      expect_raises(Bio::ParseError, /without sequences/) { Bio::ClustalW::Report.new("CLUSTAL W\n\n") }
      error = expect_raises(Bio::ParseError, /Block 2 lists a, c, not a, b/) { Bio::ClustalW::Report.new(base.sub("b    T- 6", "c    T- 6")) }
      error.line_number.should eq(8)
      expect_raises(Bio::ParseError, /Row b has 4 columns, not 5/) { Bio::ClustalW::Report.new(base.sub("ACAGT 5", "ACAG 4")) }
      expect_raises(Bio::ParseError, /Row a ends at residue 4, not 5/) { Bio::ClustalW::Report.new(base.sub("AC-GT 4", "ACTGT 4")) }
      expect_raises(Bio::ParseError, /Invalid conservation line/) { Bio::ClustalW::Report.new(base.sub("     ** **", "     ** x*")) }
      expect_raises(Bio::ParseError, /Expected a sequence row/) { Bio::ClustalW::Report.new(base.sub("a    TT 6", "a    T T x")) }
    end
  end
end

describe Bio::Alignment::MultiFastaFormat do
  describe "mafft/test_report.rb" do
    na = Bio::Alignment::MultiFastaFormat.new(">naseq1\nTAGATTTCGA\nATTTCT\n>naseq2\nTAGATT-CGA\nATCTAG\n>naseq3\nTAG--TTCGAATCTAG\n")
    aa = Bio::Alignment::MultiFastaFormat.new(">aaseq1 first\nMVHWTAEEK\n>aaseq2\nMLTAEEKAA\n>aaseq3\nMVHLTDAEK\n>aaseq4\nMVHLTDAEK\n")

    it "reads the alignment (test_alignment)" do
      {na.alignment.length, aa.alignment.length}.should eq({16, 9})
    end

    it "reads the entries (test_entries)" do
      {na.size, aa.size}.should eq({3, 4})
      aa.entries.first.should eq({"aaseq1 first", "MVHWTAEEK"})
    end

    it "guesses the alphabet (test_determine_seq_method)" do
      na.alignment.alphabet.should eq(Bio::Alignment::Alphabet::Nucleotide)
      aa.alignment.alphabet.should eq(Bio::Alignment::Alphabet::Protein)
      Bio::Alignment::MultiFastaFormat.new(">a\nACGT\n", alphabet: :protein).alignment.alphabet.should eq(Bio::Alignment::Alphabet::Protein)
    end
  end

  it "reads MAFFT output as Bio::MAFFT::Report" do
    report = Bio::MAFFT::Report.new(tool_fixture("aligned.fa"))
    report.alignment.names.should eq(["seqA invented protein A", "seqB", "seqC"])
    report.alignment.aligned?.should be_true
  end

  it "rejects text that is not aligned FASTA" do
    expect_raises(Bio::ParseError, /No FASTA entries/) { Bio::Alignment::MultiFastaFormat.new("\n") }
    expect_raises(Bio::ParseError, /Text before the first '>' entry.*line 1/) { Bio::Alignment::MultiFastaFormat.new("ACGT\n>a\nAC\n") }
    expect_raises(Bio::ParseError, /Entry without a name.*line 2/) { Bio::Alignment::MultiFastaFormat.new(">a\n>\nAC\n") }
    expect_raises(Bio::ParseError, /Invalid residue/) { Bio::Alignment::MultiFastaFormat.new(">a\nACé\n") }
  end
end
