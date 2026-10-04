require "../spec_helper"

private alias Alignment = Bio::Alignment

# Three rows of unequal length with a leading gap column, an interior all-gap
# column, and trailing gaps.
private def ragged : Alignment
  Alignment.new({"a" => "-CA-TG--", "b" => "-CG-T", "c" => "-TA-TGA"})
end

describe Bio::Alignment do
  describe ".new" do
    it "keeps rows in order and names them from pairs" do
      aln = Alignment.new({"human" => "AC-G", "mouse" => "ACTG"})
      aln.size.should eq(2)
      aln.names.should eq(["human", "mouse"])
      aln.sequences.should eq(["AC-G", "ACTG"])
      aln["mouse"].seq.should eq("ACTG")
      aln[1].name.should eq("mouse")
      aln["rat"]?.should be_nil
      aln.has_name?("human").should be_true
      expect_raises(KeyError, "rat") { aln["rat"] }
      expect_raises(IndexError) { aln[2] }
    end

    it "numbers rows given as a list, counting from each row's index" do
      Alignment.new(["ac", "ag", "at"]).names.should eq(["0", "1", "2"])
      pairs = [{"x", "ac"}, {nil, "ag"}, {"y", "at"}, {nil, "aa"}] of {String?, String}
      Alignment.new(pairs).names.should eq(["x", "1", "y", "3"])
    end

    it "renames a duplicate or clashing name to the next free number" do
      rows = [Alignment::Row.new("x", "ac"), Alignment::Row.new("x", "ag"), Alignment::Row.new("1", "at")]
      Alignment.new(rows).names.should eq(["x", "1", "2"])
      pairs = [{nil, "ac"}, {"0", "ag"}] of {String?, String}
      Alignment.new(pairs).names.should eq(["0", "1"])
    end

    it "accepts every v1 sequence type and records the alphabet it implies" do
      na = Alignment.new([Bio::Sequence::NA.new("ACG T"), Bio::Sequence::NA.new("ac-t")])
      na.sequences.should eq(["acgt", "ac-t"])
      na.alphabet.should eq(Alignment::Alphabet::Nucleotide)

      aa = Alignment.new({"p" => Bio::Sequence::AA.new("mk-v")})
      aa.sequences.should eq(["MK-V"])
      aa.alphabet.should eq(Alignment::Alphabet::Protein)

      mixed = Alignment.new([Bio::Sequence::NA.new("ac"), Bio::Sequence::AA.new("MK")])
      mixed.alphabet.should be_nil
      Alignment.new(["ac"]).alphabet.should be_nil
      Alignment.new(["ac"], alphabet: :protein).alphabet.should eq(Alignment::Alphabet::Protein)
      Alignment.new([Bio::Sequence::NA.new("ac")], alphabet: :protein).alphabet.should eq(Alignment::Alphabet::Protein)
    end

    it "names a Bio::Sequence by its definition, then its entry ID, then its index" do
      rows = [
        Bio::Sequence.new("AC", entry_id: "id1", definition: "id1 first record"),
        Bio::Sequence.new("AG", entry_id: "id2"),
        Bio::Sequence.new("AT", definition: ""),
      ]
      Alignment.new(rows).names.should eq(["id1 first record", "id2", "2"])
      Alignment.new({nil => rows[1], "own" => rows[0]}).names.should eq(["id2", "own"])
    end

    it "builds an empty alignment" do
      aln = Alignment.new([] of String)
      aln.size.should eq(0)
      aln.length.should eq(0)
      aln.aligned?.should be_true
      aln.consensus_string.should eq("")
      aln.match_line.should eq("")
      aln.sites.should be_empty
      aln.strip.should eq(aln)
    end

    it "rejects residues outside printable ASCII" do
      expect_raises(ArgumentError) { Alignment.new(["ac g"]) }
      expect_raises(ArgumentError) { Alignment.new(["ac\n"]) }
      expect_raises(ArgumentError) { Alignment.new(["acé"]) }
      expect_raises(ArgumentError) { Alignment::Row.new("x", "a\tc") }
    end

    it "rejects a gap_char that is not a gap and a missing_char outside printable ASCII" do
      expect_raises(ArgumentError) { Alignment.new(["ac"], gap_char: 'n') }
      expect_raises(ArgumentError) { Alignment.new(["ac"], gap_char: '*', gap_symbols: "-") }
      expect_raises(ArgumentError) { Alignment.new(["ac"], missing_char: ' ') }
      expect_raises(ArgumentError) { Alignment.new(["ac"], gap_symbols: "-x") }
      Alignment.new(["ac"], gap_char: '.', gap_symbols: ".").gap_char.should eq('.')
    end

    it "copies rather than shares the caller's list" do
      rows = [Alignment::Row.new("x", "ac")]
      aln = Alignment.new(rows)
      rows << Alignment::Row.new("y", "ag")
      aln.size.should eq(1)
      aln.rows.read_only?.should be_true
    end
  end

  describe "equality" do
    it "compares rows and settings" do
      Alignment.new(["ac", "ag"]).should eq(Alignment.new(["ac", "ag"]))
      Alignment.new(["ac", "ag"]).hash.should eq(Alignment.new(["ac", "ag"]).hash)
      Alignment.new(["ac", "ag"]).should_not eq(Alignment.new(["ac", "at"]))
      Alignment.new({"x" => "ac"}).should_not eq(Alignment.new({"y" => "ac"}))
      Alignment.new(["ac"]).should_not eq(Alignment.new(["ac"], gap_char: '.'))
      Alignment.new(["ac"]).should_not eq(Alignment.new(["ac"], alphabet: :nucleotide))
    end
  end

  describe "lengths" do
    it "is as long as its longest row and reads past shorter rows as gap_char" do
      aln = ragged
      aln.length.should eq(8)
      aln.lengths.should eq([8, 5, 7])
      aln.aligned?.should be_false
      aln.site(5).to_s.should eq("G-G")
      aln.site(7).to_s.should eq("---")
      aln.normalize.sequences.should eq(["-CA-TG--", "-CG-T---", "-TA-TGA-"])
      aln.normalize.aligned?.should be_true
      aln.normalize.normalize.should eq(aln.normalize)
    end

    it "pads with the alignment's own gap_char" do
      Alignment.new(["ac", "a"], gap_char: '.').normalize.sequences.should eq(["ac", "a."])
    end

    it "handles rows that are empty" do
      aln = Alignment.new(["", "ac", ""])
      aln.length.should eq(2)
      aln.site(0).to_s.should eq("-a-")
      Alignment.new(["", ""]).length.should eq(0)
    end
  end

  describe "sites" do
    it "reads columns by position, negative from the end" do
      aln = ragged
      aln.site(1).to_s.should eq("CCT")
      aln.site(-1).to_s.should eq("---")
      expect_raises(IndexError) { aln.site(8) }
      expect_raises(IndexError) { aln.site(-9) }
      aln.sites.map(&.to_s).should eq(["---", "CCT", "AGA", "---", "TTT", "G-G", "--A", "---"])
      aln.collect_each_site(&.to_s).should eq(aln.sites.map(&.to_s))
    end

    it "steps through columns either way" do
      aln = Alignment.new(["acgtac", "tgcatg"])
      visited = [] of String
      aln.each_site_step(1, 5, 2) { |site| visited << site.to_s }
      visited.should eq(["cg", "ta", "cg"])
      visited.clear
      aln.each_site_step(5, 0, -3) { |site| visited << site.to_s }
      visited.should eq(["cg", "gc"])
      expect_raises(ArgumentError) { aln.each_site_step(0, 1, 0) { } }
      expect_raises(IndexError) { aln.each_site_step(0, 6) { } }
    end

    it "shares the alignment's gap symbols" do
      aln = Alignment.new(["a*", "a-"], gap_symbols: "-")
      aln.site(1).has_gap?.should be_true
      aln.site(1).remove_gaps.to_s.should eq("*")
    end
  end

  describe "slicing" do
    it "takes columns, giving shorter rows the part they have" do
      aln = ragged
      aln.slice(4, 3).sequences.should eq(["TG-", "T", "TGA"])
      aln.slice(5, 10).sequences.should eq(["G--", "", "GA"])
      aln.slice(8, 1).sequences.should eq(["", "", ""])
      aln.slice(-2, 2).sequences.should eq(["--", "", "A"])
      aln.slice(1..2).sequences.should eq(["CA", "CG", "TA"])
      aln.slice(6..).sequences.should eq(["--", "", "A"])
      aln.slice(2, 0).sequences.should eq(["", "", ""])
      aln.slice(1, 2).names.should eq(aln.names)
      expect_raises(IndexError) { aln.slice(9, 1) }
      expect_raises(ArgumentError) { aln.slice(0, -1) }
      expect_raises(IndexError) { aln.slice(9..) }
    end

    it "takes one-based closed ranges with #subseq" do
      aln = ragged
      aln.subseq(2, 3).sequences.should eq(["CA", "CG", "TA"])
      aln.subseq(7).sequences.should eq(["--", "", "A"])
      aln.subseq(3, 2).sequences.should eq(["", "", ""])
      expect_raises(ArgumentError) { aln.subseq(0, 2) }
      expect_raises(IndexError) { aln.subseq(2, 9) }
    end

    it "yields windows and returns the rest" do
      aln = Alignment.new(["acgtacgt", "tgcatgca"])
      windows = [] of Array(String)
      rest = aln.each_window(3, 2) { |window| windows << window.sequences }
      windows.should eq([["acg", "tgc"], ["gta", "cat"], ["acg", "tgc"]])
      rest.sequences.should eq(["t", "a"])
      aln.each_window(9) { fail "no window fits" }.should eq(aln)
      expect_raises(ArgumentError) { aln.each_window(0) { } }
      expect_raises(ArgumentError) { aln.each_window(2, 0) { } }
    end
  end

  describe "gap removal and trimming" do
    it "removes every gap symbol" do
      ragged.remove_all_gaps.sequences.should eq(["CATG", "CGT", "TATGA"])
      Alignment.new(["a.c?g*t~"]).remove_all_gaps.sequences.should eq(["acgt"])
      Alignment.new(["a.c-"], gap_symbols: "-").remove_all_gaps.sequences.should eq(["a.c"])
      Alignment.new(["---"]).remove_all_gaps.sequences.should eq([""])
    end

    it "strips all-gap columns at either end, treating short rows as gaps" do
      aln = ragged
      aln.lstrip.sequences.should eq(["CA-TG--", "CG-T", "TA-TGA"])
      aln.rstrip.sequences.should eq(["-CA-TG-", "-CG-T", "-TA-TGA"])
      aln.strip.sequences.should eq(["CA-TG-", "CG-T", "TA-TGA"])
    end

    it "keeps interior all-gap columns and leaves nothing to strip unchanged" do
      aln = Alignment.new(["a-c", "g-t"])
      aln.strip.should eq(aln)
      aln.strip.sequences.should eq(["a-c", "g-t"])
    end

    it "strips an alignment of only gaps to empty rows" do
      aln = Alignment.new(["--", "-"])
      aln.lstrip.sequences.should eq(["", ""])
      aln.rstrip.sequences.should eq(["", ""])
      aln.strip.length.should eq(0)
    end
  end

  describe "#convert_match and #convert_unmatch" do
    it "marks residues equal to the first row's and restores them" do
      aln = Alignment.new(["gattaca", "gcttaga", "g-ttac", "GATTACA"])
      matched = aln.convert_match
      matched.sequences.should eq(["gattaca", ".c...g.", ".-....", "GATTACA"])
      matched.convert_unmatch.should eq(aln)
    end

    it "never marks a gap in the first row and keeps residues past its end" do
      aln = Alignment.new(["a-c", "a-cgt"])
      aln.convert_match.sequences.should eq(["a-c", ".-.gt"])
      Alignment.new(["ac", "..."]).convert_unmatch.sequences.should eq(["ac", "ac."])
    end

    it "takes another mark" do
      aln = Alignment.new(["acgt", "aggt"])
      aln.convert_match('=').sequences.should eq(["acgt", "=g=="])
      aln.convert_match('=').convert_unmatch('=').should eq(aln)
      expect_raises(ArgumentError) { aln.convert_match(' ') }
      expect_raises(ArgumentError) { aln.convert_unmatch('\n') }
    end

    it "leaves one row or none unchanged" do
      Alignment.new(["ac"]).convert_match.sequences.should eq(["ac"])
      Alignment.new([] of String).convert_unmatch.size.should eq(0)
    end
  end

  describe "#concat" do
    it "joins rows with the same name" do
      left = Alignment.new({"a" => "ac", "b" => "ag", "c" => "at"})
      right = Alignment.new({"c" => "TT", "a" => "GG", "z" => "CC"})
      left.concat(right).sequences.should eq(["acGG", "ag", "atTT"])
    end

    it "joins sequences by position and appends a suffix to every row" do
      aln = Alignment.new(["aaa", "c", "gg"])
      aln.concat(["t", "tt"]).sequences.should eq(["aaat", "ctt", "gg"])
      aln.concat(["t", "t", "t", "t"]).sequences.should eq(["aaat", "ct", "ggt"])
      aln.concat("--").sequences.should eq(["aaa--", "c--", "gg--"])
      expect_raises(ArgumentError) { aln.concat(" ") }
    end
  end

  describe "#map_sequences and #copy_with" do
    it "keeps names and settings" do
      aln = Alignment.new({"x" => "at-g"}, gap_char: '.', gap_symbols: ".-")
      mapped = aln.map_sequences(&.seq.tr("t", "u"))
      mapped.sequences.should eq(["au-g"])
      mapped.names.should eq(["x"])
      mapped.gap_char.should eq('.')
      mapped.gap_symbols.should eq(".-")
      aln.copy_with(aln.rows.to_a.reverse + aln.rows.to_a).names.should eq(["x", "1"])
      aln.copy_with(alphabet: :nucleotide).alphabet.should eq(Alignment::Alphabet::Nucleotide)
    end
  end

  describe "consensus" do
    it "gives the residue held by enough rows, or missing_char" do
      aln = Alignment.new(["gctaccgt", "gcaaccgg"])
      aln.consensus_string.should eq("gc?accg?")
      aln.consensus_string(0.5).should eq("gctaccgt")
      aln.consensus(0.5).should eq(aln.consensus_string(0.5))
      aln.consensus_string(missing_char: '#').should eq("gc#accg#")
      Alignment.new(["ac"], missing_char: '!').consensus_string.should eq("ac")
      Alignment.new(["ac", "gt"], missing_char: '!').consensus_string.should eq("!!")
      expect_raises(ArgumentError) { aln.consensus_string(2.0) }
    end

    it "handles gaps by mode, including all-gap columns" do
      aln = Alignment.new(["c-g-t", "ccg-a", "ccg-"])
      aln.consensus_string(0.5).should eq("ccg-?")
      aln.consensus_string(0.5, gap_mode: :count).should eq("ccg-?")
      aln.consensus_string(0.5, gap_mode: :propagate).should eq("c-g--")
      aln.consensus_string(0.5, gap_mode: :ignore).should eq("ccg-t")
      aln.consensus_string(1.0, gap_mode: :ignore).should eq("ccg-?")
    end

    it "gives the IUPAC code of each column" do
      aln = Alignment.new([Bio::Sequence::NA.new("gauc-cn"), Bio::Sequence::NA.new("gtcc-gx")])
      aln.consensus_iupac.should eq("gwyc?s?")
      aln.consensus_iupac(gap_mode: :propagate).should eq("gwyc-s?")
      aln.consensus_iupac(gap_mode: :ignore, missing_char: '*').should eq("gwyc-s*")
      Alignment.new(["a-", "ac"]).consensus_iupac.should eq("a?")
      Alignment.new(["a-", "ac"]).consensus_iupac(gap_mode: :ignore).should eq("ac")
    end

    it "yields each column to a custom rule" do
      aln = Alignment.new(["ab", "a-"])
      aln.consensus_each_site(&.[0].upcase).should eq("AB")
      aln.consensus_each_site(gap_mode: :propagate) { nil }.should eq("?-")
    end
  end

  describe "match lines" do
    it "marks protein columns by conservation group" do
      aln = Alignment.new(["MILW-T", "MVFW-S", "MLLY-A"])
      aln.match_line_amino.should eq("*::: :")
      aln.match_line.should eq(aln.match_line_amino)
    end

    it "marks nucleotide columns by identity" do
      aln = Alignment.new(["acgt", "acct", "ac-t"])
      aln.match_line_nuc.should eq("** *")
      aln.match_line(type: :nucleotide).should eq("** *")
      aln.match_line(type: :protein, mismatch_char: '_').should eq("**_*")
    end

    it "chooses by alphabet, then by the letters present" do
      Alignment.new(["acgt", "aggt"]).guess_alphabet.should eq(Alignment::Alphabet::Nucleotide)
      Alignment.new(["MKVq"]).guess_alphabet.should eq(Alignment::Alphabet::Protein)
      Alignment.new(["ST", "AA"]).match_line.should eq("  ")
      Alignment.new(["ST", "AA"], alphabet: :protein).match_line.should eq("::")
      Alignment.new([Bio::Sequence::NA.new("sa"), Bio::Sequence::NA.new("ta")]).match_line.should eq(" *")
    end

    it "gives no marks to all-gap and padded columns" do
      Alignment.new(["M--", "M-"]).match_line.should eq("*  ")
    end
  end

  describe "conversion" do
    it "returns rows as Bio::Sequence records" do
      records = Alignment.new({"x" => "ac-g"}).to_biosequences
      records.map(&.seq).should eq(["ac-g"])
      records.map(&.entry_id).should eq(["x"])
      Alignment.new({"x" => "ac"}).inspect.should eq("#<Bio::Alignment 1 rows, 2 columns>")
      Alignment::Row.new("x", "ac").inspect.should eq(%(#<Bio::Alignment::Row "x" "ac">))
    end
  end
end
