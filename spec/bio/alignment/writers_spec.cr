require "../../spec_helper"

private alias Alignment = Bio::Alignment

# The alignments of spec/fixtures/alignment: invented sequences, written by
# these writers and checked byte for byte against BioRuby 2.0.6 (only the
# MSF `!!` header prefix differs; see LICENSES/coverage.md).
private PROTEIN = Alignment.new([
  {"sp|Q0X001|DEMO_HUMAN Demo protein", Bio::Sequence::AA.new("MGCLPKTHFSFPYNHHFIGKPKHFIDFQQI-CIKPNKKIMAIYMWGFLVYQEHFNLRVNAHCYWWMTLTMWP")},
  {"sp|Q0X002|DEMO_MOUSE Demo protein", Bio::Sequence::AA.new("MGCLPKTHSSN--NHHMIGPPKHFIDFQTINCIKMNKKYMAAEQWGFSVYKE-FNLYVNAHCYFDM")},
  {"sp|Q0X003|DEMO_DANRE Demo protein", Bio::Sequence::AA.new("MGCLMKTHFSFPYTHHEYIKPRHFIDFQQI-CIKPNMDYAADYKWQFLVTQEHFNLYVYA----WFTLTMWP")},
])

private DNA = Alignment.new([
  {"seqA", Bio::Sequence::NA.new("---aaggataattttttgtcgacaaacgtccgtcttgcgtatggcacctttccggtattgctac")},
  {"seqB", Bio::Sequence::NA.new("ttaaaagctaattttttgtc--caaacgtccgtcttgcgcatggcacctttccggtattgctac")},
  {"seq C", Bio::Sequence::NA.new("ttgaaggattattgtatgtc--cctacgtccggctacagtatggcacctttccggcattgc---")},
])

private TIME = Time.utc(2026, 10, 4, 12, 30)

private GOLDEN = {
  "clustal"        => Alignment::ClustalFormatter.new,
  "clustal_seqnos" => Alignment::ClustalFormatter.new(seqnos: true, letter_case: :upper),
  "fasta"          => Alignment::FastaFormatter.new,
  "fasta_30"       => Alignment::FastaFormatter.new(width: 30, avoid_same_name: true),
  "phylip"         => Alignment::PhylipFormatter.new,
  "phylip_25"      => Alignment::PhylipFormatter.new(width: 25),
  "phylipnon"      => Alignment::PhylipFormatter.new(interleaved: false),
  "molphy"         => Alignment::MolphyFormatter.new,
  "molphy_30"      => Alignment::MolphyFormatter.new(width: 30, replace_space: true, split: false),
  "msf"            => Alignment::MsfFormatter.new(entry_id: "demo.msf", time: TIME),
}

# Rows read back from writer output: names and residues, in order.
private record Parsed, names : Array(String), sequences : Array(String)

# Minimal readers written from each format's description, independent of the
# writers, that reject anything out of place.

private def parse_clustal(text : String) : Parsed
  blocks = text.split(/\n\n+/)
  blocks.shift.should start_with("CLUSTAL")
  names = [] of String
  sequences = [] of String
  blocks.each_with_index do |block, index|
    lines = block.lines
    marks = lines.pop
    marks.should start_with(" ")
    lines.each_with_index do |line, row|
      fields = line.split
      (2..3).should contain(fields.size)
      if index == 0
        names << fields[0]
        sequences << fields[1]
      else
        fields[0].should eq(names[row])
        sequences[row] += fields[1]
      end
    end
    lines.size.should eq(names.size)
  end
  Parsed.new(names, sequences)
end

private def parse_phylip(text : String, interleaved : Bool) : Parsed
  lines = text.lines
  count, length = lines.shift.split.map(&.to_i)
  names = [] of String
  sequences = [] of String
  if interleaved
    count.times do
      line = lines.shift
      names << line[0, 10]
      sequences << line[10..].delete(' ')
    end
    until lines.empty?
      lines.shift.should eq("")
      count.times do |row|
        line = lines.shift
        line[0, 10].should eq(" " * 10)
        sequences[row] += line[10..].delete(' ')
      end
    end
  else
    count.times do
      line = lines.shift
      names << line[0, 10]
      seq = line[10..].delete(' ')
      while seq.size < length
        line = lines.shift
        line[0, 10].should eq(" " * 10)
        seq += line[10..].delete(' ')
      end
      sequences << seq
    end
    lines.should be_empty
  end
  sequences.each(&.size.should(eq(length)))
  Parsed.new(names.map(&.rstrip), sequences)
end

private def parse_molphy(text : String) : Parsed
  lines = text.lines
  count, length = lines.shift.split.map(&.to_i)
  names = [] of String
  sequences = [] of String
  count.times do
    names << lines.shift
    seq = ""
    while seq.size < length
      seq += lines.shift
    end
    seq.size.should eq(length)
    sequences << seq
  end
  lines.should be_empty
  Parsed.new(names, sequences)
end

private def parse_msf(text : String) : Parsed
  header, body = text.split("\n//\n", 2)
  header.should match(/\A!!(NA|AA)_MULTIPLE_ALIGNMENT 1\.0\n/)
  match = header.match!(/ MSF: (\d+)  Type: ([NP])  .*  Check: (\d+) \.\.\n/)
  length = match[1].to_i
  declared = header.lines.compact_map(&.match(/\A Name: (\S+) +Len: (\d+)  Check: (\d+)  Weight: 1\.00\z/))
    .map { |row| {row[1], row[2].to_i, row[3].to_i} }
  names = declared.map(&.[0])
  sequences = Hash(String, String).new("")
  body.each_line do |line|
    next if line.empty? || line.matches?(/\A +\d+( +\d+)?\z/)
    name, chunk = line.split
    names.should contain(name)
    sequences[name] += chunk
  end
  declared.each do |(name, row_length, check)|
    row_length.should eq(length)
    sequences[name].size.should eq(length)
    Alignment::MsfFormatter.checksum(sequences[name]).should eq(check)
  end
  match[3].to_i.should eq(declared.sum(&.[2]) % 10000)
  Parsed.new(names, names.map { |name| sequences[name] })
end

private def parse_fasta(text : String) : Parsed
  records = Bio::Fasta::Reader.new(IO::Memory.new(text)).to_a
  Parsed.new(records.map { |record| record.definition || "" }, records.map(&.seq))
end

# Random alignments with ragged rows, every gap symbol, both cases, and names
# that stay unique in ten characters.
private def random_alignment(random : Random, rows : Int32, columns : Int32) : Alignment
  symbols = "ACGTacgtMKVLW-.~?*"
  Alignment.new(Array.new(rows) do |row|
    length = random.rand(1..columns)
    {"r#{row}_#{random.hex(3)}", String.new(Bytes.new(length) { symbols.byte_at(random.rand(symbols.bytesize)) })}
  end)
end

describe "Bio::Alignment writers" do
  it "registers every format when bio-crystal is loaded" do
    Alignment::Format.names.should eq(["clustal", "fasta", "phylip", "phylipnon", "msf", "molphy"])
    PROTEIN.list_output_formats.should eq(Alignment::Format.names)
    Alignment::Format.registered?("CLUSTAL").should be_true
    Alignment::Format[:msf].should be_a(Alignment::MsfFormatter)
    Alignment::Format["phylipnon"].as(Alignment::PhylipFormatter).interleaved?.should be_false
    error = expect_raises(Bio::UnknownFormatError) { PROTEIN.output(:stockholm) }
    error.name.should eq("stockholm")
    error.known.should contain("clustal")
    expect_raises(ArgumentError) { Alignment::Format.register("", Alignment::FastaFormatter.new) }
  end

  it "writes to an IO by name or by formatter" do
    by_name = IO::Memory.new
    PROTEIN.output(by_name, :fasta)
    by_formatter = IO::Memory.new
    PROTEIN.output(by_formatter, Alignment::FastaFormatter.new)
    by_name.to_s.should eq(PROTEIN.output(:fasta))
    by_formatter.to_s.should eq(PROTEIN.output("FASTA"))
  end

  describe "output matching BioRuby" do
    {"protein" => PROTEIN, "dna" => DNA}.each do |group, alignment|
      GOLDEN.each do |name, formatter|
        it "writes #{group} #{name}" do
          alignment.output(formatter).should eq(File.read(fixture_path("alignment", "#{group}_#{name}.txt")))
        end
      end
    end
  end

  describe "parseable output" do
    {"protein" => PROTEIN, "dna" => DNA}.each do |group, alignment|
      it "reads back #{group} from every format" do
        written = alignment.formatted_sequences('-', nil)
        parse_clustal(alignment.output(:clustal)).sequences.should eq(written)
        parse_phylip(alignment.output(:phylip), true).sequences.should eq(written)
        parse_phylip(alignment.output(:phylipnon), false).sequences.should eq(written)
        parse_molphy(alignment.output(:molphy)).sequences.should eq(written)
        parse_msf(alignment.output(:msf)).sequences.map(&.tr(".~", "--")).should eq(written.map(&.upcase))
        parse_fasta(alignment.output(:fasta)).sequences.should eq(alignment.sequences)
      end
    end

    it "reads back random ragged alignments from every format and option set" do
      random = Random.new(42)
      formats = {
        "clustal"   => ->(text : String) { parse_clustal(text) },
        "phylip"    => ->(text : String) { parse_phylip(text, true) },
        "phylipnon" => ->(text : String) { parse_phylip(text, false) },
        "molphy"    => ->(text : String) { parse_molphy(text) },
      }
      200.times do
        aln = random_alignment(random, random.rand(1..7), random.rand(1..130))
        written = aln.formatted_sequences('-', nil)
        formats.each do |name, parse|
          parsed = parse.call(aln.output(name))
          parsed.sequences.should eq(written), "#{name} of #{aln.sequences}"
          parsed.names.should eq(aln.names.map { |row| name.starts_with?("phylip") ? row[0, 10] : row })
        end
        parse_msf(aln.output(:msf)).names.should eq(aln.names)
        dashed = aln.map(&.seq.gsub { |char| aln.gap?(char) ? '-' : char })
        parse_fasta(aln.output(Alignment::FastaFormatter.new(gap_char: '-'))).sequences.should eq(dashed)
        widths = {random.rand(10..80), random.rand(1..80)}
        parse_phylip(aln.output(Alignment::PhylipFormatter.new(width: widths[0])), true).sequences.should eq(written)
        parse_molphy(aln.output(Alignment::MolphyFormatter.new(width: widths[1]))).sequences.should eq(written)
        parse_fasta(aln.output(Alignment::FastaFormatter.new(width: widths[1], gap_char: '-'))).sequences.should eq(dashed)
      end
    end
  end

  describe "alignments the formats cannot hold" do
    it "raises before writing for no rows or no columns, except in FASTA" do
      {Alignment.new([] of String), Alignment.new(["", ""])}.each do |aln|
        {:clustal, :phylip, :phylipnon, :molphy, :msf}.each do |format|
          io = IO::Memory.new
          expect_raises(ArgumentError) { aln.output(io, format) }
          io.size.should eq(0)
        end
      end
      Alignment.new([] of String).output(:fasta).should eq("")
      Alignment.new({"a" => "", "b" => "ac"}).output(:fasta).should eq(">a\n>b\nac\n")
    end

    it "writes all-gap columns and all-gap rows" do
      aln = Alignment.new({"a" => "a--c", "b" => "----"})
      parse_clustal(aln.output(:clustal)).sequences.should eq(["a--c", "----"])
      aln.output(:clustal).lines[5].should eq(" " * 16 + "    ")
      parse_msf(aln.output(:msf)).sequences.should eq(["A..C", "~~~~"])
      parse_phylip(aln.output(:phylip), true).sequences.should eq(["a--c", "----"])
    end
  end

  describe Bio::Alignment::ClustalFormatter do
    it "widens the name field for names over 10 characters" do
      short = Alignment.new({"tenletters" => "ac", "x" => "ac"}).output(:clustal)
      short.lines[3].should eq("tenletters      ac")
      long = Alignment.new({"elevenchars" => "ac", "x" => "ac"}).output(:clustal)
      long.lines[3].should eq("elevenchars" + " " * 19 + "      ac")
      Alignment.new({"n" * 40 => "ac"}).output(:clustal).lines[3].should eq("n" * 30 + "      ac")
    end

    it "takes a conservation line, an alphabet, a gap symbol, and a case" do
      aln = Alignment.new({"a" => "ST.a", "b" => "AA~a"})
      aln.output(Alignment::ClustalFormatter.new(match_line: "1234")).lines[5].should eq(" " * 16 + "1234")
      aln.output(Alignment::ClustalFormatter.new(type: :protein)).lines[5].should eq(" " * 16 + ":: *")
      aln.output(Alignment::ClustalFormatter.new(gap_char: '.', letter_case: :lower)).lines[3].should eq("a" + " " * 15 + "st.a")
      expect_raises(ArgumentError) { aln.output(Alignment::ClustalFormatter.new(match_line: "12")) }
      expect_raises(ArgumentError) { aln.output(Alignment::ClustalFormatter.new(match_line: "12\n4")) }
      expect_raises(ArgumentError) { Alignment::ClustalFormatter.new(gap_char: ' ') }
    end

    it "numbers residues only on lines that have some" do
      aln = Alignment.new({"a" => "ac" + "-" * 60 + "g", "b" => "a" * 63})
      lines = aln.output(Alignment::ClustalFormatter.new(seqnos: true)).lines
      lines[3].should end_with("-- 2")
      lines[4].should end_with("aa 60")
      lines[7].should eq("a" + " " * 15 + "--g 3")
      lines[8].should eq("b" + " " * 15 + "aaa 63")
    end
  end

  describe "name cleaning" do
    it "keeps the first word, escapes, and replaces spaces by default where BioRuby does" do
      aln = Alignment.new({"x (a,b):1;\nnext" => "ac", " leading" => "ag"})
      aln.output(:molphy).lines.values_at(1, 3).should eq({"x", ""})
      raw = Alignment::MolphyFormatter.new(split: false, escape: false)
      aln.output(raw).lines.values_at(1, 3).should eq({"x (a,b):1; next", " leading"})
      escaped = Alignment::MolphyFormatter.new(split: false, replace_space: true)
      aln.output(escaped).lines.values_at(1, 3).should eq({"x__a_b__1__next", "_leading"})
      aln.output(:fasta).lines.values_at(0, 2).should eq({">x (a,b):1; next", "> leading"})
      aln.output(:msf).should contain(" Name: x__a_b__1__next  Len: 2")
    end

    it "changes names that collide within the format's width" do
      aln = Alignment.new({"same_prefix_1" => "ac", "same_prefix_2" => "ag"})
      parse_phylip(aln.output(:phylip), true).names.should eq(["0_same_pre", "1_same_pre"])
      parse_clustal(aln.output(:clustal)).names.should eq(["same_prefix_1", "same_prefix_2"])
      plain = Alignment::PhylipFormatter.new(avoid_same_name: false)
      parse_phylip(aln.output(plain), true).names.should eq(["same_prefi", "same_prefi"])
      spaced = Alignment.new({"ATP ATG" => "ac", "ATP ATA" => "ag"})
      spaced.output(Alignment::FastaFormatter.new(avoid_same_name: true)).should eq(">ATP_ATG\nac\n>ATP_ATA\nag\n")
    end

    it "cleans names with Names.clean" do
      Alignment::Names.clean(["a b", "c\rd", "e:f", "\tg"]).should eq(["a", "c", "e_f", ""])
      Alignment::Names.clean(["a b"], split: false, replace_space: true).should eq(["a_b"])
      Alignment::Names.clean(["(a)"], escape: false).should eq(["(a)"])
      Alignment::Names.duplicates(["abc", "abd"], 2).should eq([0, 1])
      Alignment::Names.duplicates(["a\0x", "a y"]).should eq([0, 1])
      Alignment::Names.avoid_same_name(["ab c", "ab d"], 4).should eq(["ab_c", "ab_d"])
      Alignment::Names.avoid_same_name(["a b c", "a b d"], 3).should eq(["0_a_b c", "1_a_b d"])
      Alignment::Names.avoid_same_name([] of String).should eq([] of String)
    end
  end

  describe Bio::Alignment::FastaFormatter do
    it "wraps at the width and writes rows as they are" do
      aln = Alignment.new({"a" => "ac.gt", "b" => "a"})
      aln.output(Alignment::FastaFormatter.new(width: 2)).should eq(">a\nac\n.g\nt\n>b\na\n")
      aln.output(Alignment::FastaFormatter.new(width: nil)).should eq(">a\nac.gt\n>b\na\n")
      aln.normalize.output(:fasta).should eq(">a\nac.gt\n>b\na----\n")
      expect_raises(ArgumentError) { Alignment::FastaFormatter.new(width: 0) }
      expect_raises(ArgumentError) { Alignment::FastaFormatter.new(gap_char: '\n') }
    end

    it "converts gaps only when given a gap symbol" do
      aln = Alignment.new({"a" => "a?c~g", "b" => "a"})
      aln.output(:fasta).should eq(">a\na?c~g\n>b\na\n")
      expect_raises(Bio::ParseError) { parse_fasta(aln.output(:fasta)) }
      aln.output(Alignment::FastaFormatter.new(gap_char: '-')).should eq(">a\na-c-g\n>b\na\n")
      parse_fasta(aln.output(Alignment::FastaFormatter.new(gap_char: '-'))).sequences.should eq(["a-c-g", "a"])
    end
  end

  describe Bio::Alignment::PhylipFormatter do
    it "rounds the width down to tens and needs at least 10" do
      Alignment::PhylipFormatter.new(width: 39).width.should eq(30)
      expect_raises(ArgumentError) { Alignment::PhylipFormatter.new(width: 9) }
    end

    it "writes exactly one line per row for a width of the alignment" do
      aln = Alignment.new({"a" => "a" * 20, "b" => "c" * 20})
      aln.output(Alignment::PhylipFormatter.new(width: 20)).should eq(
        " 2 20\na          aaaaaaaaaa aaaaaaaaaa\nb          cccccccccc cccccccccc\n")
    end
  end

  describe Bio::Alignment::MolphyFormatter do
    it "rejects widths that are not positive" do
      expect_raises(ArgumentError) { Alignment::MolphyFormatter.new(width: 0) }
    end
  end

  describe Bio::Alignment::MsfFormatter do
    it "computes GCG checksums" do
      Alignment::MsfFormatter.checksum("").should eq(0)
      Alignment::MsfFormatter.checksum("A").should eq(65)
      Alignment::MsfFormatter.checksum("a-.~").should eq(65 + 2 * 46 + 3 * 126)
      Alignment::MsfFormatter.checksum("A" * 58).should eq((57 * 58 // 2 + 1) * 65 % 10000)
    end

    it "pads gaps at the ends and keeps interior ones" do
      aln = Alignment.new({"a" => "--ac-gt--", "b" => "acgt"})
      parse_msf(aln.output(:msf)).sequences.should eq(["~~AC.GT~~", "ACGT~~~~~"])
      parse_msf(aln.output(Alignment::MsfFormatter.new(gap_char: '-', padding_char: '-'))).sequences.should eq(
        ["--AC-GT--", "ACGT-----"])
    end

    it "chooses the type from the option, the alphabet, or the letters" do
      header = ->(aln : Alignment, formatter : Alignment::MsfFormatter) { aln.output(formatter).lines.first(4).join('\n') }
      default = Alignment::MsfFormatter.new(time: TIME)
      header.call(Alignment.new(["acgt"]), default).should contain("Type: N")
      header.call(Alignment.new(["acgt"]), default).should start_with("!!NA_MULTIPLE")
      header.call(Alignment.new(["MKVL"]), default).should contain("Type: P")
      header.call(Alignment.new(["acgt"], alphabet: :protein), default).should contain("Type: P")
      header.call(Alignment.new(["MKVL"]), Alignment::MsfFormatter.new(type: :nucleotide)).should contain("Type: N")
    end

    it "writes lower case on request and the time of writing by default" do
      aln = Alignment.new({"a" => "AcG"})
      parse_msf(aln.output(Alignment::MsfFormatter.new(letter_case: :lower))).sequences.should eq(["acg"])
      aln.output(:msf).should contain(Time.local.to_s("%Y"))
    end

    it "numbers a block of one column with its position alone" do
      aln = Alignment.new({"a" => "a" * 51})
      aln.output(Alignment::MsfFormatter.new(time: TIME)).lines[-3..].should eq(["   51", "a  A", ""])
    end

    it "rejects options it cannot write" do
      expect_raises(ArgumentError) { Alignment::MsfFormatter.new(padding_char: '\t') }
      expect_raises(ArgumentError) { Alignment::MsfFormatter.new(entry_id: "a\nb") }
    end
  end
end
