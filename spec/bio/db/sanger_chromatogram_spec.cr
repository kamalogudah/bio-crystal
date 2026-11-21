require "digest/md5"
require "../../spec_helper"

# BioRuby's test_abif.rb and test_scf.rb cases on its three chromatograms
# (imported byte for byte; see LICENSES/provenance.md), then boundary cases
# on small original files built here. The expected values beyond BioRuby's
# test constants are the output of BioRuby 2.0.6 on the same files.

private def chromatogram_bytes(name : String) : Bytes
  File.open(fixture_path("sanger_chromatogram", name), "rb", &.getb_to_end)
end

private def be16(value : Int) : Bytes
  bytes = Bytes.new(2)
  IO::ByteFormat::BigEndian.encode(value.to_u16!, bytes)
  bytes
end

private def be32(value : Int) : Bytes
  bytes = Bytes.new(4)
  IO::ByteFormat::BigEndian.encode(value.to_u32!, bytes)
  bytes
end

# One ABIF directory entry for `abif_file`: name, number, element type,
# element size, element count, and data.
private record AbifTag, name : String, number : Int32, type : Int32, size : Int32, count : Int32, data : Bytes

private def abif_tag(name : String, number : Int32, text : String) : AbifTag
  AbifTag.new(name, number, 2, 1, text.bytesize, text.to_slice)
end

private def abif_shorts(name : String, number : Int32, values : Array(Int32)) : AbifTag
  io = IO::Memory.new
  values.each { |value| io.write(be16(value)) }
  AbifTag.new(name, number, 4, 2, values.size, io.to_slice)
end

# The tags of a minimal ABIF file: three bases, two-sample traces.
private def minimal_abif_tags : Array(AbifTag)
  [abif_tag("PBAS", 1, "ACG"), abif_shorts("PLOC", 1, [0, 1, 1]),
   AbifTag.new("PCON", 1, 2, 1, 3, Bytes[20, 30, 40]), abif_tag("FWO_", 1, "GATC"),
   abif_shorts("DATA", 9, [1, 2]), abif_shorts("DATA", 10, [3, 4]),
   abif_shorts("DATA", 11, [5, 6]), abif_shorts("DATA", 12, [7, 300])]
end

# An ABIF file holding *tags*: header, data blocks, then the directory.
# Data of 4 bytes or fewer is stored in its directory entry.
private def abif_file(tags : Array(AbifTag), *, version : Int32 = 101) : Bytes
  io = IO::Memory.new
  io << "ABIF"
  io.write(be16(version))
  io.write(Bytes.new(128 - 6))
  offsets = tags.map do |tag|
    next 0 if tag.data.size <= 4
    offset = io.pos
    io.write(tag.data)
    offset
  end
  directory = io.pos
  tags.each_with_index do |tag, i|
    io << tag.name
    io.write(be32(tag.number))
    io.write(be16(tag.type))
    io.write(be16(tag.size))
    io.write(be32(tag.count))
    io.write(be32(tag.data.size))
    if tag.data.size <= 4
      inline = Bytes.new(4)
      tag.data.copy_to(inline)
      io.write(inline)
    else
      io.write(be32(offsets[i]))
    end
    io.write(be32(0))
  end
  bytes = io.to_slice
  {"tdir".to_slice, be32(1), be16(1023), be16(28), be32(tags.size), be32(tags.size * 28), be32(directory), be32(0)}
    .reduce(6) { |at, part| part.copy_to(bytes[at, part.size]); at + part.size }
  bytes
end

# An SCF file of *version* with the given traces, bases, and probabilities
# (one row per base: A, C, G, T), stored as that version stores them.
private def scf_file(version : String, traces : Array(Array(Int32)), bases : String,
                     peaks : Array(Int32), probabilities : Array(Array(Int32)), *,
                     sample_size : Int32 = 2, comments : String = "DYEP=demo.mob\nNAME=x\n") : Bytes
  samples = traces[0].size
  io = IO::Memory.new
  io.write(Bytes.new(128))
  sample_offset = io.pos
  if version.starts_with?('3')
    traces.each do |trace|
      # Second-order differences, wrapping at the sample width.
      deltas = trace.dup
      2.times do
        previous = 0
        deltas.map! { |value| (value - previous).tap { previous = value } }
      end
      deltas.each { |delta| sample_size == 2 ? io.write(be16(delta)) : io.write_byte(delta.to_u8!) }
    end
  else
    samples.times do |i|
      traces.each { |trace| sample_size == 2 ? io.write(be16(trace[i])) : io.write_byte(trace[i].to_u8!) }
    end
  end
  bases_offset = io.pos
  if version.starts_with?('3')
    peaks.each { |peak| io.write(be32(peak)) }
    4.times { |base| bases.size.times { |i| io.write_byte(probabilities[i][base].to_u8) } }
    io << bases
    io.write(Bytes.new(3 * bases.size))
  else
    bases.each_char_with_index do |base, i|
      io.write(be32(peaks[i]))
      probabilities[i].each { |p| io.write_byte(p.to_u8) }
      io << base
      io.write(Bytes.new(3))
    end
  end
  comments_offset = io.pos
  io << comments << '\0'
  bytes = io.to_slice
  header = IO::Memory.new
  header << ".scf"
  {samples, sample_offset, bases.size, 0, 0, bases_offset, comments.bytesize + 1, comments_offset}
    .each { |value| header.write(be32(value)) }
  header << version
  header.write(be32(sample_size))
  header.write(be32(0))
  header.to_slice.copy_to(bytes)
  bytes
end

private SCF_TRACES = [[0, 10, 30, 20], [5, 5, 5, 5], [100, 50, 0, 25], [1, 2, 3, 4]]
private SCF_PROBS  = [[40, 1, 2, 3], [4, 30, 5, 6], [7, 8, 9, 10]]

private ABIF_SEQUENCE_MD5 = "fbcfe064488fbb55e30f5ec474ebfd9e"
private SCF_SEQUENCE_MD5  = "5535cf692e5ba43407f3010e3918eef4"

private def check_complement(chromatogram : Bio::SangerChromatogram, first_peaks : Array(Int32), last_peaks : Array(Int32))
  rc = chromatogram.complement
  size = chromatogram.atrace.size
  rc.sequence.should eq(chromatogram.sequence.reverse.tr("acgtn", "tgcan"))
  rc.peak_indices[0, 10].to_a.should eq(last_peaks.map { |i| size - i }.reverse)
  rc.peak_indices[-10..].to_a.should eq(first_peaks.map { |i| size - i }.reverse)
  rc.ttrace[-10..].to_a.reverse.should eq(chromatogram.atrace[0, 10].to_a)
  rc.gtrace[-10..].to_a.reverse.should eq(chromatogram.ctrace[0, 10].to_a)
  rc.ctrace[-10..].to_a.reverse.should eq(chromatogram.gtrace[0, 10].to_a)
  rc.atrace[-10..].to_a.reverse.should eq(chromatogram.ttrace[0, 10].to_a)
  rc.qualities[-10..].to_a.reverse.should eq(chromatogram.qualities[0, 10].to_a)
  rc.complement.sequence.should eq(chromatogram.sequence)
  rc.complement.peak_indices.should eq(chromatogram.peak_indices)
end

describe Bio::Abif do
  describe "BioRuby's test_chromatogram_abif.ab1" do
    abif = Bio::Abif.new(chromatogram_bytes("test_chromatogram_abif.ab1"))
    first_peaks = [3, 16, 38, 61, 66, 91, 105, 115, 138, 151]
    last_peaks = [5070, 5081, 5094, 5107, 5120, 5133, 5145, 5157, 5169, 5182]

    it "reads the header and sample fields" do
      {abif.chromatogram_type, abif.version, abif.format_name}.should eq({"ABIF", "1.01", "ABIF"})
      {abif.sample_title, abif.chemistry, abif.dye_mobility}.should eq({"3276528", "term", "KB_3730_POP7_BDTv3.mob"})
      abif.data("FWO_").should eq("GATC")
    end

    it "reads the sequence (test_seq, test_to_biosequence)" do
      Digest::MD5.hexdigest(abif.sequence).should eq(ABIF_SEQUENCE_MD5)
      abif.sequence.size.should eq(428)
      abif.sequence[0, 40].should eq("nnnnnnnnnnnttggttggttcgctataaaaactcttatt")
      abif.seq.to_s.should eq(abif.sequence)
      abif.sequence_string.should eq(abif.sequence)
      seq = abif.to_biosequence
      seq.seq.should eq(abif.sequence)
      seq.quality_scores.should eq(abif.qualities)
      seq.quality_score_type.should eq(Bio::Sequence::QualityScoreType::Phred)
      abif.to_seq.should eq(seq)
    end

    it "reads peaks, qualities, and traces" do
      abif.peak_indices[0, 10].to_a.should eq(first_peaks)
      abif.peak_indices[-10..].to_a.should eq(last_peaks)
      abif.qualities[0, 10].to_a.should eq([4, 3, 6, 4, 3, 5, 8, 6, 6, 9])
      {abif.qualities.size, abif.qualities.sum}.should eq({428, 24129})
      {abif.atrace, abif.ctrace, abif.gtrace, abif.ttrace}.map { |t| {t.size, t.sum} }
        .should eq({ {5236, 616782}, {5236, 325942}, {5236, 364748}, {5236, 676697} })
      abif.atrace[0, 4].to_a.should eq([455, 462, 474, 495])
      abif.trace('T').should eq(abif.ttrace)
    end

    it "reverse complements (test_complement)" do
      check_complement(abif, first_peaks, last_peaks)
      rc = abif.complement
      rc.sequence[0, 40].should eq("ngttcaatatggggcttcagtaccttggctaagatcggaa")
      rc.should be_a(Bio::Abif)
      rc.sample_title.should eq(abif.sample_title)
      abif.sequence[0, 3].should eq("nnn")
    end

    it "lists the directory and decodes entries by type" do
      abif.entries.size.should eq(123)
      pbas = abif.entry("PBAS", 1).not_nil!
      {pbas.type_name, pbas.count, pbas.element_size}.should eq({"char", 428, 1})
      abif.entry("DATA", 9).not_nil!.type_name.should eq("short")
      abif.data("DATA", 9).as(Array(Int32))[0, 2].should eq([56, 56]) # G, the first base of FWO_
      abif.data("NOPE").should be_nil
      abif.data("PBAS", 99).should be_nil
    end
  end

  describe "byte order and offsets" do
    abif = Bio::Abif.new(abif_file(minimal_abif_tags))

    it "reads big-endian values" do
      abif.ctrace.to_a.should eq([7, 300]) # 0x012C, not 0x2C01
      abif.sequence.should eq("acg")
      abif.version.should eq("1.01")
    end

    it "reads data of 4 bytes or fewer from the directory entry and longer data from its offset" do
      {abif.peak_indices.to_a, abif.qualities.to_a}.should eq({[0, 1, 1], [20, 30, 40]})
      {abif.gtrace.to_a, abif.atrace.to_a, abif.ttrace.to_a, abif.ctrace.to_a}.should eq({[1, 2], [3, 4], [5, 6], [7, 300]})
      abif.entry("PLOC", 1).not_nil!.data_size.should eq(6)
      abif.entry("FWO_", 1).not_nil!.data_offset.should eq(Int32.new(IO::ByteFormat::BigEndian.decode(UInt32, "GATC".to_slice)))
    end

    it "reads DATA 9 to 12 in FWO_ order" do
      tags = minimal_abif_tags.map { |tag| tag.name == "FWO_" ? abif_tag("FWO_", 1, "ACGT") : tag }
      Bio::Abif.new(abif_file(tags)).atrace.to_a.should eq([1, 2])
    end

    it "reads a 5-digit version" do
      Bio::Abif.new(abif_file(minimal_abif_tags, version: 1234)).version.should eq("12.34")
    end

    it "falls back to entry number 2 and leaves optional entries out" do
      tags = minimal_abif_tags.reject(&.name.==("PCON")).map do |tag|
        tag.name == "PBAS" ? abif_tag("PBAS", 2, "TTT") : tag
      end
      only2 = Bio::Abif.new(abif_file(tags))
      {only2.sequence, only2.qualities.to_a, only2.sample_title, only2.chemistry, only2.dye_mobility}
        .should eq({"ttt", [] of Int32, nil, nil, nil})
      only2.to_biosequence.quality_scores.should be_nil
    end

    it "prefers PDMF 2 to PDMF 1 for the dye mobility" do
      tags = minimal_abif_tags + [abif_tag("PDMF", 1, "one.mob"), abif_tag("PDMF", 2, "two.mob")]
      Bio::Abif.new(abif_file(tags)).dye_mobility.should eq("two.mob")
    end

    it "decodes each element type" do
      tags = minimal_abif_tags + [
        AbifTag.new("BYTE", 1, 1, 1, 2, Bytes[0xff, 1]),
        AbifTag.new("CHAR", 1, 2, 1, 1, Bytes[0xff]),
        AbifTag.new("WORD", 1, 3, 2, 1, be16(0xffff)),
        AbifTag.new("SHRT", 1, 4, 2, 1, be16(0xffff)),
        AbifTag.new("LONG", 1, 5, 4, 2, be32(-2) + be32(70000)),
        AbifTag.new("FLOT", 1, 7, 4, 1, Bytes[0x3f, 0xc0, 0, 0]),
        AbifTag.new("DOUB", 1, 8, 8, 1, Bytes[0x40, 0x09, 0x21, 0xfb, 0x54, 0x44, 0x2d, 0x18]),
        AbifTag.new("DATE", 1, 10, 4, 1, be16(2009) + Bytes[7, 31]),
        AbifTag.new("TIME", 1, 11, 4, 1, Bytes[13, 5, 9, 50]),
        AbifTag.new("PSTR", 1, 18, 1, 6, Bytes[5] + "hello".to_slice),
        AbifTag.new("CSTR", 1, 19, 1, 7, "hi\0zzzz".to_slice),
        AbifTag.new("USER", 1, 1025, 1, 3, Bytes[9, 8, 7]),
      ]
      file = Bio::Abif.new(abif_file(tags))
      file.data("BYTE").should eq([255, 1])
      file.entry("CHAR").not_nil!.ints.should eq([-1])
      file.data("WORD").should eq([65535])
      file.data("SHRT").should eq([-1])
      file.data("LONG").should eq([-2, 70000])
      file.data("FLOT").should eq([1.5])
      file.data("DOUB").as(Array(Float64)).first.should be_close(Math::PI, 1e-15)
      file.data("DATE").should eq([2009, 7, 31])
      file.data("TIME").should eq([13, 5, 9, 50])
      file.data("PSTR").should eq("hello")
      file.data("CSTR").should eq("hi")
      file.data("USER").should eq(Bytes[9, 8, 7])
      file.entry("USER").not_nil!.type_name.should eq("user")
      expect_raises(ArgumentError, /FLOT 1 is float/) { file.entry("FLOT").not_nil!.ints }
    end
  end

  describe "errors" do
    it "rejects other data" do
      error = expect_raises(Bio::ParseError, /Not an ABIF file/) { Bio::Abif.new(chromatogram_bytes("test_chromatogram_scf_v3.scf")) }
      {error.format, error.byte_offset}.should eq({"ABIF", 0_i64})
    end

    it "raises on a file truncated anywhere" do
      bytes = chromatogram_bytes("test_chromatogram_abif.ab1")
      # The directory takes bytes 225072...228516 of this file.
      [0, 3, 20, 128, 200_000, 225_100, 228_515].each do |size|
        error = expect_raises(Bio::ParseError, /Truncated file/) { Bio::Abif.new(bytes[0, size]) }
        error.format.should eq("ABIF")
        error.byte_offset.not_nil!.should be <= size
      end
    end

    it "names the directory or entry that does not fit" do
      bytes = chromatogram_bytes("test_chromatogram_abif.ab1")
      expect_raises(Bio::ParseError, /the directory of 123 entries needs bytes 225072\.\.\.228516/) { Bio::Abif.new(bytes[0, 228_515]) }
      file = abif_file(minimal_abif_tags)
      ploc_offset = file.size - minimal_abif_tags.size * 28 + 28 + 20
      be32(file.size - 2).copy_to(file[ploc_offset, 4])
      error = expect_raises(Bio::ParseError, /the data of PLOC 1 needs bytes #{file.size - 2}\.\.\.#{file.size + 4}/) { Bio::Abif.new(file) }
      error.byte_offset.should eq(file.size - 2)
    end

    it "raises when a required entry is missing" do
      {"PBAS", "PLOC", "FWO_", "DATA"}.each do |name|
        tags = minimal_abif_tags.reject { |tag| tag.name == name && tag.number != 10 }
        expect_raises(Bio::ParseError, /Missing required entry #{name}/) { Bio::Abif.new(abif_file(tags)) }
      end
    end

    it "raises on an FWO_ that is not an order of the four bases" do
      tags = minimal_abif_tags.map { |tag| tag.name == "FWO_" ? abif_tag("FWO_", 1, "GATT") : tag }
      expect_raises(Bio::ParseError, /FWO_ must name each of the bases/) { Bio::Abif.new(abif_file(tags)) }
    end

    it "raises when an entry holds fewer bytes than its elements need" do
      tags = minimal_abif_tags + [AbifTag.new("LONG", 1, 5, 4, 3, be32(1) + be32(2))]
      expect_raises(Bio::ParseError, /LONG 1 declares 3 elements of 4 bytes but holds 8 bytes/) { Bio::Abif.new(abif_file(tags)) }
    end

    it "raises on a directory entry size below 28 bytes" do
      bytes = abif_file(minimal_abif_tags)
      be16(20).copy_to(bytes[16, 2])
      expect_raises(Bio::ParseError, /Directory entries are 20 bytes/) { Bio::Abif.new(bytes) }
    end
  end

  it "reads from an IO and a path, and detects the magic" do
    path = fixture_path("sanger_chromatogram", "test_chromatogram_abif.ab1")
    from_io = File.open(path, "rb") { |file| Bio::Abif.new(file) }
    from_io.sequence.should eq(Bio::Abif.read(path).sequence)
    Bio::Abif.detect?(chromatogram_bytes("test_chromatogram_abif.ab1")).should be_true
    Bio::Abif.detect?(Bytes[0x41, 0x42]).should be_false
  end
end

describe Bio::Scf do
  {"test_chromatogram_scf_v2.scf" => "2.00", "test_chromatogram_scf_v3.scf" => "3.00"}.each do |name, version|
    describe "BioRuby's #{name}" do
      scf = Bio::Scf.new(chromatogram_bytes(name))
      first_peaks = [16, 24, 37, 49, 64, 64, 80, 92, 103, 113]
      last_peaks = [5120, 5132, 5145, 5157, 5169, 5182, 5195, 5207, 5219, 5231]

      it "reads the header and comments" do
        {scf.chromatogram_type, scf.version, scf.samples, scf.bases, scf.sample_size}
          .should eq({".scf", version, 5236, 436, 2})
        scf.comments["NAME"].should eq("3276528")
        scf.comments["SPAC"].should eq(" 15.78")
        scf.comments["GELN"].should eq("")
        scf.dye_mobility.should eq("KB_3730_POP7_BDTv3.mob")
      end

      it "reads the sequence (test_seq, test_to_biosequence)" do
        Digest::MD5.hexdigest(scf.sequence).should eq(SCF_SEQUENCE_MD5)
        scf.sequence[0, 40].should eq("attaacgtaaaaggtttggttggttcgctataaaaactct")
        scf.seq.to_s.should eq(scf.sequence)
        scf.to_biosequence.seq.should eq(scf.sequence)
      end

      it "reads peaks, per-base probabilities, qualities, and traces" do
        scf.peak_indices[0, 10].to_a.should eq(first_peaks)
        scf.peak_indices[-10..].to_a.should eq(last_peaks)
        {scf.aqual, scf.cqual, scf.gqual, scf.tqual}.map(&.sum).should eq({8029, 4857, 4517, 7926})
        scf.aqual[0, 8].to_a.should eq([6, 0, 0, 6, 6, 0, 0, 0])
        scf.qualities[0, 10].to_a.should eq([6, 6, 6, 6, 6, 6, 6, 6, 8, 8])
        scf.qualities[-10..].to_a.should eq([40, 40, 59, 47, 47, 25, 23, 3, 0, 0])
        {scf.atrace, scf.ctrace, scf.gtrace, scf.ttrace}.map { |t| {t.size, t.sum, t.max} }
          .should eq({ {5236, 616782, 1612}, {5236, 325942, 1075}, {5236, 364748, 1479}, {5236, 676697, 1303} })
        scf.ttrace[0, 4].to_a.should eq([144, 148, 156, 170])
      end

      it "reverse complements, exchanging the per-base probabilities (test_complement)" do
        check_complement(scf, first_peaks, last_peaks)
        rc = scf.complement
        rc.sequence[0, 40].should eq("nntccgttcaatatggggcttcagtaccttggctaagatc")
        rc.aqual[-10..].to_a.reverse.should eq(scf.tqual[0, 10].to_a)
        rc.cqual[-10..].to_a.reverse.should eq(scf.gqual[0, 10].to_a)
        rc.gqual[-10..].to_a.reverse.should eq(scf.cqual[0, 10].to_a)
        rc.tqual[-10..].to_a.reverse.should eq(scf.aqual[0, 10].to_a)
      end
    end
  end

  it "reads the same chromatogram from both versions" do
    v2 = Bio::Scf.new(chromatogram_bytes("test_chromatogram_scf_v2.scf"))
    v3 = Bio::Scf.new(chromatogram_bytes("test_chromatogram_scf_v3.scf"))
    {v2.atrace, v2.ctrace, v2.gtrace, v2.ttrace, v2.qualities, v2.peak_indices, v2.sequence}
      .should eq({v3.atrace, v3.ctrace, v3.gtrace, v3.ttrace, v3.qualities, v3.peak_indices, v3.sequence})
  end

  describe "traces and qualities" do
    {"2.00", "3.00", "3.10", "1.00"}.each do |version|
      {1, 2}.each do |sample_size|
        it "reads version #{version} with #{sample_size}-byte samples" do
          traces = sample_size == 1 ? SCF_TRACES.map(&.map { |v| v * 2 }) : SCF_TRACES.map(&.map { |v| v * 600 })
          scf = Bio::Scf.new(scf_file(version, traces, "ACN", [1, 2, 3], SCF_PROBS, sample_size: sample_size))
          [scf.atrace.to_a, scf.ctrace.to_a, scf.gtrace.to_a, scf.ttrace.to_a].should eq(traces)
          scf.sequence.should eq("acn")
          scf.peak_indices.to_a.should eq([1, 2, 3])
          scf.qualities.to_a.should eq([40, 30, 0])
          {scf.aqual.to_a, scf.tqual.to_a}.should eq({[40, 4, 7], [3, 6, 10]})
        end
      end
    end

    it "undoes version 3 differences with wrapping arithmetic" do
      traces = [[65535, 0, 65535, 1], [0, 65535, 0, 2], [40000, 10, 50000, 3], [1, 1, 1, 1]]
      scf = Bio::Scf.new(scf_file("3.00", traces, "A", [0], [[1, 2, 3, 4]]))
      {scf.atrace.to_a, scf.ctrace.to_a, scf.gtrace.to_a}.should eq({traces[0], traces[1], traces[2]})
      bytes = [[255, 0, 128, 7], [0, 0, 0, 0], [1, 254, 3, 255], [9, 9, 9, 9]]
      Bio::Scf.new(scf_file("3.00", bytes, "A", [0], [[1, 2, 3, 4]], sample_size: 1)).gtrace.to_a.should eq(bytes[2])
    end

    it "reads comments, later keys winning, and a file without DYEP" do
      scf = Bio::Scf.new(scf_file("3.00", SCF_TRACES, "ACG", [1, 2, 3], SCF_PROBS, comments: "A=1\nnot a comment\nA=2\nB=x=y\n"))
      scf.comments.should eq({"A" => "2", "B" => "x=y"})
      scf.dye_mobility.should be_nil
    end

    it "reads a file with no bases" do
      scf = Bio::Scf.new(scf_file("3.00", SCF_TRACES, "", [] of Int32, [] of Array(Int32)))
      {scf.sequence, scf.qualities.size, scf.atrace.size}.should eq({"", 0, 4})
      scf.to_biosequence.quality_scores.should be_nil
      scf.complement.atrace.to_a.should eq(SCF_TRACES[3].reverse)
    end
  end

  describe "errors" do
    it "rejects other data" do
      error = expect_raises(Bio::ParseError, /Not an SCF file/) { Bio::Scf.new(chromatogram_bytes("test_chromatogram_abif.ab1")) }
      {error.format, error.byte_offset}.should eq({"SCF", 0_i64})
    end

    it "raises on an unsupported version or sample size" do
      bytes = scf_file("3.00", SCF_TRACES, "ACG", [1, 2, 3], SCF_PROBS)
      "4.00".to_slice.copy_to(bytes[36, 4])
      error = expect_raises(Bio::ParseError, /Unsupported SCF version "4.00"/) { Bio::Scf.new(bytes) }
      error.byte_offset.should eq(36)
      bytes = scf_file("3.00", SCF_TRACES, "ACG", [1, 2, 3], SCF_PROBS)
      be32(4).copy_to(bytes[40, 4])
      expect_raises(Bio::ParseError, /Sample size must be 1 or 2 bytes, not 4/) { Bio::Scf.new(bytes) }
    end

    it "raises on a file truncated anywhere" do
      {"test_chromatogram_scf_v2.scf", "test_chromatogram_scf_v3.scf"}.each do |name|
        bytes = chromatogram_bytes(name)
        [0, 2, 64, 127, 128, 20_000, 42_100, 46_000, bytes.size - 1].each do |size|
          error = expect_raises(Bio::ParseError, /Truncated file/) { Bio::Scf.new(bytes[0, size]) }
          error.format.should eq("SCF")
          error.byte_offset.not_nil!.should be <= size
        end
      end
    end

    it "names the block that does not fit" do
      bytes = chromatogram_bytes("test_chromatogram_scf_v3.scf")
      expect_raises(Bio::ParseError, /the A trace needs bytes 128\.\.\.10600 but the file has 5000/) { Bio::Scf.new(bytes[0, 5000]) }
      expect_raises(Bio::ParseError, /the comments needs bytes/) { Bio::Scf.new(bytes[0, bytes.size - 1]) }
    end

    it "raises on counts read in the wrong byte order" do
      bytes = scf_file("3.00", SCF_TRACES, "ACG", [1, 2, 3], SCF_PROBS)
      Bytes[4, 0, 0, 0].copy_to(bytes[4, 4]) # 4 samples written little-endian
      expect_raises(Bio::ParseError, /Truncated file: the A trace needs bytes 128\.\.\.134217856/) { Bio::Scf.new(bytes) }
      bytes = scf_file("3.00", SCF_TRACES, "ACG", [1, 2, 3], SCF_PROBS)
      Bytes[0xff, 0xff, 0xff, 0xff].copy_to(bytes[12, 4])
      expect_raises(Bio::ParseError, /The base count 4294967295 is too large/) { Bio::Scf.new(bytes) }
    end
  end

  it "reads from an IO and a path, and detects the magic" do
    path = fixture_path("sanger_chromatogram", "test_chromatogram_scf_v2.scf")
    File.open(path, "rb") { |file| Bio::Scf.new(file) }.sequence.should eq(Bio::Scf.read(path).sequence)
    Bio::Scf.detect?(chromatogram_bytes("test_chromatogram_scf_v3.scf")).should be_true
    Bio::Scf.detect?(chromatogram_bytes("test_chromatogram_abif.ab1")).should be_false
  end
end
