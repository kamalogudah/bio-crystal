require "../spec_helper"
require "file_utils"

# Writes a FASTA file with the records *records* (id => residues) wrapped at
# *width*, with *newline* terminators, and returns its path.
private def write_fasta(dir : String, records : Hash(String, String), width : Int32 = 10, newline : String = "\n",
                        name : String = "test.fa", final_newline : Bool = true) : String
  path = File.join(dir, name)
  File.open(path, "w") do |io|
    records.each_with_index do |(id, residues), index|
      io << '>' << id << " description" << newline
      residues.each_char.each_slice(width).each_with_index do |line, i|
        io << line.join
        last = index == records.size - 1 && (i + 1) * width >= residues.size
        io << newline unless last && !final_newline
      end
    end
  end
  path
end

private def with_dir(&)
  dir = File.join(Dir.tempdir, "bio-file-seq-#{Random::Secure.hex(6)}")
  Dir.mkdir_p(dir)
  begin
    yield dir
  ensure
    FileUtils.rm_rf(dir)
  end
end

private def residues(size : Int32, seed : Int32 = 1) : String
  alphabet = "ACGTNacgtnRY"
  String.build { |io| size.times { |i| io << alphabet[(i * 7 + i // 5 * seed + i // 13) % alphabet.size] } }
end

describe Bio::FileSequence do
  it "reads exactly the residues of a wrapped record, for every slice and boundary" do
    with_dir do |dir|
      {1, 9, 10, 11, 20, 23, 100}.each do |size|
        text = residues(size)
        path = write_fasta(dir, {"chr" => text})
        sequence = Bio::FileSequence.new(path, offset: ">chr description\n".bytesize.to_i64, size: size.to_i64,
          line_bases: 10, line_width: 11)
        sequence.to_s.should eq(text)
        (-size - 1..size + 1).each do |start|
          {0, 1, 9, 10, 11, size}.each do |count|
            expected = begin
              text.byte_slice(start, count)
            rescue IndexError
              nil
            end
            actual = begin
              sequence[start, count].to_s
            rescue IndexError
              nil
            end
            actual.should eq(expected), "size=#{size} start=#{start} count=#{count}"
          end
        end
        (0...size).each { |i| sequence.byte_at(i).should eq(text.to_unsafe[i]) }
      end
    end
  end

  it "reads CRLF, unwrapped, and unterminated files" do
    with_dir do |dir|
      text = residues(45)
      crlf = write_fasta(dir, {"a" => text}, 10, "\r\n", "crlf.fa")
      offset = ">a description\r\n".bytesize.to_i64
      Bio::FileSequence.new(crlf, offset: offset, size: 45, line_bases: 10, line_width: 12).to_s.should eq(text)

      flat = write_fasta(dir, {"a" => text}, 1000, "\n", "flat.fa", final_newline: false)
      Bio::FileSequence.new(flat, offset: ">a description\n".bytesize.to_i64, size: 45).to_s.should eq(text)
    end
  end

  it "makes sequences, sizes, and views without reading, and keeps no file handle" do
    with_dir do |dir|
      path = write_fasta(dir, {"chr" => residues(100)})
      sequence = Bio::FileSequence.new(path, offset: 17, size: 100, line_bases: 10, line_width: 11)
      File.delete(path)
      sequence.size.should eq(100)
      view = sequence[10, 20].reverse_complement[2, 5]
      view.size.should eq(5)
      expect_raises(Bio::Residues::UnavailableSourceError) { view.to_s }
    end
  end

  it "reads only the lines it needs: a 100-residue read of a large file touches a few bytes" do
    with_dir do |dir|
      path = write_fasta(dir, {"chr" => residues(200_000)}, 60)
      sequence = Bio::FileSequence.new(path, offset: ">chr description\n".bytesize.to_i64, size: 200_000,
        line_bases: 60, line_width: 61)
      expected = residues(200_000).byte_slice(150_000, 100)
      before = GC.stats.total_bytes
      actual = sequence[150_000, 100].to_s
      (GC.stats.total_bytes - before).should be < 4_000
      actual.should eq(expected)
    end
  end

  it "views of a file sequence agree with views of the same text" do
    with_dir do |dir|
      text = residues(333)
      path = write_fasta(dir, {"chr" => text}, 17)
      sequence = Bio::FileSequence.new(path, offset: ">chr description\n".bytesize.to_i64, size: 333,
        line_bases: 17, line_width: 18)
      reference = Bio::Residues::Text.new(text)
      sequence[40, 200].reverse_complement[3, 150].rna.to_s.should eq(reference[40, 200].reverse_complement[3, 150].rna.to_s)
      (sequence == reference).should be_true
    end
  end

  describe ".fai" do
    it "finds a sequence from a samtools faidx index line" do
      with_dir do |dir|
        a = residues(75, 2)
        b = residues(31, 3)
        path = write_fasta(dir, {"a" => a, "b" => b}, 10)
        a_offset = ">a description\n".bytesize
        b_offset = a_offset + 7 * 11 + 6 + ">b description\n".bytesize
        File.write("#{path}.fai", "a\t75\t#{a_offset}\t10\t11\nb\t31\t#{b_offset}\t10\t11\n")
        Bio::FileSequence.fai(path, "a").to_s.should eq(a)
        Bio::FileSequence.fai(path, "b").to_s.should eq(b)
        expect_raises(KeyError, /No sequence "c"/) { Bio::FileSequence.fai(path, "c") }
      end
    end

    it "reports a missing or malformed index" do
      with_dir do |dir|
        path = write_fasta(dir, {"a" => "ACGT"})
        expect_raises(Bio::Residues::UnavailableSourceError, /FASTA index/) { Bio::FileSequence.fai(path, "a") }
        File.write("#{path}.fai", "a\tfour\t1\t2\n")
        expect_raises(ArgumentError, /Malformed/) { Bio::FileSequence.fai(path, "a") }
      end
    end
  end

  describe ".fasta" do
    it "finds each record's layout from an OffsetIndex and reads it lazily" do
      with_dir do |dir|
        records = {"one" => residues(95, 2), "two" => residues(10, 3), "three" => residues(1, 4), "four" => residues(200, 5)}
        path = write_fasta(dir, records, 10)
        index = Bio::OffsetIndex.build(path, format: Bio::FastaFormat)
        records.each do |id, text|
          sequence = Bio::FileSequence.fasta(path, id, index)
          sequence.size.should eq(text.size)
          sequence.to_s.should eq(text)
          sequence[Math.min(3, text.size), 25].to_s.should eq(text.byte_slice(Math.min(3, text.size), 25))
        end
      end
    end

    it "handles CRLF, a missing final newline, and trailing blank lines" do
      with_dir do |dir|
        text = residues(37)
        crlf = write_fasta(dir, {"a" => text, "b" => "ACGTACGTAC"}, 10, "\r\n", "crlf.fa", final_newline: false)
        index = Bio::OffsetIndex.build(crlf, format: Bio::FastaFormat)
        Bio::FileSequence.fasta(crlf, "a", index).to_s.should eq(text)
        Bio::FileSequence.fasta(crlf, "b", index).to_s.should eq("ACGTACGTAC")

        blank = File.join(dir, "blank.fa")
        File.write(blank, ">x\nACGTAC\nACG\n\n\n>y\nTT\n")
        index = Bio::OffsetIndex.build(blank, format: Bio::FastaFormat)
        Bio::FileSequence.fasta(blank, "x", index).to_s.should eq("ACGTACACG")
        Bio::FileSequence.fasta(blank, "y", index).to_s.should eq("TT")
      end
    end

    it "reads an empty record and a single-line record" do
      with_dir do |dir|
        path = File.join(dir, "e.fa")
        File.write(path, ">empty\n>one\nACGTACGTACGT\n")
        index = Bio::OffsetIndex.build(path, format: Bio::FastaFormat)
        Bio::FileSequence.fasta(path, "empty", index).size.should eq(0)
        Bio::FileSequence.fasta(path, "one", index).to_s.should eq("ACGTACGTACGT")
      end
    end

    it "refuses a record that is not wrapped uniformly" do
      with_dir do |dir|
        path = File.join(dir, "ragged.fa")
        File.write(path, ">r\nACGTAC\nACG\nACGTAC\n")
        index = Bio::OffsetIndex.build(path, format: Bio::FastaFormat)
        expect_raises(ArgumentError, /not wrapped uniformly/) { Bio::FileSequence.fasta(path, "r", index) }
        File.write(path, ">r\nACGTAC\nACGTACGT\n")
        expect_raises(Bio::Residues::StaleSourceError, /changed since it was indexed/) { Bio::FileSequence.fasta(path, "r", index) }
      end
    end

    it "raises KeyError for an unknown id" do
      with_dir do |dir|
        path = write_fasta(dir, {"a" => "ACGT"})
        index = Bio::OffsetIndex.build(path, format: Bio::FastaFormat)
        expect_raises(KeyError) { Bio::FileSequence.fasta(path, "zzz", index) }
      end
    end
  end

  describe "stale and unavailable sources" do
    it "reports a file that changed after the sequence was made" do
      with_dir do |dir|
        text = residues(100)
        path = write_fasta(dir, {"chr" => text})
        sequence = Bio::FileSequence.new(path, offset: 17, size: 100, line_bases: 10, line_width: 11)
        sequence[0, 10].to_s.should eq(text[0, 10])
        File.write(path, ">chr description\n" + "A" * 120)
        error = expect_raises(Bio::Residues::StaleSourceError, /changed after the sequence was made/) { sequence[0, 10].to_s }
        error.origin.should eq(path)
      end
    end

    it "reports a view of a stale source when it is read, not when it is made" do
      with_dir do |dir|
        path = write_fasta(dir, {"chr" => residues(100)})
        sequence = Bio::FileSequence.new(path, offset: 17, size: 100, line_bases: 10, line_width: 11)
        File.write(path, "short")
        view = sequence[10, 20].reverse_complement # no error: a view touches nothing
        expect_raises(Bio::Residues::StaleSourceError) { view.to_s }
      end
    end

    it "notices an edit that keeps size and time by checking the line layout" do
      with_dir do |dir|
        path = write_fasta(dir, {"chr" => residues(100)})
        sequence = Bio::FileSequence.new(path, offset: 17, size: 100, line_bases: 10, line_width: 11)
        info = File.info(path)
        bytes = File.read(path).to_slice.dup
        bytes[17 + 10] = 'A'.ord.to_u8 # the first terminator
        File.write(path, bytes)
        File.touch(path, info.modification_time)
        expect_raises(Bio::Residues::StaleSourceError, /line layout/) { sequence[0, 30].to_s }
      end
    end

    it "reports a deleted file as unavailable" do
      with_dir do |dir|
        path = write_fasta(dir, {"chr" => residues(100)})
        sequence = Bio::FileSequence.new(path, offset: 17, size: 100, line_bases: 10, line_width: 11)
        File.delete(path)
        expect_raises(Bio::Residues::UnavailableSourceError, /does not exist/) { sequence.to_s }
      end
    end

    it "rejects a missing file, a directory, and a layout past the end of the file when made" do
      with_dir do |dir|
        expect_raises(Bio::Residues::UnavailableSourceError) { Bio::FileSequence.new(File.join(dir, "no"), offset: 0, size: 1) }
        expect_raises(Bio::Residues::UnavailableSourceError, /not a regular file/) { Bio::FileSequence.new(dir, offset: 0, size: 1) }
        path = write_fasta(dir, {"chr" => residues(20)})
        expect_raises(ArgumentError, /reach past the end/) { Bio::FileSequence.new(path, offset: 17, size: 500, line_bases: 10, line_width: 11) }
        expect_raises(ArgumentError, /Impossible line layout/) { Bio::FileSequence.new(path, offset: 17, size: 5, line_bases: 10, line_width: 5) }
      end
    end

    it "reports a file truncated after the sequence was made" do
      with_dir do |dir|
        path = write_fasta(dir, {"chr" => residues(100)})
        sequence = Bio::FileSequence.new(path, offset: 17, size: 100, line_bases: 10, line_width: 11)
        File.open(path, "r+") { |file| file.truncate(40) }
        expect_raises(Bio::Residues::StaleSourceError) { sequence.to_s }
      end
    end
  end
end
