require "../../../spec_helper"

private def write_qual(records : Enumerable(Bio::Sequence), width : Int32? = Bio::Fasta::QualWriter::DEFAULT_WIDTH,
                       quality_score_type : Bio::Sequence::QualityScoreType? = nil) : String
  String.build do |io|
    writer = Bio::Fasta::QualWriter.new(io, width, quality_score_type: quality_score_type)
    records.each { |record| writer << record }
  end
end

private def write_qual(record : Bio::Sequence, width : Int32? = Bio::Fasta::QualWriter::DEFAULT_WIDTH,
                       quality_score_type : Bio::Sequence::QualityScoreType? = nil) : String
  write_qual([record], width, quality_score_type)
end

private def read_qual(text : String) : Array(Bio::FastaNumericFormat)
  Bio::FlatFile.open(Bio::FastaNumericFormat, IO::Memory.new(text), &.to_a)
end

# 201 scores from -100 to 100 on 201 residues.
private def ramp(type : Bio::Sequence::QualityScoreType? = nil) : Bio::Sequence
  Bio::Sequence.new("acgt" * 50 + "a", entry_id: "RAMP01", definition: "RAMP01 score ramp",
    quality_scores: (-100..100).to_a, quality_score_type: type)
end

describe Bio::Fasta::QualWriter do
  # Behaviors checked by BioRuby's test/unit/bio/db/fasta/test_format_qual.rb,
  # restated with original data. See LICENSES/coverage.md.
  describe "BioRuby layout" do
    it "fills lines of at most 70 characters by default" do
      text = write_qual(ramp)
      lines = text.lines

      lines.first.should eq(">RAMP01 score ramp")
      lines[1].should eq("-100 -99 -98 -97 -96 -95 -94 -93 -92 -91 -90 -89 -88 -87 -86 -85 -84")
      lines.last.should eq("79 80 81 82 83 84 85 86 87 88 89 90 91 92 93 94 95 96 97 98 99 100")
      lines.skip(1).each(&.size.should(be <= 70))
      lines.skip(1).join(' ').split.map(&.to_i).should eq((-100..100).to_a)
      ramp.output(:fasta_numeric).should eq(text)
    end

    it "fills lines of the given width, or writes one line" do
      narrow = write_qual(ramp, width: 35).lines.skip(1)
      narrow.each(&.size.should(be <= 35))
      narrow[0].should eq("-100 -99 -98 -97 -96 -95 -94 -93")
      narrow.last.should eq("99 100")

      write_qual(ramp, width: nil).should eq(">RAMP01 score ramp\n#{(-100..100).join(' ')}\n")
    end

    it "gives a score wider than the width a line of its own" do
      record = Bio::Sequence.new("ACG", entry_id: "w", quality_scores: [1, -100, 2])

      write_qual(record, width: 3).should eq(">w\n1\n-100\n2\n")
      write_qual(record, width: 1).should eq(">w\n1\n-100\n2\n")
    end

    it "converts Solexa scores to Phred for :qual" do
      solexa = ramp(:solexa)
      text = solexa.output(:qual)

      phred = read_qual(text).first.data.to_a
      phred.first(10).should eq([0, 0, 0, 0, 0, 0, 0, 0, 0, 0])
      phred[90..110].should eq([0, 1, 1, 1, 1, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 7, 8, 9, 10, 10]) # Solexa -10..10
      phred.last.should eq(100)
      text.should eq(write_qual(solexa, quality_score_type: :phred))
    end

    it "converts Phred scores to Solexa when asked" do
      phred = Bio::Sequence.new("ACGT", entry_id: "p", quality_scores: [1, 3, 10, 40], quality_score_type: :phred)

      write_qual(phred, quality_score_type: :solexa).should eq(">p\n-6 0 10 40\n")
      phred.to_qual(quality_score_type: :solexa).should eq(">p\n-6 0 10 40\n")
    end

    it "writes scores of unknown scale unchanged instead of guessing it" do
      unknown = ramp
      write_qual(unknown, quality_score_type: :solexa).should eq(write_qual(unknown))
      unknown.output(:qual).should eq(unknown.output(:fasta_numeric))
    end
  end

  describe "headers and records" do
    it "writes headers as the FASTA writer does" do
      write_qual(Bio::Sequence.new("A", entry_id: "id", definition: "a description", quality_scores: [5]))
        .should eq(">id a description\n5\n")
      write_qual(Bio::Sequence.new("", quality_scores: [5])).should eq(">\n5\n")
    end

    it "writes a record with no residues and no scores as a header alone" do
      write_qual(Bio::Sequence.new("", entry_id: "e")).should eq(">e\n")
    end

    it "rejects records it could not write back, naming QUAL" do
      expect_raises(ArgumentError, /Cannot write QUAL record "r": it has no quality scores/) do
        write_qual(Bio::Sequence.new("ACGT", entry_id: "r"))
      end
      expect_raises(ArgumentError, /Cannot write QUAL record: entry ID "a b"/) do
        write_qual(Bio::Sequence.new("", entry_id: "a b", quality_scores: [1]))
      end
      expect_raises(ArgumentError, /width must be positive/) { Bio::Fasta::QualWriter.new(IO::Memory.new, 0) }
      expect_raises(ArgumentError, /width must be positive/) { Bio::Fasta::QualFormatter.new(width: -1) }
    end

    it "writes any Bio::DB entry through to_biosequence" do
      entry = Bio::FastaNumericFormat.new(">q1 from file\n9 8\n7\n")
      String.build { |io| Bio::Fasta::QualWriter.new(io) << entry }.should eq(">q1 from file\n9 8 7\n")
      entry.output(:fasta_numeric).should eq(">q1 from file\n9 8 7\n")
    end
  end

  describe "QUAL parse → write → parse" do
    it "gives back equal entries at any width" do
      text = ">r1 first read\n40 40 30\n12\n>r2\n-5 0\n>empty\n>gi|9|gb|AB000004.1| paired\n1 2 3\n"
      parsed = read_qual(text)

      {nil, 1, 5, 70}.each do |width|
        written = write_qual(parsed.map(&.to_biosequence), width: width)
        reparsed = read_qual(written)
        reparsed.should eq(parsed)
        reparsed.map(&.to_biosequence).should eq(parsed.map(&.to_biosequence))
      end
    end

    it "is byte-stable once normalized" do
      normalized = write_qual(read_qual(">a  x \n 1\t2\n\n3").map(&.to_biosequence))

      normalized.should eq(">a  x\n1 2 3\n")
      write_qual(read_qual(normalized).map(&.to_biosequence)).should eq(normalized)
    end

    it "pairs FASTA and QUAL files into reads with scores" do
      fasta = ">r1 first\nACGT\n>r2\nGG\n"
      quals = ">r1 first\n40 40 30 12\n>r2\n9 35\n"

      reads = Bio::FlatFile.open(Bio::FastaFormat, IO::Memory.new(fasta)) do |sequences|
        Bio::FlatFile.open(Bio::FastaNumericFormat, IO::Memory.new(quals)) do |scores|
          sequences.zip(scores).map { |(read, score)| score.apply_to(read.to_biosequence, :phred) }.to_a
        end
      end

      reads.map(&.mask_with_quality_score(20, 'n').seq).should eq(["ACGn", "nG"])
      String.build { |io| reads.each { |read| io << read.to_qual } }.should eq(quals)
      String.build { |io| reads.each { |read| io << read.to_fasta } }.should eq(fasta)
    end
  end
end
