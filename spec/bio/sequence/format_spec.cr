require "../../spec_helper"

private class Upcased < Bio::Sequence::Format::Formatter
  def write(record : Bio::Sequence, io : IO) : Nil
    io << record.seq.upcase
  end
end

private def read_fasta(text : String) : Array(Bio::Sequence)
  Bio::Fasta::Reader.new(IO::Memory.new(text)).to_a
end

describe Bio::Sequence::Format do
  record = Bio::Sequence.new("ACGT" * 40, entry_id: "s1", definition: "s1 demo record")

  describe "FASTA" do
    it "gives the same text as the direct FASTA writer" do
      direct = String.build { |io| Bio::Fasta::Writer.new(io).write(record) }

      record.output(:fasta).should eq(direct)
      record.output.should eq(direct)
      record.to_fasta.should eq(direct)
    end

    it "reads back as the same biological record as direct writer output" do
      direct = String.build { |io| Bio::Fasta::Writer.new(io) << record }

      read_fasta(record.output(:fasta)).should eq([record])
      read_fasta(record.output(:fasta)).should eq(read_fasta(direct))
    end

    it "writes to an IO" do
      io = IO::Memory.new
      record.output(io, :fasta)

      io.to_s.should eq(record.to_fasta)
    end

    it "takes options through a FASTA formatter" do
      formatter = Bio::Fasta::Formatter.new(width: 50)

      record.output(formatter).should eq(String.build { |io| Bio::Fasta::Writer.new(io, 50) << record })
      record.output(Bio::Fasta::Formatter.new(width: nil)).should eq(">s1 demo record\n#{"ACGT" * 40}\n")

      io = IO::Memory.new
      record.output(io, formatter)
      io.to_s.should eq(record.to_fasta(50))
    end

    it "rejects a non-positive width" do
      expect_raises(ArgumentError, /width/) { Bio::Fasta::Formatter.new(width: 0) }
    end

    it "raises the writer's errors before writing anything" do
      io = IO::Memory.new
      bad = Bio::Sequence.new("AC1GT", entry_id: "bad")

      expect_raises(ArgumentError, /invalid residue '1'/) { bad.output(io, :fasta) }
      io.size.should eq(0)
      expect_raises(ArgumentError, /whitespace/) { Bio::Sequence.new("A", entry_id: "a b").output(:fasta) }
    end
  end

  it "writes raw residues without a header or newline" do
    record.output(:raw).should eq(record.seq)
    Bio::Sequence.new("").output(:raw).should eq("")
  end

  it "matches format names without regard to case" do
    record.output("FASTA").should eq(record.output(:fasta))
    record.output("Raw").should eq(record.seq)
    Bio::Sequence::Format.registered?(:FASTA).should be_true
  end

  it "lists the registered formats" do
    Bio::Sequence::Format.names.should contain("fasta")
    Bio::Sequence::Format.names.should contain("raw")
    record.list_output_formats.should eq(Bio::Sequence::Format.names)
  end

  describe "unknown formats" do
    it "raises a typed error naming the format and the known ones" do
      error = expect_raises(Bio::UnknownFormatError, /Unknown output format "genbank" \(known: .*fasta/) do
        record.output(:genbank)
      end

      error.name.should eq("genbank")
      error.known.should eq(Bio::Sequence::Format.names)
      error.should be_a(Bio::Error)
    end

    it "raises before writing to an IO" do
      io = IO::Memory.new

      expect_raises(Bio::UnknownFormatError) { record.output(io, "nope") }
      io.size.should eq(0)
    end

    it "is not found by lookup with []?" do
      Bio::Sequence::Format[:nope]?.should be_nil
      Bio::Sequence::Format.registered?("").should be_false
      expect_raises(Bio::UnknownFormatError) { Bio::Sequence::Format[""] }
    end
  end

  describe ".register" do
    it "adds a format that output dispatches to, and replaces one by name" do
      Bio::Sequence::Format.register(:spec_upcased, Upcased.new)
      Bio::Sequence.new("acgt").output(:spec_upcased).should eq("ACGT")
      Bio::Sequence::Format.names.should contain("spec_upcased")

      Bio::Sequence::Format.register("SPEC_UPCASED", Bio::Sequence::Format::Raw.new)
      Bio::Sequence.new("acgt").output(:spec_upcased).should eq("acgt")
      Bio::Sequence::Format.names.count("spec_upcased").should eq(1)
    end

    it "rejects an empty name" do
      expect_raises(ArgumentError, /empty/) { Bio::Sequence::Format.register("", Upcased.new) }
    end
  end
end
