require "../spec_helper"

# Deterministic residues over *alphabet*, in runs, so exception and case runs
# of every length occur.
private def random_residues(seed : UInt64, size : Int32, alphabet : String) : String
  state = seed
  next_value = -> {
    state ^= state >> 12
    state ^= state << 25
    state ^= state >> 27
    (state &* 0x2545F4914F6CDD1D_u64) >> 33
  }
  String.build do |io|
    while io.bytesize < size
      letter = alphabet[next_value.call % alphabet.size]
      run = {1, 1, 1, 2, 3, 7}[next_value.call % 6]
      run.times { io << letter if io.bytesize < size }
    end
  end
end

private IUPAC = "ACGTRYSWKMBDHVN-acgtrysw kmbdhvn-".delete(' ')
private DNA    = "ACGTNNacgtnRY-"

# Every (start, count) a String slice accepts or rejects, for sizes around
# the 4- and 8-residue byte boundaries.
private def each_slice_case(size : Int32, & : Int32, Int32 ->)
  (-size - 2..size + 2).each do |start|
    {0, 1, 2, 3, 4, 5, 8, size, size + 3}.each { |count| yield start, count }
  end
end

describe Bio::PackedSequence do
  describe "round trip" do
    {Bio::PackedSequence::Encoding::TwoBit, Bio::PackedSequence::Encoding::FourBit}.each do |encoding|
      it "stores #{encoding} residues exactly" do
        [0, 1, 2, 3, 4, 5, 7, 8, 9, 63, 64, 65, 300].each do |size|
          text = random_residues(size.to_u64 + 11, size, DNA)
          packed = Bio::PackedSequence.new(text, encoding)
          packed.size.should eq(size)
          packed.to_s.should eq(text)
          packed.to_bytes.should eq(text.to_slice)
        end
      end

      it "agrees with String on every slice, including out-of-range ones (#{encoding})" do
        text = random_residues(7_u64, 41, DNA)
        packed = Bio::PackedSequence.new(text, encoding)
        each_slice_case(text.size) do |start, count|
          expected = begin
            text.byte_slice(start, count)
          rescue IndexError
            nil
          end
          actual = begin
            packed[start, count].to_s
          rescue IndexError
            nil
          end
          actual.should eq(expected), "start=#{start} count=#{count}"
        end
      end

      it "agrees with String on every residue, with negative indices (#{encoding})" do
        text = random_residues(3_u64, 37, DNA)
        packed = Bio::PackedSequence.new(text, encoding)
        (-40..40).each do |index|
          expected = text.byte_at?(index)
          packed.byte_at?(index).should eq(expected)
          packed[index]?.should eq(expected.try(&.unsafe_chr))
        end
        expect_raises(IndexError) { packed[37] }
        expect_raises(IndexError) { packed[-38] }
      end
    end

    it "keeps every IUPAC code, gap, and case in four bits" do
      text = IUPAC * 3
      packed = Bio::PackedSequence.new(text, :four_bit)
      packed.to_s.should eq(text)
      packed.exception_runs.should eq(0)
      text.each_char_with_index { |char, i| packed[i].should eq(char) }
    end

    it "keeps any byte in two bits through the exception list" do
      text = "ACGT*..xyzNNNN\x00\x7fACGT"
      packed = Bio::PackedSequence.new(text)
      packed.to_s.should eq(text)
      (0...text.bytesize).each { |i| packed.byte_at(i).should eq(text.to_unsafe[i]) }
    end

    it "agrees with String on ranges over random content" do
      text = random_residues(99_u64, 500, IUPAC)
      {Bio::PackedSequence::Encoding::FourBit}.each do |encoding|
        packed = Bio::PackedSequence.new(text, encoding)
        (0..text.size).step(7) do |start|
          (0..text.size - start).step(13) do |count|
            packed[start, count].to_s.should eq(text.byte_slice(start, count))
          end
        end
      end
    end
  end

  describe "ambiguity and case" do
    it "records an N run as one exception and a soft-masked run as one case run" do
      packed = Bio::PackedSequence.new("ACGT" + "N" * 1000 + "acgtn" * 1 + "ACGT")
      packed.exception_runs.should eq(2) # the N run and the lower-case n
      packed.lowercase_runs.should eq(1)
      packed.to_s.should eq("ACGT" + "N" * 1000 + "acgtn" + "ACGT")
    end

    it "does not split a case run at a non-letter" do
      packed = Bio::PackedSequence.new("acg-tn.ac")
      packed.lowercase_runs.should eq(1)
      packed.to_s.should eq("acg-tn.ac")
    end

    it "reads a boundary inside a run of N, and one that starts and ends exactly on it" do
      text = "ACGTNNNNNNNNACGT"
      packed = Bio::PackedSequence.new(text)
      {0, 3, 4, 5, 11, 12, 13}.each do |start|
        {1, 2, 7, 8, 9}.each do |count|
          next if start + count > text.size
          packed[start, count].to_s.should eq(text[start, count])
        end
      end
    end

    it "gives ambiguity the same complement as Bio::Sequence::NA" do
      text = "ACGTRYSWKMBDHVNacgtryswkmbdhvn"
      packed = Bio::PackedSequence.new(text, :four_bit)
      # NA lower-cases its residues; the view keeps case.
      result = packed.reverse_complement.to_s
      result.downcase.should eq(Bio::Sequence::NA.new(text).reverse_complement.seq)
      result.should eq(Bio::Sequence::NA.new(text).reverse_complement.seq.chars.zip(text.reverse.chars)
        .map { |(base, original)| original.uppercase? ? base.upcase : base }.join)
    end
  end

  describe "run index (long sequences with many runs)" do
    # Runs of N and of lower case that start and end on, and around, every
    # 4,096-residue bucket boundary, plus a dense stretch with a run every
    # other residue.
    it "agrees with String at every position and over random windows" do
      text = String.build do |io|
        5.times do |bucket|
          io << "ACGT" * 1020 # 4,080 residues
          io << "ac" << "NNNN" << "gt" << "nn" << "AC" # 12: crosses the boundary at (bucket + 1) * 4,096
        end
        io << "AN" * 3_000 << "acgtnACGTn" * 500
        io << "n" * 9_000 << "ACGT"
      end
      [Bio::PackedSequence::Encoding::TwoBit, Bio::PackedSequence::Encoding::FourBit].each do |encoding|
        next if encoding.four_bit? && text.includes?('X')
        packed = Bio::PackedSequence.new(text, encoding)
        packed.exception_runs.should be > 3_000 if encoding.two_bit?
        packed.lowercase_runs.should be > 500
        text.bytesize.times { |i| packed.byte_at(i).should eq(text.to_unsafe[i]) }
        state = 12345_u64
        500.times do
          state = state &* 6364136223846793005_u64 &+ 1442695040888963407_u64
          start = ((state >> 33) % text.bytesize).to_i32
          count = ((state >> 13) % 9_000).to_i32
          packed[start, count].to_s.should eq(text.byte_slice(start, count))
        end
        packed.to_s.should eq(text)
      end
    end

    it "indexes a sequence that ends exactly on a bucket boundary" do
      text = "ACGTN" * 2_048 * 2 # 20,480 residues; the last position is 20,479
      text = text.byte_slice(0, 8_192) + "n" * 4_096 + "ACGT" * 1_024
      packed = Bio::PackedSequence.new(text)
      packed.to_s.should eq(text)
      packed.byte_at(-1).should eq('T'.ord)
      packed.byte_at(8_192).should eq('n'.ord)
      packed.byte_at(12_287).should eq('n'.ord)
      packed.byte_at(12_288).should eq('A'.ord)
    end
  end

  describe "RNA" do
    it "detects U and stores it in the T code" do
      packed = Bio::PackedSequence.new("ACGUNacgu")
      packed.rna?.should be_true
      packed.to_s.should eq("ACGUNacgu")
      Bio::PackedSequence.new("ACGUN", :four_bit).to_s.should eq("ACGUN")
    end

    it "raises for a sequence that mixes T and U, or contradicts the declared alphabet" do
      expect_raises(ArgumentError, /mixes t and u/) { Bio::PackedSequence.new("ACGTU") }
      expect_raises(ArgumentError, /mixes t and u/) { Bio::PackedSequence.new("ACGU", :four_bit, rna: false) }
      expect_raises(ArgumentError, /mixes t and u/) { Bio::PackedSequence.new("ACGT", rna: true) }
    end
  end

  describe "four-bit limits" do
    it "rejects a residue outside the IUPAC alphabet, naming it and its position" do
      expect_raises(ArgumentError, /'X' at position 3 cannot be stored in four bits/) do
        Bio::PackedSequence.new("ACGXT", :four_bit)
      end
    end

    it "is unusable after an error" do
      builder = Bio::PackedSequence::Builder.new(:four_bit)
      expect_raises(ArgumentError) { builder << "AC*" }
      expect_raises(ArgumentError, /already been used/) { builder << "AC" }
    end
  end

  describe "size" do
    it "packs two-bit residues four to a byte and four-bit two to a byte" do
      Bio::PackedSequence.new("ACGTACGTA").data.size.should eq(3)
      Bio::PackedSequence.new("ACGTA", :four_bit).data.size.should eq(3)
      Bio::PackedSequence.new("").data.size.should eq(0)
    end

    it "uses about a quarter of a String's memory for clean DNA" do
      text = random_residues(5_u64, 100_000, "ACGT")
      Bio::PackedSequence.new(text).bytesize.should be <= 25_000
      Bio::PackedSequence.new(text, :four_bit).bytesize.should eq(50_000)
    end

    it "is read-only" do
      Bio::PackedSequence.new("ACGT").data.read_only?.should be_true
    end
  end

  describe Bio::PackedSequence::Builder do
    it "agrees whether the residues arrive at once or in pieces of any size" do
      text = random_residues(21_u64, 200, DNA)
      whole = Bio::PackedSequence.new(text)
      {1, 2, 3, 5, 64, 199}.each do |piece|
        builder = Bio::PackedSequence::Builder.new
        position = 0
        while position < text.bytesize
          take = Math.min(piece, text.bytesize - position)
          builder << text.to_slice[position, take]
          position += take
        end
        builder.size.should eq(200)
        built = builder.build
        built.to_s.should eq(text)
        built.exception_runs.should eq(whole.exception_runs)
        built.lowercase_runs.should eq(whole.lowercase_runs)
      end
    end

    it "grows without a capacity hint and trims with an oversized one" do
      text = "ACGT" * 1000
      Bio::PackedSequence::Builder.new.<<(text).build.data.size.should eq(1000)
      Bio::PackedSequence::Builder.new(capacity: 1_000_000).<<(text).build.data.size.should eq(1000)
    end

    it "cannot be used after build" do
      builder = Bio::PackedSequence::Builder.new
      builder << "ACGT"
      builder.build
      expect_raises(ArgumentError, /already been used/) { builder << "A" }
      expect_raises(ArgumentError, /already been used/) { builder.build }
    end

    it "keeps a case run and an exception run that continue across pieces" do
      builder = Bio::PackedSequence::Builder.new
      builder << "ACnn" << "nnac" << "gtAC"
      packed = builder.build
      packed.to_s.should eq("ACnnnnacgtAC")
      packed.exception_runs.should eq(1)
    end

    it "rejects a negative capacity" do
      expect_raises(ArgumentError) { Bio::PackedSequence::Builder.new(capacity: -1) }
    end
  end

  describe "constructors" do
    it "packs a Sequence, an NA, and any other residues object" do
      Bio::PackedSequence.new(Bio::Sequence.new("acgtn")).to_s.should eq("acgtn")
      Bio::PackedSequence.new(Bio::Sequence::NA.new("acgtn")).to_s.should eq("acgtn")
      Bio::PackedSequence.new(Bio::Residues::Text.new("ACGTNN"), :four_bit).to_s.should eq("ACGTNN")
    end
  end
end
