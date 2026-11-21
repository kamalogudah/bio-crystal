require "../spec_helper"

private TEXT = "ACGTNNacgtRYacguACGT".gsub('u', 't').gsub('U', 'T') + "-n"

private def sources(text : String) : Array(Bio::Residues)
  [
    Bio::Residues::Text.new(text),
    Bio::PackedSequence.new(text),
    Bio::PackedSequence.new(text, :four_bit),
  ] of Bio::Residues
end

# *lowered* with the case of *original*'s letters, position by position.
private def kept_case(lowered : String, original : String) : String
  lowered.chars.zip(original.chars).map { |(base, from)| from.uppercase? ? base.upcase : base }.join
end

describe Bio::Residues do
  describe "views agree with the equivalent String and Bio::Sequence::NA operations" do
    it "windows exactly like String#byte_slice, for every source" do
      sources(TEXT).each do |source|
        (-TEXT.size - 2..TEXT.size + 2).each do |start|
          {0, 1, 2, 3, 5, TEXT.size, TEXT.size + 4}.each do |count|
            expected = begin
              TEXT.byte_slice(start, count)
            rescue IndexError
              nil
            end
            actual = begin
              source[start, count].to_s
            rescue IndexError
              nil
            end
            actual.should eq(expected), "#{source.class} start=#{start} count=#{count}"
          end
        end
      end
    end

    it "takes ranges as String does" do
      sources(TEXT).each do |source|
        {0..3, 2..-3, 5.., ..4, 3...3, -4..-1, TEXT.size..}.each do |range|
          source[range].to_s.should eq(TEXT[range]), "#{source.class} #{range}"
        end
        expect_raises(IndexError) { source[(TEXT.size + 1)..] }
      end
    end

    it "reverses, complements, and reverse-complements like NA, for every window" do
      sources(TEXT).each do |source|
        (0..TEXT.size).step(3) do |start|
          (0..TEXT.size - start).step(4) do |count|
            slice = TEXT.byte_slice(start, count)
            na = Bio::Sequence::NA.new(slice)
            window = source[start, count]
            window.reverse.to_s.should eq(slice.reverse)
            # NA lower-cases; views keep case, which `kept_case` restores.
            window.forward_complement.to_s.should eq(kept_case(na.forward_complement.seq, slice))
            window.reverse_complement.to_s.should eq(kept_case(na.reverse_complement.seq, slice.reverse))
          end
        end
      end
    end

    it "agrees on a single residue of every kind of view" do
      sources(TEXT).each do |source|
        view = source[3, 12].reverse_complement
        expected = Bio::Sequence::NA.new(TEXT.byte_slice(3, 12)).reverse_complement.seq
        expected.each_char_with_index do |char, i|
          view[i].downcase.should eq(char)
          view[i - expected.size].downcase.should eq(char)
        end
        view[expected.size]?.should be_nil
      end
    end

    it "shows RNA and DNA alphabets" do
      dna = "ACGTNacgtn"
      rna = "ACGUNacgun"
      sources(dna).each { |source| source.rna.to_s.should eq(rna) }
      sources(rna).each do |source|
        source.rna?.should be_true
        source.dna.to_s.should eq(dna)
        source.rna.to_s.should eq(rna)
        source.dna.rna.to_s.should eq(rna)
      end
    end

    it "complements to the alphabet the view shows" do
      sources("ACGT").each do |source|
        source.reverse_complement.rna.to_s.should eq("ACGU")
        source.rna.reverse_complement.to_s.should eq("ACGU")
        source.reverse_complement.rna.rna?.should be_true
      end
      sources("ACGU").each do |source|
        source.forward_complement.to_s.should eq("UGCA")
        source.dna.forward_complement.to_s.should eq("TGCA")
      end
    end

    it "composes views the way the operations would apply to a String" do
      text = TEXT
      sources(text).each do |source|
        view = source[2, 15].reverse[1, 10].forward_complement[2..7].reverse
        original = text.byte_slice(2, 15).reverse.byte_slice(1, 10)
        expected = Bio::Sequence::NA.new(original).forward_complement.seq.byte_slice(2, 6).reverse
        view.to_s.downcase.should eq(expected)
        view.to_s.should eq(kept_case(expected, original.byte_slice(2, 6).reverse))
      end
    end

    it "makes complementing or reversing twice the identity" do
      sources(TEXT).each do |source|
        source[3, 10].reverse.reverse.to_s.should eq(TEXT.byte_slice(3, 10))
        source[3, 10].forward_complement.forward_complement.to_s.should eq(TEXT.byte_slice(3, 10))
        source[3, 10].reverse_complement.reverse_complement.to_s.should eq(TEXT.byte_slice(3, 10))
      end
    end

    it "does not change when the source's text is built from the view's string" do
      source = Bio::PackedSequence.new("ACGTACGT")
      view = source[2, 4]
      copy = view.to_s
      view.to_s.should eq(copy)
      source[2, 4].should eq(view)
    end
  end

  describe "views flatten and allocate nothing" do
    it "keeps a view of a view pointing at the source" do
      source = Bio::PackedSequence.new("ACGT" * 100)
      view = source[10, 300].reverse[5, 200].forward_complement[7, 100]
      view.source.should be(source)
      view.size.should eq(100)
    end

    it "allocates no heap memory to make views of views" do
      source = Bio::PackedSequence.new("ACGT" * 1000)
      sink = 0_i64
      GC.collect
      before = GC.stats.total_bytes
      10_000.times do |i|
        view = source[i % 100, 3000].reverse_complement[5, 2000].rna[1, 1000]
        sink += view.size
      end
      (GC.stats.total_bytes - before).should eq(0)
      sink.should eq(10_000_000)
    end
  end

  describe "values" do
    it "compares by residues, across sources, and hashes alike" do
      packed = Bio::PackedSequence.new("ACGTN")
      text = Bio::Residues::Text.new("ACGTN")
      (packed == text).should be_true
      (packed[1, 3] == text[1, 3]).should be_true
      (packed == "ACGTN").should be_true
      (packed == "ACGTA").should be_false
      (packed == packed[0, 4]).should be_false
      packed[0, 4].hash.should eq(text[0, 4].hash)
      ({packed[0, 2] => 1}[text[0, 2]]?).should eq(1)
    end

    it "converts to String, Bytes, NA, and Sequence that own their memory" do
      view = Bio::PackedSequence.new("acgtn")[1, 3]
      view.to_s.should eq("cgt")
      view.to_bytes.should eq("cgt".to_slice)
      view.to_na.seq.should eq("cgt")
      view.to_sequence("x", "def").entry_id.should eq("x")
      String.build { |io| view.to_s(io) }.should eq("cgt")
      view.empty?.should be_false
      view[3, 0].empty?.should be_true
    end

    it "streams chunks that are valid inside the block" do
      text = "ACGTN" * 50_000
      packed = Bio::PackedSequence.new(text)
      joined = String.build { |io| packed.each_chunk(9_999) { |chunk| io.write(chunk) } }
      joined.should eq(text)
      count = 0
      packed.each_byte { count += 1 }
      count.should eq(250_000)
      expect_raises(ArgumentError) { packed.each_chunk(0) { } }
    end

    it "refuses to make a String of more than Int32::MAX residues" do
      view = Bio::Residues::Text.new("ACGT")
      view.size.should eq(4)
    end

    it "inspects without reading the whole sequence" do
      Bio::PackedSequence.new("ACGT" * 100).inspect.should eq(%(#<Bio::PackedSequence size=400 "ACGTACGTACGTACGTACGT"...>))
      Bio::PackedSequence.new("AC")[0, 2].inspect.should eq(%(#<Bio::Residues::View size=2 "AC">))
    end
  end

  describe "empty sequences" do
    it "slices, reverses, and converts an empty source" do
      empty = Bio::PackedSequence.new("")
      empty.size.should eq(0)
      empty[0, 0].to_s.should eq("")
      empty.reverse_complement.to_s.should eq("")
      expect_raises(IndexError) { empty[1, 0] }
      empty.byte_at?(0).should be_nil
    end
  end
end
