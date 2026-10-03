require "../../../spec_helper"

# The FASTQ example files of Cock et al., Nucleic Acids Research 38:1767
# (2010); see spec/fixtures/fastq/README.txt. Expected scores are computed
# from the published character offsets.

private ENCODINGS = {
  "sanger"   => Bio::Fastq::Encoding::Sanger,
  "solexa"   => Bio::Fastq::Encoding::Solexa,
  "illumina" => Bio::Fastq::Encoding::Illumina13,
}

# Example name => the variant of its `NAME_original_VARIANT.fastq` file.
private ORIGINALS = {
  "longreads"           => "sanger",
  "wrapping"            => "sanger",
  "misc_dna"            => "sanger",
  "misc_rna"            => "sanger",
  "sanger_full_range"   => "sanger",
  "solexa_full_range"   => "solexa",
  "illumina_full_range" => "illumina",
}

private def reference_path(name : String) : String
  fixture_path("fastq", "#{name}.fastq")
end

private def read_reference(name : String, encoding : Bio::Fastq::Encoding) : Array(Bio::Sequence)
  Bio::Fastq::Reader.open(reference_path(name), encoding: encoding, &.to_a)
end

private def original(name : String) : Array(Bio::Sequence)
  read_reference("#{name}_original_#{ORIGINALS[name]}", ENCODINGS[ORIGINALS[name]])
end

private def write_all(records : Enumerable(Bio::Sequence), encoding : Bio::Fastq::Encoding, **options) : String
  String.build do |io|
    writer = Bio::Fastq::Writer.new(io, **options, encoding: encoding)
    records.each { |record| writer << record }
  end
end

# The title, residues, and quality characters of each four-line record, read
# without the parser under test.
private def plain_records(name : String) : Array({String, String, String})
  File.read(reference_path(name)).lines.each_slice(4).map { |(title, seq, _plus, quality)| {title[1..], seq, quality} }.to_a
end

describe "FASTQ reference files (Cock et al. 2010)" do
  describe "valid files" do
    ORIGINALS.each do |name, variant|
      it "reads #{name}_original_#{variant} as #{variant}, through Reader and Bio::FlatFile alike" do
        records = original(name)
        entries = Bio::Fastq.open(reference_path("#{name}_original_#{variant}"), encoding: ENCODINGS[variant], &.to_a)

        records.should_not be_empty
        entries.map(&.to_biosequence).should eq(records)
        records.each { |record| record.quality_scores.try(&.size).should eq(record.size) }
      end

      ENCODINGS.each do |target, encoding|
        it "converts #{name} to #{target} exactly as #{name}_as_#{target}.fastq" do
          write_all(original(name), encoding).should eq(File.read(reference_path("#{name}_as_#{target}")))
        end
      end
    end

    it "decodes every character with its variant's offset" do
      {"sanger" => 33, "solexa" => 64, "illumina" => 64}.each do |variant, offset|
        {"#{variant}_full_range_as_#{variant}", "longreads_as_#{variant}"}.each do |name|
          records = read_reference(name, ENCODINGS[variant])

          records.zip(plain_records(name)) do |record, (title, seq, quality)|
            record.definition.should eq(title)
            record.seq.should eq(seq)
            record.quality_scores.try(&.to_a).should eq(quality.bytes.map(&.to_i32.-(offset)))
            scores = record.quality_scores || raise "no scores"
            record.error_probabilities.should eq(
              Bio::Sequence::QualityScore.error_probabilities(scores, ENCODINGS[variant].quality_score_type))
          end
        end
      end
    end

    it "covers each variant's full score range" do
      {"sanger" => -> { (0..93).to_a }, "solexa" => -> { (-5..62).to_a }, "illumina" => -> { (0..62).to_a }}.each do |variant, range|
        records = read_reference("#{variant}_full_range_original_#{variant}", ENCODINGS[variant])

        records[0].quality_scores.try(&.to_a).should eq(range.call)
        records[1].quality_scores.try(&.to_a).should eq(range.call.reverse)
      end
    end

    it "reads every converted file back to the converted scores" do
      ORIGINALS.each_key do |name|
        records = original(name)
        ENCODINGS.each do |target, encoding|
          converted = read_reference("#{name}_as_#{target}", encoding)

          converted.map(&.seq).should eq(records.map(&.seq))
          converted.map(&.definition).should eq(records.map(&.definition))
          expected = records.map do |record|
            scores = record.convert_quality_scores(encoding.quality_score_type).quality_scores || raise "no scores"
            scores.map(&.clamp(encoding.min_score, encoding.max_score)).to_a
          end
          converted.map(&.quality_scores.try(&.to_a)).should eq(expected)
        end
      end
    end

    it "rejects each full-range file in the variants that cannot hold it" do
      {
        "sanger_full_range_original_sanger" => {"solexa", "illumina"},
        "solexa_full_range_original_solexa" => {"illumina"},
        "longreads_original_sanger"         => {"solexa", "illumina"},
      }.each do |name, variants|
        variants.each do |variant|
          expect_raises(Bio::ParseError, /outside the #{Regex.escape(ENCODINGS[variant].label)} range/) do
            read_reference(name, ENCODINGS[variant])
          end
        end
      end
      # Valid in all three, which is why the variant is never guessed.
      ENCODINGS.each_value { |encoding| read_reference("illumina_full_range_original_illumina", encoding).size.should eq(2) }
      read_reference("solexa_full_range_original_solexa", :sanger).size.should eq(2)
    end

    it "writes longreads back byte for byte with titles repeated and lines wrapped at 80" do
      Bio::FlatFile.open(Bio::Fastq, reference_path("longreads_original_sanger")) do |file|
        file.each do |entry|
          raw = file.entry_raw || raise "no entry"
          output = entry.with_encoding(:sanger).to_biosequence.to_fastq(:sanger, width: 80, repeat_title: true)

          output.should eq(raw)
          Bio::Fastq.new(output, encoding: :sanger).should eq(entry.with_encoding(:sanger))
        end
      end
    end

    it "keeps titles, mixed case, and quality lines starting with '@' or '+' in longreads and wrapping" do
      longreads = original("longreads")
      longreads.size.should eq(10)
      longreads.first.entry_id.should eq("FSRRS4401BE7HA")
      longreads.first.definition.should eq("FSRRS4401BE7HA [length=395] [gc=36.46] [flows=800] " \
                                           "[phred_min=0] [phred_max=40] [trimmed_length=95]")
      longreads.first.seq.should start_with("tcagTTAAGATGGGAT")
      longreads.first.na.size.should eq(395)

      wrapping = original("wrapping")
      wrapping.map(&.size).should eq([135, 131, 144])
      wrapping.map(&.seq).should eq(read_reference("wrapping_as_sanger", :sanger).map(&.seq))
    end

    it "masks low-quality residues of wrapping as quality scores say" do
      record = original("wrapping").first
      scores = record.quality_scores || raise "no scores"

      {20 => 'n', 60 => 'x'}.each do |threshold, mask|
        expected = String.build do |io|
          record.seq.each_char_with_index { |char, index| io << (scores[index] < threshold ? mask : char) }
        end
        record.mask_with_quality_score(threshold, mask).seq.should eq(expected)
      end
      record.mask_with_quality_score(60, 'n').seq.should eq("n" * 135)
      entry = Bio::Fastq.open(reference_path("wrapping_original_sanger"), encoding: :sanger, &.first)
      entry.mask(20).should eq(record.mask_with_quality_score(20, 'n'))
      record.mask_with_quality_score(20, "").seq.size.should eq(scores.count(&.>=(20)))
      record.mask_with_quality_score(20, "-*-").seq.size.should eq(135 + 2 * scores.count(&.<(20)))
    end
  end

  describe "invalid files" do
    # Name => {valid records before the bad one, line of the error, message}.
    errors = {
      "error_diff_ids"       => {2, 11, "'+' line \"SLXA-B3_649_FC8437_R1_1_1_850_124\" does not repeat the title"},
      "error_double_qual"    => {3, 13, "Expected '@' at the start of a record, found '+'"},
      "error_double_seq"     => {3, 15, "Expected a '+' line before the next record"},
      "error_long_qual"      => {3, 16, "26 quality characters for 25 residues"},
      "error_no_qual"        => {0, 5, "34 quality characters for 25 residues"},
      "error_qual_del"       => {3, 16, "Invalid quality character byte 0x7F"},
      "error_qual_escape"    => {4, 20, "Invalid quality character byte 0x1B"},
      "error_qual_null"      => {0, 4, "Invalid quality character byte 0x00"},
      "error_qual_space"     => {3, 16, "Invalid quality character byte 0x20"},
      "error_qual_tab"       => {4, 20, "Invalid quality character byte 0x09"},
      "error_qual_unit_sep"  => {2, 12, "Invalid quality character byte 0x1F"},
      "error_qual_vtab"      => {0, 4, "Invalid quality character byte 0x0B"},
      "error_short_qual"     => {2, 13, "58 quality characters for 25 residues"},
      "error_spaces"         => {0, 2, "Invalid sequence character byte 0x20"},
      "error_tabs"           => {0, 2, "Invalid sequence character byte 0x09"},
      "error_trunc_at_plus"  => {4, 20, "Record ends before its '+' line"},
      "error_trunc_at_qual"  => {4, 20, "Record ends with 0 quality characters for 25 residues"},
      "error_trunc_at_seq"   => {4, 19, "Record ends before its '+' line"},
      "error_trunc_in_plus"  => {4, 19, "Record ends with 0 quality characters for 25 residues"},
      "error_trunc_in_qual"  => {4, 21, "Record ends with 24 quality characters for 25 residues"},
      "error_trunc_in_seq"   => {4, 18, "Record ends before its '+' line"},
      "error_trunc_in_title" => {4, 17, "Record ends before its '+' line"},
    }

    it "covers every error file" do
      Dir.glob(File.join(FIXTURES_ROOT, "fastq", "error_*.fastq")).map { |path| File.basename(path, ".fastq") }.sort!
        .should eq(errors.keys.sort!)
    end

    errors.each do |name, (valid, line, message)|
      it "rejects #{name} in every variant, after its valid records, with the line and entry" do
        ENCODINGS.each_value do |encoding|
          count = 0
          error = expect_raises(Bio::ParseError, message) do
            Bio::Fastq::Reader.open(reference_path(name), encoding: encoding, &.each { count += 1 })
          end

          count.should eq(valid)
          error.format.should eq("FASTQ")
          error.line_number.should eq(line)
          error.byte_offset.should_not be_nil
          # Lines before a record are not part of any entry.
          error.entry_id.try &.should start_with("SLXA-B3_649_FC8437_R1_1_1_")
        end

        count = 0
        expect_raises(Bio::ParseError, message) do
          Bio::FlatFile.open(Bio::Fastq, reference_path(name), &.each { count += 1 })
        end
        count.should eq(valid)
      end
    end

    it "reads on past a record whose characters are invalid, through Bio::FlatFile" do
      Bio::FlatFile.open(Bio::Fastq, reference_path("error_qual_del")) do |file|
        3.times { file.next.should be_a(Bio::Fastq) }
        expect_raises(Bio::ParseError, "0x7F") { file.next }
        file.next.as(Bio::Fastq).entry_id.should eq("SLXA-B3_649_FC8437_R1_1_1_183_714")
        file.next.should be_a(Iterator::Stop)
      end
    end
  end
end
