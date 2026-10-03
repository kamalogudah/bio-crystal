require "log/spec"
require "../../../spec_helper"

# The GFF3 cases of BioRuby's test/unit/bio/db/test_gff.rb (pinned commit in
# LICENSES/provenance.md), restated with original records of the same shape.
# No upstream test source or data is copied; see LICENSES/coverage.md.

private FASTA_RESIDUES = "GATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACA" * 5

private FILE = <<-GFF + FASTA_RESIDUES.scan(/.{1,70}/).join('\n', &.[0]) + "\n"
  ##gff-version 3
  ##sequence-region scaf7 1 350
  scaf7\tASSEMBLY\tcontig\t1\t350\t.\t+\t.\tID=scaf7;Note=assembled scaffold
  scaf7\t.\tmRNA\t51\t180\t.\t+\t.\tID=tx1;Name=alpha;Note=first transcript
  scaf7\t.\tmRNA\t51\t240\t.\t+\t.\tID=tx1b;Name=alphaB;Note=longer isoform
  scaf7\t.\texon\t51\t110\t.\t+\t.\tID=ex1;Name=ex1;Alias=exon one;Parent=tx1,tx1b
  scaf7\t.\texon\t151\t180\t.\t+\t.\tID=ex2;Name=ex2;Alias=exon two;Parent=tx1
  scaf7\t.\texon\t211\t240\t.\t+\t.\tID=ex2b;Name=ex2b;Alias=exon two b;Parent=tx1b
  scaf7\t.\tMatch\t51\t73\t.\t.\t.\tID=hit1;Name=hit1;Target=EST77 2 22;Gap=M9 D2 M6 I1 M5
  ##FASTA
  >scaf7

  GFF

private def attributes(*pairs : {String, String | Array(String)}) : Array(Bio::GFF3::Attribute)
  pairs.map { |tag, value| Bio::GFF3::Attribute.new(tag, value.is_a?(String) ? [value] : value) }.to_a
end

private def one(line : String, *, lenient : Bool = false) : Bio::GFF3::Record
  Bio::GFF3::Reader.new(IO::Memory.new("##gff-version 3\n#{line}\n"), lenient: lenient).first
end

describe "BioRuby test_gff.rb (GFF3, restated)" do
  describe "TestGFF3" do
    it "test_const_version" do
      Bio::GFF3::VERSION.should eq(3)
    end

    it "test_sequence_regions and test_gff_version" do
      reader = Bio::GFF3::Reader.new(IO::Memory.new(FILE))
      reader.to_a
      reader.sequence_regions.should eq([Bio::GFF3::SequenceRegion.new("scaf7", Bio::Span.from_one_based(1, 350))])
      reader.version.should eq("3")
    end

    it "test_records" do
      records = Bio::GFF3::Reader.new(IO::Memory.new(FILE)).to_a
      records.size.should eq(7)

      records[0].should eq(Bio::GFF3::Record.new("scaf7", "contig", Bio::Span.from_one_based(1, 350), source: "ASSEMBLY",
        attributes: attributes({"ID", "scaf7"}, {"Note", "assembled scaffold"})))
      records[1].should eq(Bio::GFF3::Record.new("scaf7", "mRNA", Bio::Span.from_one_based(51, 180),
        attributes: attributes({"ID", "tx1"}, {"Name", "alpha"}, {"Note", "first transcript"})))
      records[3].should eq(Bio::GFF3::Record.new("scaf7", "exon", Bio::Span.from_one_based(51, 110),
        attributes: attributes({"ID", "ex1"}, {"Name", "ex1"}, {"Alias", "exon one"}, {"Parent", ["tx1", "tx1b"]})))
      match = Bio::GFF3::Record.new("scaf7", "Match", Bio::Span.from_one_based(51, 73, strand: :unstranded),
        attributes: attributes({"ID", "hit1"}, {"Name", "hit1"}, {"Target", "EST77 2 22"}, {"Gap", "M9 D2 M6 I1 M5"}))
      records[6].should eq(match)
      records[6].targets.to_a.should eq([Bio::GFF3::Target.new("EST77", Bio::Span.from_one_based(2, 22, strand: :unstranded))])
      records[6]["Gap"].should eq("M9 D2 M6 I1 M5")
    end

    it "test_sequences" do
      reader = Bio::GFF3::Reader.new(IO::Memory.new(FILE))
      sequences = reader.sequences.to_a
      sequences.size.should eq(1)
      sequences[0].entry_id.should eq("scaf7")
      sequences[0].seq.should eq(FASTA_RESIDUES)
    end
  end

  describe "TestGFF3Record" do
    line = "chrV\tYDB\tcentromere\t20001\t20120\t.\t+\t.\tID=CENV;Name=CENV;gene=CENV;Alias=CENV,demo%3B0002;" \
           "Note=Chromosome%20V%20centromere;dbxref=YDB:Y000001;Target=demo%2004 12 34 -,demo%2C05 56 78;" \
           "memo%3Dkey%3Bpart=12.5%25%09mark"
    record = one(line)

    it "test_seqname, test_source, test_feature" do
      record.seqid.should eq("chrV")
      record.source.should eq("YDB")
      record.type.should eq("centromere")
    end

    it "test_start and test_end (zero-based, half-open)" do
      record.span.start.should eq(20_000)
      record.span.stop.should eq(20_120)
      record.span.to_one_based.should eq({20_001, 20_120})
    end

    it "test_score, test_strand, test_frame" do
      record.score.should be_nil
      record.strand.should eq(Bio::Strand::Forward)
      record.phase.should be_nil
    end

    it "test_attributes" do
      record.attributes.to_a.should eq(attributes(
        {"ID", "CENV"}, {"Name", "CENV"}, {"gene", "CENV"}, {"Alias", ["CENV", "demo;0002"]},
        {"Note", "Chromosome V centromere"}, {"dbxref", "YDB:Y000001"},
        {"Target", ["demo 04 12 34 -", "demo,05 56 78"]}, {"memo=key;part", "12.5%\tmark"}))
      record.targets.to_a.should eq([
        Bio::GFF3::Target.new("demo 04", Bio::Span.from_one_based(12, 34, strand: :reverse)),
        Bio::GFF3::Target.new("demo,05", Bio::Span.from_one_based(56, 78, strand: :unstranded)),
      ])
    end

    it "test_id" do
      record.id.should eq("CENV")
    end
  end

  describe "TestGFF3RecordMisc" do
    it "test_attributes_none" do
      one("V\tydb\tgene\t30001\t30139\t.\t+\t.\t").attributes.should be_empty
      Log.capture("bio.gff3") do |logs|
        one("V\tydb\tgene\t30001\t30139\t.\t+\t.", lenient: true).attributes.should be_empty
        logs.next(:warn, /found 8/)
      end
      expect_raises(Bio::ParseError, /found 8/) { one("V\tydb\tgene\t30001\t30139\t.\t+\t.") }
    end

    it "test_attributes_one" do
      one("V\tydb\tgene\t30001\t30139\t.\t+\t.\tID=CENV").attributes.to_a.should eq(attributes({"ID", "CENV"}))
    end

    it "test_attributes_with_escaping" do
      one("V\tydb\tgene\t30001\t30139\t.\t+\t.\tID=CENV;gene=CENV%3Bx;Note=Chromosome V Centromere")
        .attributes.to_a.should eq(attributes({"ID", "CENV"}, {"gene", "CENV;x"}, {"Note", "Chromosome V Centromere"}))
    end

    it "test_score" do
      one("ctg9\tsrc\tmatch\t101\t433\t2e-15\t-\t.\tID=s1").score.should eq(2e-15)
    end

    it "test_phase" do
      one("ctg9\tsrc\tCDS\t101\t433\t.\t-\t1\tID=p1").phase.should eq(1)
    end

    it "test_id_set (an absent ID)" do
      one("ctg9\tsrc\tCDS\t101\t433\t2e-15\t-\t1\tNAME=p2").id.should be_nil
    end

    it "test_id_multiple and test_id_multiple2" do
      ["ID=p3,p4", "ID=p3;ID=p4"].each do |column|
        text = "ctg9\tsrc\tCDS\t101\t433\t.\t-\t1\t#{column}"
        expect_raises(Bio::ParseError, /Feature has 2 IDs/) { one(text) }
        Log.capture("bio.gff3") do |logs|
          record = one(text, lenient: true)
          record.id.should eq("p3")
          record.values("ID").should eq(["p3", "p4"])
          logs.next(:warn, /Feature has 2 IDs/)
        end
      end
    end

    it "test_initialize_9" do
      record = Bio::GFF3::Record.new("ctg9", "exon", Bio::Span.from_one_based(1, 300), source: "demo",
        attributes: attributes({"ID", "ctg9"}, {"Note", "made in code"}))
      record.seqid.should eq("ctg9")
      record.source.should eq("demo")
    end
  end

  describe "TestGFF3RecordEscape" do
    it "test_unescape" do
      Bio::GFF3.unescape("X%3CY%09Z%3D50%25%3Bp%3Dq%2Cr%2Cs%20t").should eq("X<Y\tZ=50%;p=q,r,s t")
    end
  end

  describe "TestGFF3RecordTarget" do
    it "test_parse, test_target_id, test_start, test_end, test_strand" do
      first = Bio::GFF3::Target.parse("WXYZ9876 45 67 +")
      first.target_id.should eq("WXYZ9876")
      first.span.to_one_based.should eq({45, 67})
      first.span.strand.should eq(Bio::Strand::Forward)

      second = Bio::GFF3::Target.parse(Bio::GFF3.unescape("%3CQ%20R%3DS%3BT%25%2CU%09V") + " 12 34")
      second.target_id.should eq("<Q R=S;T%,U\tV")
      second.span.to_one_based.should eq({12, 34})
      second.span.strand.should eq(Bio::Strand::Unstranded)

      expect_raises(ArgumentError) { Bio::GFF3::Target.parse("") }
      Bio::GFF3::Target.parse?("x 1").should be_nil
      Bio::GFF3::Target.parse?("x 0 3").should be_nil
      Bio::GFF3::Target.parse?("x 1 3 .").should be_nil
    end
  end

  describe "TestGFF3SequenceRegion" do
    it "test_parse, test_seqid, test_start, test_end" do
      plain = Bio::GFF3::SequenceRegion.parse("##sequence-region WXYZ9876 45 67")
      plain.seqid.should eq("WXYZ9876")
      plain.span.to_one_based.should eq({45, 67})

      escaped = Bio::GFF3::SequenceRegion.parse("##sequence-region %3CQ%20R%3DS%3BT%25%2CU%09V 12 34")
      escaped.should eq(Bio::GFF3::SequenceRegion.new("<Q R=S;T%,U\tV", Bio::Span.from_one_based(12, 34)))
      Bio::GFF3::SequenceRegion.parse("chr1 1 9").seqid.should eq("chr1")

      expect_raises(ArgumentError) { Bio::GFF3::SequenceRegion.parse("##sequence-region") }
    end
  end

  describe "TestGFF3MetaData" do
    it "test_parse, test_directive, test_data" do
      directive = Bio::GFF3::Directive.parse("##attribute-ontology https://example.org/ontology/attrs.obo?rev=2")
      directive.should eq(Bio::GFF3::Directive.new("attribute-ontology", "https://example.org/ontology/attrs.obo?rev=2"))
      directive.name.should eq("attribute-ontology")
      directive.data.should eq("https://example.org/ontology/attrs.obo?rev=2")
      Bio::GFF3::Directive.parse("##species https://example.org/taxon?id=6239").name.should eq("species")
      expect_raises(ArgumentError) { Bio::GFF3::Directive.parse("#comment") }
    end
  end
end
