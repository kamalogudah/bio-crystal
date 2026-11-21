require "../../spec_helper"
require "compress/gzip"
require "../../../src/bio-crystal/bio/search_io/xml"

private alias SIO = Bio::SearchIO

# A PSL header and no rows.
private PSL_HEADER = File.read(fixture_path("blat", "mrna.psl")).lines.first(5).join('\n') + "\n"

private def hmmer3(name : String) : String
  File.read(fixture_path("search_io", "hmmer3", name))
end

describe Bio::SearchIO do
  describe ".detect" do
    it "recognizes each layout" do
      {fixture_path("blast", "blastn.txt")                     => SIO::Format::BlastText,
       fixture_path("blast", "blastn.tsv")                     => SIO::Format::BlastTabular,
       fixture_path("blast", "blastn.commented.tsv")           => SIO::Format::BlastTabular,
       fixture_path("blast", "blastn.xml")                     => SIO::Format::BlastXML,
       fixture_path("blast", "wublastp.txt")                   => SIO::Format::WuBlast,
       fixture_path("hmmer", "bioruby", "hmmpfam.out")         => SIO::Format::Hmmer2,
       fixture_path("hmmer", "bioruby", "hmmsearch.out")       => SIO::Format::Hmmer2,
       fixture_path("search_io", "hmmer3", "hmmsearch.out")    => SIO::Format::Hmmer3Text,
       fixture_path("search_io", "hmmer3", "hmmscan.out")      => SIO::Format::Hmmer3Text,
       fixture_path("search_io", "hmmer3", "hmmsearch.tbl")    => SIO::Format::Hmmer3Tblout,
       fixture_path("search_io", "hmmer3", "hmmsearch.domtbl") => SIO::Format::Hmmer3Domtblout,
       fixture_path("search_io", "hmmer3", "hmmscan.domtbl")   => SIO::Format::Hmmer3Domtblout,
       fixture_path("fasta_search", "fasta36-m10.txt")         => SIO::Format::Fasta,
       fixture_path("blat", "mrna.psl")                        => SIO::Format::BlatPsl,
       fixture_path("blat", "mrna-nohead.psl")                 => SIO::Format::BlatPsl,
       fixture_path("blat", "protein.pslx")                    => SIO::Format::BlatPsl,
       fixture_path("search_io", "exonerate", "p2g.out")       => SIO::Format::Exonerate,
       fixture_path("search_io", "exonerate", "cigar.out")     => SIO::Format::Exonerate,
       fixture_path("search_io", "hhsuite", "query.hhr")       => SIO::Format::Hhr,
       fixture_path("search_io", "interproscan", "toy.xml")    => SIO::Format::InterProScanXML,
       fixture_path("search_io", "cross", "fwd.xml2")          => SIO::Format::BlastXML2}.each do |path, format|
        SIO.detect(File.read(path)).should eq(format)
      end
    end

    it "does not recognize other text, nor mistake HMMER 3 text for its tables" do
      SIO.detect("").should be_nil
      SIO.detect("   \n\n").should be_nil
      SIO.detect("hello world\n").should be_nil
      SIO.detect(">seq1\nACGT\n").should be_nil
      SIO.detect("<html></html>").should be_nil
      SIO.detect("<?xml version=\"1.0\"?><other/>").should be_nil
      SIO.detect(hmmer3("hmmsearch.out").to_slice).should eq(SIO::Format::Hmmer3Text)
    end
  end

  describe ".parse, .read, .each" do
    path = fixture_path("search_io", "hmmer3", "hmmsearch.out")

    it "detects the layout, from text, an IO, or a file" do
      text = File.read(path)
      SIO.parse(text).map(&.id).should eq(["toy"])
      SIO.parse(IO::Memory.new(text)).map(&.id).should eq(["toy"])
      SIO.parse_file(path).map(&.id).should eq(["toy"])
      File.open(path) { |file| SIO.read(file).id }.should eq("toy")
      ids = [] of String?
      SIO.open(path) { |result| ids << result.id }
      ids.should eq(["toy"])
    end

    it "takes the layout as an argument, which also reads a layout detection cannot see" do
      SIO.parse(PSL_HEADER, SIO::Format::BlatPsl).should be_empty
      SIO.parse(hmmer3("hmmsearch.tbl"), SIO::Format::Hmmer3Tblout).first.hits.size.should eq(2)
    end

    it "reads gzip" do
      io = IO::Memory.new
      Compress::Gzip::Writer.open(io) { |gzip| gzip << File.read(path) }
      SIO.parse(IO::Memory.new(io.to_s)).map(&.id).should eq(["toy"])
      SIO.parse(IO::Memory.new(io.to_s), SIO::Format::Hmmer3Text).map(&.id).should eq(["toy"])
    end

    it "reads an IO that cannot be peeked at" do
      reader, writer = IO.pipe
      spawn do
        writer << File.read(path)
        writer.close
      end
      SIO.parse(reader).map(&.id).should eq(["toy"])
      reader.close
    end

    it "reads from an IO that gives one byte at a time" do
      SIO.parse(ChunkedIO.new(IO::Memory.new(File.read(path)), 1)).map(&.id).should eq(["toy"])
      SIO.parse(ChunkedIO.new(IO::Memory.new(File.read(fixture_path("blast", "blastn.tsv"))), 1)).size.should eq(2)
    end

    it "raises for input of no known layout, and says which layouts it checked" do
      error = expect_raises(Bio::FormatDetectionError, "Unknown search report format") { SIO.parse("not a report\n") }
      error.message.not_nil!.should contain("Hmmer3Text")
      expect_raises(Bio::FormatDetectionError) { SIO.parse("") }
    end

    it "reads exactly one result" do
      expect_raises(ArgumentError, "Expected one query result, found 0") { SIO.read(PSL_HEADER) }
      expect_raises(ArgumentError, "found 2") { SIO.read(File.read(fixture_path("blast", "blastn.tsv"))) }
    end

    it "reports parse errors with the layout's name" do
      error = expect_raises(Bio::ParseError) { SIO.parse("Query:       toy [M=x]\n", SIO::Format::Hmmer3Text) }
      error.format.should eq("HMMER 3 text")
    end
  end
end
