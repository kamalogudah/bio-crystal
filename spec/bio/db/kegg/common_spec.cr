require "./kegg_spec_helper"

private ENTRY_LINES = {
  "ENTRY       dmo0042           CDS       T99001"   => "KEGG GENES",
  "ENTRY       dmo0043           tRNA      T99001"   => "KEGG GENES",
  "ENTRY       T99001            Complete  Genome"   => "KEGG GENOME",
  "ENTRY       EC 9.1.1.1                  Enzyme"   => "KEGG ENZYME",
  "ENTRY       C99001                      Compound" => "KEGG COMPOUND",
  "ENTRY       G99001                      Glycan"   => "KEGG GLYCAN",
  "ENTRY       R99001                      Reaction" => "KEGG REACTION",
  "ENTRY       K99001                      KO"       => "KEGG ORTHOLOGY",
  "ENTRY       map99001                    Pathway"  => "KEGG PATHWAY",
  "ENTRY       M99001            Pathway   Module"   => "KEGG MODULE",
  "ENTRY       D99001                      Drug"     => "KEGG DRUG",
  "ENTRY       br99001                     BRITE"    => "KEGG BRITE",
}

describe Bio::KEGG do
  describe ".entry_kind" do
    it "names the database from the ENTRY line" do
      ENTRY_LINES.each do |line, kind|
        Bio::KEGG.entry_kind("#{line}\nNAME        x\n".to_slice).should eq(kind)
      end
    end

    it "is nil for other first lines" do
      ["LOCUS       X", "ENTRY", "ENTRY  C1 Compound", "ENTRY        C1      Compound", "NAME        C1 Compound",
       "ENTRY       C99001", "ENTRY       dmo1  CDS"].each do |line|
        Bio::KEGG.entry_kind(line.to_slice).should be_nil
      end
    end

    it "detects every fixture as exactly one format" do
      {"dmo0042.gene" => "KEGG GENES", "dmo.genes" => "KEGG GENES", "T99001.genome" => "KEGG GENOME",
       "ec9.1.1.1.enzyme" => "KEGG ENZYME", "C99001.compound" => "KEGG COMPOUND",
       "G99001.glycan" => "KEGG GLYCAN", "G99002.glycan" => "KEGG GLYCAN",
       "R99001.reaction" => "KEGG REACTION", "K99001.orthology" => "KEGG ORTHOLOGY",
       "map99001.pathway" => "KEGG PATHWAY", "dmo99001.pathway" => "KEGG PATHWAY",
       "M99001.module" => "KEGG MODULE", "D99001.drug" => "KEGG DRUG", "br99001.brite" => "KEGG BRITE"}.each do |name, format|
        Bio::FormatDetector.default.detect(kegg_fixture(name).to_slice).should eq(format)
      end
    end
  end

  describe "flat files" do
    it "streams entries separated by ///, with their positions" do
      genes = Bio::FlatFile.open(Bio::KEGG::GENES, fixture_path("kegg", "dmo.genes"), &.to_a)
      genes.map(&.entry_id).should eq(["dmo0042", "dmo0043"])
      genes.map(&.division).should eq(["CDS", "tRNA"])
      genes.map(&.line_number).should eq([1_i64, 34_i64])
      genes[1].byte_offset.should eq(kegg_fixture("dmo0042.gene").bytesize + 1)
    end

    it "reads each fixture through Bio::FlatFile.auto as its class" do
      {"T99001.genome" => Bio::KEGG::GENOME, "M99001.module" => Bio::KEGG::MODULE,
       "br99001.brite" => Bio::KEGG::BRITE, "D99001.drug" => Bio::KEGG::DRUG}.each do |name, klass|
        entries = fixture_io("kegg", name) { |io| Bio::FlatFile.auto(io, &.to_a) }
        entries.size.should eq(1)
        entries.first.class.should eq(klass)
      end
    end

    it "raises on an entry without ///, or keeps it when lenient" do
      text = "ENTRY       C1                          Compound\nNAME        a\n"
      error = expect_raises(Bio::ParseError, /without its terminator/) do
        Bio::FlatFile.open(Bio::KEGG::COMPOUND, IO::Memory.new(text), &.to_a)
      end
      error.format.should eq("KEGG COMPOUND")
      Bio::FlatFile.open(Bio::KEGG::COMPOUND, IO::Memory.new(text), lenient: true, &.to_a).map(&.name).should eq(["a"])
    end
  end

  describe "entry errors" do
    it "raises on text after ///" do
      error = expect_raises(Bio::ParseError, /Text after the \/\/\/ line/) do
        Bio::KEGG::COMPOUND.new("ENTRY       C1      Compound\n///\nNAME        x\n", line_number: 10_i64)
      end
      {error.format, error.line_number}.should eq({"KEGG COMPOUND", 12_i64})
    end

    it "raises on an indented first line" do
      error = expect_raises(Bio::ParseError) { Bio::KEGG::DRUG.new("            orphan\n") }
      {error.format, error.line_number}.should eq({"KEGG DRUG", 1_i64})
    end

    it "raises on invalid UTF-8, or replaces it when lenient" do
      bytes = "ENTRY       C1      Compound\nNAME        a\xFFb\n"
      error = expect_raises(Bio::ParseError, /not valid UTF-8/) { Bio::KEGG::COMPOUND.new(bytes) }
      error.line_number.should eq(2_i64)
      Bio::KEGG::COMPOUND.new(bytes, lenient: true).name.should eq("a�b")
    end
  end

  describe Bio::KEGG::Common do
    it "merges DBLINKS lines naming the same database" do
      text = "ENTRY       C1      Compound\nDBLINKS     CAS: 1-1\n            CAS: 2-2 3-3\n            Odd\n"
      Bio::KEGG::COMPOUND.new(text).dblinks.should eq({"CAS" => ["1-1", "2-2", "3-3"], "Odd" => [] of String})
    end

    it "gives nil for an ID without a name" do
      Bio::KEGG::COMPOUND.new("ENTRY       C1      Compound\nPATHWAY     map1\n").pathways.should eq({"map1" => nil})
    end

    it "gives empty lists and hashes, and nil text, for missing fields" do
      entry = Bio::KEGG::ORTHOLOGY.new("ENTRY       K1      KO\n")
      {entry.name, entry.definition, entry.keggclass}.should eq({nil, nil, nil})
      entry.names.should be_empty
      entry.dblinks.should be_empty
      entry.genes.should be_empty
      entry.references.should be_empty
      entry.to_biosequence.entry_id.should eq("K1")
    end
  end
end
