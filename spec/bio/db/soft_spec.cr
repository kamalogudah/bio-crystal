require "../../spec_helper"
require "compress/gzip"

# BioRuby's test_soft.rb cases restated on original, invented GEO SOFT
# files (spec/fixtures/soft/), then boundary cases.

private def soft_error(text : String) : Bio::ParseError
  expect_raises(Bio::ParseError) { Bio::SOFT.new(text) }
end

describe Bio::SOFT do
  describe "BioRuby's test_series cases on a series family file" do
    soft = Bio::SOFT.read(fixture_path("soft", "GSE99001_family.soft"))
    platform = soft.platform

    it "reads platform attributes, with repeated keys as several values" do
      platform["geo_accession"].should eq("GPL99001")
      platform["organism"].should eq("Demonstratia alpha")
      platform.values("contributor").should eq(["Ada,,Example", "Ben,Q,Sample"])
      platform["data_row_count"].should eq("4")
      platform.keys.sort![0, 3].should eq(%w[contact_city contact_zip/postal_code contributor])
      platform["contact_zip/postal_code"].should eq("00000")
    end

    it "reads the platform table" do
      table = platform.table
      table.header.should eq(["ID", "GB_ACC", "SPOT_ID", "Function/Family", "SEQUENCE"])
      table.header_description.should eq({"ID" => "", "GB_ACC" => "GenBank accession number", "SPOT_ID" => "",
                                          "Function/Family" => "gene function", "SEQUENCE" => "probe sequence"})
      table.rows.size.should eq(4)
      table.rows[0].should eq(["DEMO001", "XX000001", "", "kinase, demo", "ACGTACGTAGCTAGCTAGGA"])
      table.rows[0][3].should eq("kinase, demo")
      table.rows[0]["function/family"].should eq("kinase, demo")
      table.rows[0]["Function/Family"].should eq("kinase, demo")
    end

    it "reads the series" do
      series = soft.series
      series["geo_accession"].should eq("GSE99001")
      series.values("contributor").should eq(["Ada,,Example", "Ben,Q,Sample", "Cy,,Demo"])
      series["platform_id"].should eq("GPL99001")
      series.values("sample_id").should eq(["GSM99001", "GSM99002"])
    end

    it "reads the database" do
      soft.database["name"].should eq("Gene Expression Omnibus (GEO)")
      soft.database["institute"].should eq("NCBI NLM NIH")
    end

    it "reads samples by ID, with their tables" do
      soft.samples.size.should eq(2)
      sample = soft.samples["GSM99001"]
      {sample["series_id"], sample["platform_id"], sample["type"], sample["title"]}.should eq(
        {"GSE99001", "GPL99001", "RNA", "demo-a1"})
      table = sample.table
      table.header.should eq(%w[ID_REF VALUE])
      table.header_description.should eq({"ID_REF" => "", "VALUE" => "normalized signal intensity"})
      table.rows.size.should eq(4)
      table.rows[0].should eq(["DEMO001", "5.36"])
      table.rows[0][0].should eq("DEMO001")
      table.rows[0]["id_ref"].should eq("DEMO001")
      table.rows[0]["ID_REF"].should eq("DEMO001")
    end
  end

  describe "BioRuby's test_dataset cases on a GDS file" do
    soft = Bio::SOFT.read(fixture_path("soft", "GDS99001.soft"))

    it "reads the database and subsets" do
      soft.database["name"].should eq("Gene Expression Omnibus (GEO)")
      soft.subsets.keys.sort!.should eq(%w[GDS99001_1 GDS99001_2 GDS99001_3])
      subset = soft.subsets["GDS99001_3"]
      subset.attributes.should eq({"dataset_id" => ["GDS99001"], "description" => ["60 minute"],
                                   "sample_id" => ["GSM99004,GSM99005"], "type" => ["time"]})
      subset["sample_id"].should eq("GSM99004,GSM99005")
    end

    it "merges the repeated ^DATASET section that holds the table" do
      soft.entities.count(&.kind.==("DATASET")).should eq(1)
      dataset = soft.dataset
      dataset["order"].should eq("none")
      dataset["sample_organism"].should eq("Demonstratia alpha")
      table = dataset.table
      table.header.should eq(%w[ID_REF IDENTIFIER GSM99003 GSM99004 GSM99005])
      table.rows.size.should eq(3)
      table.rows[0].should eq(%w[1 demA 0.097 0.217 0.242])
      table.rows[0][4].should eq("0.242")
      table.rows[0]["gsm99003"].should eq("0.097")
      table.rows[0]["GSM99003"].should eq("0.097")
    end
  end

  describe "boundaries" do
    it "reads CRLF line endings and keeps empty and trailing cells" do
      table = Bio::SOFT.read(fixture_path("soft", "GDS99001.soft")).dataset.table
      table.rows[2].to_a.should eq(["3", "EMPTY", "", "", ""])
      table.rows[1]["GSM99004"].should eq("null")
    end

    it "keeps rows that start with # inside a table" do
      table = Bio::SOFT.read(fixture_path("soft", "GSE99001_family.soft")).platform.table
      table.rows[3][0].should eq("#DEMO4")
      table.column("GB_ACC").should eq(["XX000001", "XX000002", "", "XX000004"])
    end

    it "gives nil for unknown columns and short rows with []?, and raises with []" do
      soft = Bio::SOFT.new("^SAMPLE = S\n!sample_table_begin\nA\tB\n1\n!sample_table_end\n")
      row = soft.samples["S"].table.rows[0]
      {row["A"], row["b"]?, row["C"]?}.should eq({"1", nil, nil})
      expect_raises(KeyError) { row["C"] }
      expect_raises(IndexError) { row["B"] }
      row.to_h.should eq({"A" => "1"})
    end

    it "starts a table without _table_begin after column descriptions" do
      soft = Bio::SOFT.new("^PLATFORM = P\n#ID = id\nID\tX\nr1\t2\n")
      soft.platform.table.rows.map(&.to_a).should eq([["r1", "2"]])
    end

    it "ends a table without _table_end at the next entity" do
      soft = Bio::SOFT.new("^SAMPLE = A\n!sample_table_begin\nID\nx\n^SAMPLE = B\n!Sample_title = b\n")
      soft.samples["A"].table.rows.size.should eq(1)
      soft.samples["B"]["title"].should eq("b")
    end

    it "keeps values with = and empty values, and accepts a byte-order mark" do
      sample = Bio::SOFT.new("﻿^SAMPLE = S\n!Sample_description = a = b\n!Sample_note =\n").samples["S"]
      {sample["description"], sample["note"], sample["missing"]?, sample.values("missing")}.should eq(
        {"a = b", "", nil, [] of String})
      expect_raises(KeyError) { sample["missing"] }
    end

    it "keeps several platforms and unknown entity kinds" do
      soft = Bio::SOFT.new("^PLATFORM = P1\n!Platform_title = one\n^PLATFORM = P2\n^ANNOTATION = A1\n!Annotation_x = y\n")
      soft.platforms.keys.should eq(%w[P1 P2])
      soft.platform.id.should eq("P1")
      soft.by_kind("ANNOTATION")["A1"]["x"].should eq("y")
      {soft.series?, soft.dataset?}.should eq({nil, nil})
      expect_raises(KeyError, "No SERIES entity") { soft.series }
      expect_raises(KeyError) { soft.platform.table }
      soft.platform.table?.should be_nil
    end

    it "streams entities with their line numbers, sections of one entity separately" do
      entities = [] of Bio::SOFT::Entity
      File.open(fixture_path("soft", "GDS99001.soft")) { |file| Bio::SOFT.each_entity(file) { |e| entities << e } }
      entities.map { |e| {e.kind, e.id} }.should eq([{"DATABASE", "Geo"}, {"DATASET", "GDS99001"},
                                                     {"SUBSET", "GDS99001_1"}, {"SUBSET", "GDS99001_2"},
                                                     {"SUBSET", "GDS99001_3"}, {"DATASET", "GDS99001"}])
      entities.map(&.line_number).should eq([1, 4, 10, 15, 20, 25])
    end

    it "reads gzip input" do
      gzipped = IO::Memory.new
      Compress::Gzip::Writer.open(gzipped) { |gzip| gzip << File.read(fixture_path("soft", "GSE99001_family.soft")) }
      Bio::SOFT.new(IO::Memory.new(gzipped.to_slice)).samples.keys.should eq(%w[GSM99001 GSM99002])
    end
  end

  describe "malformed input" do
    it "raises for text before the first entity" do
      error = soft_error("!Sample_title = x\n")
      {error.format, error.line_number, error.entry_id}.should eq({"SOFT", 1, nil})
    end

    it "raises for an invalid indicator or a line without =" do
      soft_error("^sample = S\n").message.to_s.should contain("indicator")
      error = soft_error("^SAMPLE = S\n!Sample_title\t\"x\"\n")
      {error.line_number, error.entry_id}.should eq({2, "S"})
    end

    it "raises for a series matrix file" do
      soft_error("!Series_title\t\"Demo\"\n!series_matrix_table_begin\n").line_number.should eq(1)
    end

    it "raises for a data row outside a table" do
      soft_error("^SAMPLE = S\n!sample_table_begin\nID\n!sample_table_end\nx\n").line_number.should eq(5)
      soft_error("^SAMPLE = S\nx\n").message.to_s.should contain("outside a table")
    end

    it "raises for a second table or a stray table end" do
      soft_error("^SAMPLE = S\n!sample_table_begin\nID\n!sample_table_end\n!sample_table_begin\n").line_number.should eq(5)
      soft_error("^SAMPLE = S\n!sample_table_end\n").message.to_s.should contain("without a table")
      soft_error("^SAMPLE = S\n#ID = x\nID\n^SAMPLE = S\n#ID = x\nID\n").message.to_s.should contain("Second table")
    end

    it "raises for an attribute line inside a table" do
      soft_error("^SAMPLE = S\n!sample_table_begin\nID\n!Sample_title = x\n").line_number.should eq(4)
    end
  end
end
