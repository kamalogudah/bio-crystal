require "./kegg_spec_helper"

describe Bio::KEGG::BRITE do
  it "reads a BRITE entry as tagged fields" do
    brite = Bio::KEGG::BRITE.new(kegg_fixture("br99001.brite"))
    {brite.entry_id, brite.definition}.should eq({"br99001", "Demo compounds"})
    brite.fetch("DEFINITION").should eq("An invented BRITE entry for parser tests.")
    brite.tags.should eq(["ENTRY", "NAME", "DEFINITION"])
  end
end

# BioRuby has no tests for Bio::KEGG::EXPRESSION; these specify the port.
describe Bio::KEGG::EXPRESSION do
  table = Bio::KEGG::EXPRESSION.new(<<-TSV)
    # orf\tx\ty\tcontrol\tcontrol_bg\ttarget\ttarget_bg
    dmo1\t1\t1\t1200\t200\t4200\t200
    dmo2\t1\t2\t2200\t200\t700\t200
    dmo3\t2\t1\t1100\t100\t1100\t100
    TSV

  it "reads the four signals of each ORF" do
    table.orf2val.should eq({"dmo1" => [1200.0, 200.0, 4200.0, 200.0], "dmo2" => [2200.0, 200.0, 700.0, 200.0],
                             "dmo3" => [1100.0, 100.0, 1100.0, 100.0]})
    table.max_intensity.should eq(10000)
  end

  it "computes averages and spreads of background-subtracted signals" do
    table.control_avg.should eq(4000.0 / 3)
    table.target_avg.should eq(5500.0 / 3)
    table.control_var.as(Float64).should be_close(222222.22, 0.01)
    table.control_sd.as(Float64).should be_close(Math.sqrt(222222.222), 0.01)
    table.target_sd.as(Float64).should be_close(Math.sqrt(table.target_var.as(Float64)), 1e-9)
  end

  it "ranks ORFs by log2 ratio" do
    table.orf2ratio.should eq({"dmo1" => 2.0, "dmo2" => -2.0, "dmo3" => 0.0})
    table.up_regulated(2).should eq([{"dmo1", 2.0}, {"dmo3", 0.0}])
    table.down_regulated(1).should eq([{"dmo2", -2.0}])
    table.regulated.map(&.[0]).first(2).sort.should eq(["dmo1", "dmo2"])
    table.up_regulated(threshold: 1.0).should eq([{"dmo1", 2.0}])
    table.down_regulated(threshold: -1.0).should eq([{"dmo2", -2.0}])
    table.regulated(threshold: 1.0).size.should eq(2)
    table.up_regulated(threshold: 5.0).should be_empty
  end

  it "colors ORFs red for target and green for control" do
    table.orf2rgb.should eq({"dmo1" => "661900", "dmo2" => "0c3300", "dmo3" => "191900"})
    Bio::KEGG::EXPRESSION.new("big\t0\t0\t20000\t0\t20000\t0\n").orf2rgb["big"].should eq("ffff00")
  end

  it "gives nil statistics for an empty table" do
    empty = Bio::KEGG::EXPRESSION.new("# nothing\n")
    {empty.control_avg, empty.target_sd}.should eq({nil, nil})
    empty.up_regulated.should be_empty
  end

  it "raises with the line on a short line or a bad number" do
    error = expect_raises(Bio::ParseError, /Expected 7 tab-separated columns, found 3/) do
      Bio::KEGG::EXPRESSION.new("# h\ndmo1\t1\t2\n")
    end
    {error.format, error.line_number, error.entry_id}.should eq({"KEGG EXPRESSION", 2_i64, "dmo1"})
    error = expect_raises(Bio::ParseError, /"high" is not a number/) do
      Bio::KEGG::EXPRESSION.new(IO::Memory.new("dmo1\t1\t2\t3\t4\thigh\t6\n"))
    end
    error.line_number.should eq(1_i64)
  end
end
