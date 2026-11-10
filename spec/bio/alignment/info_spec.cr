require "../../spec_helper"

describe Bio::Alignment::AlignInfo do
  it "summarizes columns, ignoring gaps by default" do
    info = Bio::Alignment::AlignInfo.new(Bio::Alignment.new(["aN-", "aR-", "c--"]))
    info.pssm.should eq([{'a' => 2, 'c' => 1}, {'N' => 1, 'R' => 1}, {} of Char => Int32])
    info.entropy[0].should be_close(0.9182958340544896, 1e-12)
    info.entropy[2].should eq(0.0)
    info.summary.map(&.observations).should eq([3, 2, 0])
    info.summary.map(&.consensus).should eq(['a', 'N', nil])
  end

  it "can include gaps and computes information against a supplied alphabet" do
    info = Bio::Alignment::AlignInfo.new(Bio::Alignment.new(["A-", "C-"]))
    info.pssm(include_gaps: true).should eq([{'A' => 1, 'C' => 1}, {'-' => 2}])
    info.information_content(4).should eq([1.0, 2.0])
  end

  it "rejects an empty reference alphabet" do
    info = Bio::Alignment::AlignInfo.new(Bio::Alignment.new(["A"]))
    expect_raises(ArgumentError, /alphabet_size must be positive/) { info.information_content(0) }
  end
end
