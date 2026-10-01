require "./spec_helper"

describe "fixture_path" do
  it "resolves a fixture under spec/fixtures" do
    path = fixture_path("fasta", "example1.txt")

    path.should eq(File.join(FIXTURES_ROOT, "fasta", "example1.txt"))
    File.file?(path).should be_true
  end

  it "rejects a missing fixture" do
    expect_raises(ArgumentError, /Missing fixture/) { fixture_path("fasta", "missing.txt") }
  end

  it "rejects paths outside spec/fixtures" do
    expect_raises(ArgumentError, /escapes/) { fixture_path("..", "spec_helper.cr") }
  end
end

describe "fixture_io" do
  it "yields the fixture bytes and returns the block value" do
    first_line = fixture_io("fasta", "example2.txt", &.gets)

    first_line.to_s.should start_with(">At1g11545.1 ")
  end

  it "closes the file after the block" do
    io = fixture_io("fasta", "example2.txt") { |file| file }

    io.closed?.should be_true
  end
end

describe "network_enabled?" do
  it "is enabled only by BIO_NETWORK=1" do
    original = ENV["BIO_NETWORK"]?
    begin
      ENV.delete("BIO_NETWORK")
      network_enabled?.should be_false
      ENV["BIO_NETWORK"] = "true"
      network_enabled?.should be_false
      ENV["BIO_NETWORK"] = "1"
      network_enabled?.should be_true
    ensure
      original ? (ENV["BIO_NETWORK"] = original) : ENV.delete("BIO_NETWORK")
    end
  end
end
