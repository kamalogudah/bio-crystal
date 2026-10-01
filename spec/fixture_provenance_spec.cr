require "digest/sha256"
require "./spec_helper"

describe "BioRuby FASTA fixture provenance" do
  it "preserves the multi-record fixture's exact upstream bytes" do
    path = File.expand_path("fixtures/fasta/example1.txt", __DIR__)
    bytes = File.read(path)

    Digest::SHA256.hexdigest(bytes).should eq("7b441d36bd74e2bb8662c58aee4fd9003efe79a59eb0449558f4855d839c3bf8")
    bytes.starts_with?(">At1g02580 ").should be_true
    bytes.count('>').should be > 1
  end

  it "preserves the mixed-case fixture's exact upstream bytes" do
    path = File.expand_path("fixtures/fasta/example2.txt", __DIR__)
    bytes = File.read(path)

    Digest::SHA256.hexdigest(bytes).should eq("228e65bbb2986163fae76f27c57f046d0b3bc3f76cabd0f9f8dc65e6ad31460a")
    bytes.starts_with?(">At1g11545.1 ").should be_true
    bytes.should contain("ATGGAGACG")
    bytes.should contain("actcacgga")
  end
end
