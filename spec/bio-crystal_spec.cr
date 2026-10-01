require "./spec_helper"

describe Bio do
  it "exposes the shard version on the public namespace" do
    Bio::VERSION.should eq("0.1.0")
  end
end

describe Bio::ParseError do
  it "retains location context in typed fields and the message" do
    error = Bio::ParseError.new("Invalid sequence", format: "FASTA", line_number: 12_i64,
      byte_offset: 84_i64, entry_id: "seq-1")

    error.should be_a(Bio::Error)
    error.format.should eq("FASTA")
    error.line_number.should eq(12)
    error.byte_offset.should eq(84)
    error.entry_id.should eq("seq-1")
    error.message.to_s.should contain("FASTA")
    error.message.to_s.should contain("line 12")
  end
end

describe Bio::FormatDetectionError do
  it "retains candidate formats" do
    error = Bio::FormatDetectionError.new("Ambiguous input", candidates: ["FASTA", "QUAL"])

    error.candidates.should eq(["FASTA", "QUAL"])
    error.message.to_s.should contain("FASTA, QUAL")
  end
end

describe Bio::NetworkError do
  it "retains request context" do
    error = Bio::NetworkError.new("Request failed", url: "https://example.org", status_code: 503)

    error.url.should eq("https://example.org")
    error.status_code.should eq(503)
    error.message.to_s.should contain("HTTP 503")
  end
end

describe Bio::CommandError do
  it "retains process context" do
    error = Bio::CommandError.new("Process failed", command: ["blastn", "-query", "input.fa"],
      exit_status: 2, stderr: "bad query")

    error.command.should eq(["blastn", "-query", "input.fa"])
    error.exit_status.should eq(2)
    error.stderr.should eq("bad query")
    error.message.to_s.should contain("exit status 2")
  end
end
