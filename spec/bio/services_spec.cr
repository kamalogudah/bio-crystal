require "../spec_helper"

describe Bio::Fetch::REST do
  it "validates request components before network access" do
    client = Bio::Fetch::REST.new
    expect_raises(ArgumentError) { client.fetch("ena_sequence", "bad/id", "fasta") }
    expect_raises(ArgumentError) { client.fetch("ena_sequence", [] of String) }
  end

  network_it "fetches the recorded ENA FASTA fixture" do
    expected = File.read(fixture_path("services", "ebi_L12344.fasta"))
    Bio::Fetch::REST.new.fetch("ena_sequence", "L12344", "fasta").should eq(expected)
  end
end

describe Bio::TogoWS::REST do
  it "validates request components before network access" do
    client = Bio::TogoWS::REST.new
    expect_raises(ArgumentError) { client.entry("uniprot", "bad/id", "fasta") }
    expect_raises(ArgumentError) { client.entry("uniprot", [] of String) }
  end

  network_it "fetches the recorded UniProt FASTA fixture" do
    expected = File.read(fixture_path("services", "togows_P04637.fasta"))
    Bio::TogoWS::REST.new.entry("uniprot", "P04637", "fasta").should eq(expected)
  end
end

describe Bio::BlastDB::Cmd do
  it "passes literal arguments through Bio::Command" do
    result = Bio::BlastDB::Cmd.new("echo").run(["literal; $(false)"])
    result.stdout.should eq("literal; $(false)\n")
  end

  it "reports a missing executable as a command error" do
    expect_raises(Bio::CommandError) { Bio::BlastDB::Cmd.new("missing-blastdbcmd-binary").run([] of String) }
  end
end
