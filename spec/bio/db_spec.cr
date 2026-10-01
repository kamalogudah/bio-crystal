require "../spec_helper"

# A minimal entry of a made-up tab-separated format: ID, description, and a
# sequence with layout (spaces and lower case) that conversion normalizes.
private class TabEntry < Bio::DB
  getter line : String

  def initialize(@line : String)
  end

  def entry_id : String?
    fields[0].presence
  end

  def definition : String?
    fields[1].presence
  end

  def to_biosequence : Bio::Sequence
    residues = fields[2].delete(' ').upcase
    topology = fields[3]? == "circular" ? Bio::Topology::Circular : Bio::Topology::Linear
    Bio::Sequence.new(residues, entry_id: entry_id, definition: definition, topology: topology)
  end

  private def fields : Array(String)
    @line.split('\t')
  end
end

describe Bio::DB do
  it "converts an entry to the normalized sequence model" do
    entry = TabEntry.new("x1\tdemo record\tac gt\tcircular")

    entry.to_biosequence.should eq(Bio::Sequence.new("ACGT", entry_id: "x1", definition: "demo record",
      topology: Bio::Topology::Circular))
  end

  it "returns a record that does not depend on the entry" do
    entry = TabEntry.new("x1\tdemo\tacgt")
    first = entry.to_biosequence

    first.should eq(entry.to_biosequence)
    first.should_not be(entry.to_biosequence)
    first.seq.should_not be(entry.line)
  end

  it "lets writers consume any entry" do
    io = IO::Memory.new
    Bio::Fasta::Writer.new(io) << TabEntry.new("x1\tdemo\tac gt") << TabEntry.new("\t\tmk")

    io.to_s.should eq(">x1 demo\nACGT\n>\nMK\n")
  end

  it "round-trips the fields FASTA preserves, not the ones it cannot hold" do
    original = TabEntry.new("p1\tplasmid\tacgt\tcircular").to_biosequence
    read_back = Bio::Fasta::Reader.new(IO::Memory.new(original.to_fasta)).first

    read_back.entry_id.should eq(original.entry_id)
    read_back.definition.should eq("p1 plasmid")
    read_back.seq.should eq(original.seq)
    read_back.topology.should eq(Bio::Topology::Linear)
  end
end

describe "Bio::Sequence#to_biosequence" do
  it "returns the record itself" do
    seq = Bio::Sequence.new("AC", entry_id: "a")

    seq.to_biosequence.should be(seq)
  end
end
