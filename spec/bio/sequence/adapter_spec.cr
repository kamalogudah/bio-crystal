require "../../spec_helper"

# A rich entry with nilable fields, standing in for a GenBank or EMBL parser.
private class AnnotatedEntry < Bio::DB
  getter entry_id : String?
  getter definition : String?
  getter residues : String
  getter accessions : Array(String)
  getter feature_table : Array(Bio::Feature)?
  getter cross_references : Array(Bio::Sequence::DBLink)?
  getter keyword_list : Array(String)?
  getter shape : Bio::Topology?
  getter version : Int32?
  getter comments : String?
  getter lineage : Array(String)

  def initialize(@residues, *, @entry_id = nil, @definition = nil, @accessions = [] of String,
                 @feature_table = nil, @cross_references = nil, @keyword_list = nil,
                 @shape = nil, @version = nil, @comments = nil, @lineage = [] of String)
  end

  def_to_biosequence :entry_id, :definition, :comments,
    seq: residues,
    primary_accession: accessions.first?,
    secondary_accessions: accessions[1..]?,
    features: feature_table,
    dblinks: cross_references,
    keywords: keyword_list,
    topology: shape,
    sequence_version: version,
    classification: lineage,
    species: lineage.last?,
    id_namespace: "TEST"
end

# The smallest mapping: residues only.
private class BareEntry < Bio::DB
  def initialize(@line : String)
  end

  def entry_id : String?
    nil
  end

  def definition : String?
    nil
  end

  def_to_biosequence seq: @line.strip
end

# Mapped through an intermediate subclass, so the macro is inherited.
private abstract class Intermediate < Bio::DB
end

private class InheritedEntry < Intermediate
  getter entry_id : String? = "inh"
  getter definition : String? = nil

  def_to_biosequence :entry_id, seq: "acgt"
end

private def compile_error(body : String) : String
  src = File.expand_path("../../../src", __DIR__)
  crystal = ENV["CRYSTAL"]? || "crystal"
  default_path = `#{crystal} env CRYSTAL_PATH`.strip
  File.tempfile("adapter", ".cr") do |file|
    file.puts %(require "bio-crystal/bio/db")
    file.puts body
    file.flush
    error = IO::Memory.new
    status = Process.run(crystal, ["build", "--no-codegen", "--no-color", file.path],
      env: {"CRYSTAL_PATH" => "#{src}#{Process::PATH_DELIMITER}#{default_path}"}, error: error)
    fail "expected a compile error for:\n#{body}" if status.success?
    return error.to_s
  end
  raise "unreachable"
end

describe Bio::Sequence::Adapter do
  cds = Bio::Feature.new("CDS", "1..9", [Bio::Feature::Qualifier.new("gene", "abc")])
  link = Bio::Sequence::DBLink.new("PDB", "1ABC")

  it "maps metadata and features into Bio::Sequence" do
    entry = AnnotatedEntry.new("atgaaatga", entry_id: "E1", definition: "E1 demo",
      accessions: ["AC1", "AC2", "AC3"], feature_table: [cds], cross_references: [link],
      keyword_list: ["k1"], shape: Bio::Topology::Circular, version: 2, comments: "note",
      lineage: ["Bacteria", "Escherichia coli"])

    rec = entry.to_biosequence

    rec.should eq(Bio::Sequence.new("atgaaatga", entry_id: "E1", definition: "E1 demo",
      primary_accession: "AC1", secondary_accessions: ["AC2", "AC3"], features: [cds],
      dblinks: [link], keywords: ["k1"], topology: Bio::Topology::Circular, sequence_version: 2,
      comments: "note", classification: ["Bacteria", "Escherichia coli"],
      species: "Escherichia coli", id_namespace: "TEST"))
    rec.features.first.qualifiers.first.value.should eq("abc")
    rec.accessions.should eq(["AC1", "AC2", "AC3"])
  end

  it "maps nil values to nil fields, empty lists, and linear topology" do
    rec = AnnotatedEntry.new("acgt").to_biosequence

    rec.entry_id.should be_nil
    rec.definition.should be_nil
    rec.comments.should be_nil
    rec.primary_accession.should be_nil
    rec.sequence_version.should be_nil
    rec.species.should be_nil
    rec.secondary_accessions.should be_empty
    rec.features.should be_empty
    rec.dblinks.should be_empty
    rec.keywords.should be_empty
    rec.classification.should be_empty
    rec.topology.should eq(Bio::Topology::Linear)
    rec.id_namespace.should eq("TEST")
  end

  it "leaves unmapped fields at their defaults" do
    rec = BareEntry.new(" acgt\n").to_biosequence

    rec.should eq(Bio::Sequence.new("acgt"))
    rec.quality_scores.should be_nil
    rec.molecule_type.should be_nil
  end

  it "works in subclasses of a Bio::DB subclass" do
    InheritedEntry.new.to_biosequence.should eq(Bio::Sequence.new("acgt", entry_id: "inh"))
  end

  it "gives a record that owns its lists" do
    features = [cds]
    entry = AnnotatedEntry.new("acgt", feature_table: features)
    rec = entry.to_biosequence
    features << Bio::Feature.new("gene", "1..2")

    rec.features.size.should eq(1)
    expect_raises(Exception) { rec.features[0] = cds }
  end

  it "lets mapped entries be written in any registered format" do
    entry = AnnotatedEntry.new("acgt", entry_id: "E1", definition: "E1 demo")

    entry.output(:fasta).should eq(">E1 demo\nacgt\n")
    entry.output(:raw).should eq("acgt")
    String.build { |io| Bio::Fasta::Writer.new(io) << entry }.should eq(entry.output(:fasta))

    io = IO::Memory.new
    entry.output(io, :fasta)
    io.to_s.should eq(entry.output)
    entry.output(:embl).should start_with("ID   E1; XXX; linear;")
    expect_raises(Bio::UnknownFormatError) { entry.output(:nexus) }
  end

  describe "compile-time checks" do
    header = <<-CRYSTAL
      class E < Bio::DB
        def entry_id : String?; nil; end
        def definition : String?; nil; end
        def residues : String; "acgt"; end
      CRYSTAL

    it "rejects an unknown field" do
      compile_error("#{header}\n  def_to_biosequence seq: residues, organism: \"x\"\nend\nE.new.to_biosequence")
        .should contain("Unknown Bio::Sequence field organism")
    end

    it "requires seq" do
      compile_error("#{header}\n  def_to_biosequence :entry_id\nend\nE.new.to_biosequence")
        .should contain("needs a seq mapping")
    end

    it "rejects a field mapped twice" do
      compile_error("#{header}\n  def_to_biosequence :entry_id, seq: residues, entry_id: \"x\"\nend\nE.new.to_biosequence")
        .should contain("entry_id is mapped twice")
    end

    it "rejects a value of the wrong type" do
      compile_error("#{header}\n  def_to_biosequence seq: residues, features: [\"not a feature\"]\nend\nE.new.to_biosequence")
        .should contain("features")
    end

    it "rejects a nilable seq" do
      compile_error("#{header}\n  def_to_biosequence seq: residues.presence\nend\nE.new.to_biosequence")
        .should contain("Bio::Sequence.new")
    end
  end
end
