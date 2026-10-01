require "./spec_helper"

# Each program requires one data module by its shard path and calls the lookups
# its API docs show, so a missing `require` between modules fails to compile.
private SELECTIVE_PROGRAMS = {
  "bio-crystal/bio/data/na" => <<-CRYSTAL,
    Bio::NucleicAcid.name('r')
    Bio::NucleicAcid.bases('N')
    Bio::NucleicAcid.ambiguity_code("ct")
    Bio::NucleicAcid.complement('R')
    Bio::NucleicAcid.to_re("tgyca") =~ "TGCCA"
    Bio::NucleicAcid.weight('a') + Bio::NucleicAcid.weight("acgu", rna: true)
    CRYSTAL
  "bio-crystal/bio/data/aa" => <<-CRYSTAL,
    Bio::AminoAcid.to_3('W')
    Bio::AminoAcid.to_1("tryptophan")
    Bio::AminoAcid.name("Trp")
    Bio::AminoAcid.weight('W') + Bio::AminoAcid.weight("MKV")
    Bio::AminoAcid.to_re("BX") =~ "NK"
    CRYSTAL
  "bio-crystal/bio/data/codon_table" => <<-CRYSTAL,
    standard = Bio::CodonTable[1]
    standard.translate("ATG")
    standard["tar"]?
    standard.stop_codons
    standard.reverse_translate('W')
    Bio::CodonTable[2].stop_codon?("aga")
    standard.with("tga", 'U').translate("tga")
    Bio::CodonTable.from_codons(standard.to_h, starts: ["atg"])
    CRYSTAL
}

describe "selective requires" do
  src = File.expand_path("../src", __DIR__)
  crystal = ENV["CRYSTAL"]? || "crystal"

  SELECTIVE_PROGRAMS.each do |path, body|
    it "compiles the documented #{path} lookups on their own" do
      default_path = `#{crystal} env CRYSTAL_PATH`.strip
      File.tempfile("selective", ".cr") do |file|
        file.puts %(require "#{path}")
        file.puts body
        file.flush
        error = IO::Memory.new
        status = Process.run(crystal, ["build", "--no-codegen", "--no-color", file.path],
          env: {"CRYSTAL_PATH" => "#{src}#{Process::PATH_DELIMITER}#{default_path}"}, error: error)
        fail "#{path} did not compile alone:\n#{error}" unless status.success?
      end
    end
  end
end
