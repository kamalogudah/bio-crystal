require "digest/sha256"
require "./spec_helper"

describe "release package provenance" do
  it "lists every imported file and preserves its recorded bytes" do
    root = File.expand_path("..", __DIR__)
    manifest = File.read(File.join(root, "LICENSES", "provenance.md"))
      .split("## Imported files", 2)[1]
      .split("## Transcribed data", 2)[0]
    rows = manifest.scan(/^\|[^\n]*\| `(spec\/fixtures\/[^`]+|LICENSES\/BioRuby-[^`]+)` \| `([0-9a-f]{64})` \|$/m)
    paths = rows.map(&.[1])
    paths.uniq.size.should eq(paths.size)

    imported_dirs = %w[fasta fastq genbank embl uniprot ncbi eutils blast/bioruby paml/bioruby meme/bioruby litdb sanger_chromatogram pdb
      hmmer/bioruby clustalw/bioruby gcg/bioruby sim4/bioruby]
    fixture_paths = imported_dirs.flat_map do |directory|
      Dir.glob(File.join(root, "spec", "fixtures", directory, "*"))
        .select { |path| File.file?(path) && !path.ends_with?("/record.sh") }
        .map { |path| Path[path].relative_to(Path[root]).to_s }
    end
    notice_paths = %w[LICENSES/BioRuby-COPYING LICENSES/BioRuby-BSDL LICENSES/BioRuby-LEGAL]
    paths.sort.should eq((fixture_paths + notice_paths).sort)

    rows.each do |row|
      path = row[1]
      Digest::SHA256.hexdigest(File.read(File.join(root, path))).should eq(row[2])
    end
    File.exists?(File.join(root, "LICENSE")).should be_true
    File.exists?(File.join(root, "NOTICE")).should be_true
  end
end

describe "BioRuby FASTA fixture provenance" do
  it "preserves the multi-record fixture's exact upstream bytes" do
    path = fixture_path("fasta", "example1.txt")
    bytes = File.read(path)

    Digest::SHA256.hexdigest(bytes).should eq("7b441d36bd74e2bb8662c58aee4fd9003efe79a59eb0449558f4855d839c3bf8")
    bytes.starts_with?(">At1g02580 ").should be_true
    bytes.count('>').should be > 1
  end

  it "preserves the mixed-case fixture's exact upstream bytes" do
    path = fixture_path("fasta", "example2.txt")
    bytes = File.read(path)

    Digest::SHA256.hexdigest(bytes).should eq("228e65bbb2986163fae76f27c57f046d0b3bc3f76cabd0f9f8dc65e6ad31460a")
    bytes.starts_with?(">At1g11545.1 ").should be_true
    bytes.should contain("ATGGAGACG")
    bytes.should contain("actcacgga")
  end
end

describe "NCBI genetic code fixture provenance" do
  it "preserves the exact bytes of gc.prt version 4.6" do
    bytes = File.read(fixture_path("ncbi", "gc.prt"))

    Digest::SHA256.hexdigest(bytes).should eq("2aecbdd09ecc5e0d233c105090a593737298ef93d88f6bc0c1bef26df6051a04")
    bytes.should contain("--  Version 4.6")
  end
end

describe "Cock et al. FASTQ fixture provenance" do
  it "matches every file to its row and checksum in LICENSES/provenance.md" do
    manifest = File.read(File.expand_path("../LICENSES/provenance.md", __DIR__))
    rows = manifest.scan(%r{^\| `test/data/fastq/([^`]+)` \|.*\| `spec/fixtures/fastq/\1` \| `([0-9a-f]{64})` \|$}m)
      .to_h { |match| {match[1], match[2]} }
    files = Dir.children(File.join(FIXTURES_ROOT, "fastq")).sort

    files.size.should eq(51)
    rows.keys.sort!.should eq(files)
    files.each do |name|
      Digest::SHA256.hexdigest(File.read(fixture_path("fastq", name))).should eq(rows[name])
    end
  end

  it "keeps the README that grants permission to distribute the files" do
    File.read(fixture_path("fastq", "README.txt")).should contain("Permission is granted to freely")
  end
end

describe "GenBank fixture provenance" do
  it "matches every file to its row and checksum in LICENSES/provenance.md" do
    manifest = File.read(File.expand_path("../LICENSES/provenance.md", __DIR__))
    rows = manifest.scan(%r{^\| `test/data/genbank/([^`]+)` \|.*\| `spec/fixtures/genbank/\1` \| `([0-9a-f]{64})` \|$}m)
      .to_h { |match| {match[1], match[2]} }
    files = Dir.children(File.join(FIXTURES_ROOT, "genbank")).sort

    files.should eq(["CAA35997.gp", "SCU49845.gb"])
    rows.keys.sort!.should eq(files)
    files.each do |name|
      Digest::SHA256.hexdigest(File.read(fixture_path("genbank", name))).should eq(rows[name])
    end
  end
end

describe "EMBL and UniProtKB fixture provenance" do
  it "matches every file to its row and checksum in LICENSES/provenance.md" do
    manifest = File.read(File.expand_path("../LICENSES/provenance.md", __DIR__))
    {"embl"    => ["AB090716.embl", "AB090716.embl.rel89"],
     "uniprot" => ["P03589.uniprot", "P28907.uniprot", "P49144.uniprot"]}.each do |directory, expected|
      rows = manifest.scan(%r{^\| `test/data/#{directory}/([^`]+)` \|.*\| `spec/fixtures/#{directory}/\1` \| `([0-9a-f]{64})` \|$}m)
        .to_h { |match| {match[1], match[2]} }
      files = Dir.children(File.join(FIXTURES_ROOT, directory)).sort

      files.should eq(expected)
      rows.keys.sort!.should eq(files)
      files.each do |name|
        Digest::SHA256.hexdigest(File.read(fixture_path(directory, name))).should eq(rows[name])
      end
    end
  end

  it "keeps the CC BY 4.0 notice in each UniProtKB record and in NOTICE" do
    Dir.children(File.join(FIXTURES_ROOT, "uniprot")).each do |name|
      File.read(fixture_path("uniprot", name)).should contain("Creative Commons Attribution (CC BY 4.0) License")
    end
    File.read(File.expand_path("../NOTICE", __DIR__)).should contain("https://creativecommons.org/licenses/by/4.0/")
  end
end

describe "BLAST fixture provenance" do
  it "matches every BioRuby report to its row and checksum in LICENSES/provenance.md" do
    manifest = File.read(File.expand_path("../LICENSES/provenance.md", __DIR__))
    rows = manifest.scan(%r{^\| `test/data/(?:blast|bl2seq|rpsblast)/([^`]+)` \|.*\| `spec/fixtures/blast/bioruby/\1` \| `([0-9a-f]{64})` \|$}m)
      .to_h { |match| {match[1], match[2]} }
    files = Dir.children(File.join(FIXTURES_ROOT, "blast", "bioruby")).sort

    files.should eq(["b0002.faa.m0", "b0002.faa.m7", "b0002.faa.m8", "blastp-multi.m7", "cd8a_cd8b_blastp.bl2seq",
                     "cd8a_p53_e-5blastp.bl2seq", "misc.rpsblast"])
    rows.keys.sort!.should eq(files)
    files.each do |name|
      Digest::SHA256.hexdigest(File.read(fixture_path("blast", "bioruby", name))).should eq(rows[name])
    end
  end

  it "lists every original BLAST+ fixture in LICENSES/provenance.md" do
    manifest = File.read(File.expand_path("../LICENSES/provenance.md", __DIR__))
    files = Dir.children(File.join(FIXTURES_ROOT, "blast")).reject(&.== "bioruby")
    files.should_not be_empty
    files.each { |name| manifest.should contain("`#{name}`") }
  end
end

describe "PAML, PHYLIP, MEME, and EMBOSS fixture provenance" do
  it "matches every BioRuby file to its row and checksum in LICENSES/provenance.md" do
    manifest = File.read(File.expand_path("../LICENSES/provenance.md", __DIR__))
    {"paml" => {"test/data/paml/codeml", ["control_file.txt", "output.txt", "rates", "results0-3.txt", "results7-8.txt"]},
     "meme" => {"test/data/meme", ["mast.out"]}}.each do |directory, (upstream, expected)|
      rows = manifest.scan(%r{^\| `#{upstream}/(?:models/)?([^`]+)` \|.*\| `spec/fixtures/#{directory}/bioruby/\1` \| `([0-9a-f]{64})` \|$}m)
        .to_h { |match| {match[1], match[2]} }
      files = Dir.children(File.join(FIXTURES_ROOT, directory, "bioruby")).sort

      files.should eq(expected)
      rows.keys.sort!.should eq(files)
      files.each do |name|
        Digest::SHA256.hexdigest(File.read(fixture_path(directory, "bioruby", name))).should eq(rows[name])
      end
    end
  end

  it "lists every original fixture in LICENSES/provenance.md" do
    manifest = File.read(File.expand_path("../LICENSES/provenance.md", __DIR__))
    %w[paml phylip meme emboss].each do |directory|
      files = Dir.children(File.join(FIXTURES_ROOT, directory)).reject(&.== "bioruby")
      files.should_not be_empty
      files.each { |name| manifest.should contain("`#{name}`") }
    end
  end
end

describe "NCBI E-utilities fixture provenance" do
  it "matches every recorded response to its row and checksum in LICENSES/provenance.md" do
    manifest = File.read(File.expand_path("../LICENSES/provenance.md", __DIR__))
    rows = manifest.scan(%r{^\| `([^`]+)` \|.*\| `spec/fixtures/eutils/\1` \| `([0-9a-f]{64})` \|$}m)
      .to_h { |match| {match[1], match[2]} }
    files = Dir.children(File.join(FIXTURES_ROOT, "eutils")).reject("record.sh").sort!

    files.size.should eq(21)
    rows.keys.sort!.should eq(files)
    files.each do |name|
      Digest::SHA256.hexdigest(File.read(fixture_path("eutils", name))).should eq(rows[name])
    end
  end

  it "keeps no MEDLINE abstract and no client address" do
    Dir.glob(File.join(FIXTURES_ROOT, "eutils", "*.txt")).each do |path|
      File.read(path).scan(/^(?:AB|OAB) *- ([^\n]*)$/m).map(&.[1]).uniq!.should eq(["(Abstract omitted from this fixture; see PubMed.)"])
    end
    File.read(fixture_path("eutils", "http429.json")).should contain(%("api-key":"192.0.2.1"))
  end
end

describe "live service response provenance" do
  it "preserves the dated Dbfetch and TogoWS responses" do
    {"ebi_L12344.fasta" => "82c0ea91c7fb15c4bd7e909e17ad37c11601a554c5129df3a6b613acd6f25ca4",
     "togows_P04637.fasta" => "86fc809f1fe26aac485c2aa526e13334ba5d71a2258d4615022f6f0d82fe7d78"}.each do |name, checksum|
      Digest::SHA256.hexdigest(File.read(fixture_path("services", name))).should eq(checksum)
    end
  end
end
