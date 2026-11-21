require "compress/gzip"
require "log/spec"
require "../../spec_helper"

private GENBANK  = fixture_path("genbank", "SCU49845.gb")
private GENPEPT  = fixture_path("genbank", "CAA35997.gp")
private EMBL     = fixture_path("embl", "AB090716.embl")
private EXAMPLE1 = fixture_path("fasta", "example1.txt")
private EXAMPLE2 = fixture_path("fasta", "example2.txt")
private FASTQ    = fixture_path("fastq", "wrapping_original_sanger.fastq")

private UNIPROT = %w[P03589 P28907 P49144].map { |name| fixture_path("uniprot", "#{name}.uniprot") }

# Yields a fresh temporary directory, then removes it.
private def with_tempdir(& : String ->) : Nil
  dir = File.tempname("bio-flat-file-index")
  Dir.mkdir(dir)
  begin
    yield dir
  ensure
    FileUtils.rm_rf(dir)
  end
end

# Writes *content* to *name* in *dir* and returns its path.
private def write_source(dir : String, name : String, content : String) : String
  path = File.join(dir, name)
  File.write(path, content)
  path
end

private def fasta(*ids : String) : String
  fasta(ids)
end

private def fasta(ids : Enumerable(String)) : String
  ids.map { |id| ">#{id} record #{id}\nACGTACGT\nTTGG\n" }.join
end

# The size of `fasta(id)` for a one-character *id*.
private RECORD = fasta("a").bytesize

# Rewrites the file at *path* with *content*, keeping its modification time,
# as a copy tool that preserves times would.
private def rewrite_keeping_mtime(path : String, content : String) : Nil
  mtime = File.info(path).modification_time
  File.write(path, content)
  File.utime(mtime, mtime, path)
end

private def index_bytes(dir : String) : Hash(String, Bytes)
  Dir.children(dir).sort.to_h { |name| {name, File.open(File.join(dir, name), "rb", &.getb_to_end)} }
end

describe Bio::FlatFileIndex do
  describe "building and fetching" do
    it "indexes GenBank by LOCUS, ACCESSION, and VERSION" do
      with_tempdir do |dir|
        Bio::FlatFileIndex.build(dir, [GENBANK], format: Bio::GenBank)
        Bio::FlatFileIndex.open(dir) do |index|
          index.format.should eq("GenBank")
          index.primary_namespace.should eq("LOCUS")
          index.secondary_namespaces.should eq(["ACCESSION", "VERSION"])
          index.size.should eq(1)

          entry = index["SCU49845"].as(Bio::GenBank)
          entry.accession.should eq("U49845")
          entry.byte_offset.should eq(0)
          index["U49845"].entry_id.should eq("SCU49845")
          index["U49845.1"].entry_id.should eq("SCU49845")
          index.locate("U49845", "ACCESSION").map(&.key).should eq(["SCU49845"])
          index.locate("U49845", "VERSION").should be_empty
          index.locate("SCU49845", "LOCUS").size.should eq(1)
          index["nope"]?.should be_nil
          index.includes?("U49845.1").should be_true
          index.includes?("U49845.2").should be_false
          expect_raises(KeyError, /nope/) { index["nope"] }
          expect_raises(ArgumentError, /Unknown namespace "GI"/) { index.locate("1293613", "GI") }
        end
      end
    end

    it "records offsets and lengths that cut each entry out of the source" do
      with_tempdir do |dir|
        text = "\n\n" + fasta("a", "b") + "\n" + fasta("c")
        source = write_source(dir, "seqs.fa", text)
        Bio::FlatFileIndex.build(File.join(dir, "idx"), [source], format: "FASTA")
        Bio::FlatFileIndex.open(File.join(dir, "idx")) do |index|
          locations = %w[a b c].map { |id| index.locate(id).first }
          locations.map(&.offset).should eq([2, 2 + RECORD, 2 + 2 * RECORD + 1])
          locations.map(&.path).uniq!.should eq([source])
          locations.each do |location|
            raw = index.raw(location)
            raw.should eq(text.byte_slice(location.offset, location.length))
            raw.should start_with(">#{location.key} ")
          end
          # A header-only format keeps the blank line after "b" with "b".
          locations[1].length.should eq(RECORD + 1)
          index.raw?("c").should eq(fasta("c"))
        end
      end
    end

    it "matches the positions FlatFile reports for the same source" do
      with_tempdir do |dir|
        Bio::FlatFileIndex.build(dir, [FASTQ], format: Bio::Fastq)
        expected = [] of {String?, Int64?, Int64?}
        Bio::FlatFile.open(Bio::Fastq, FASTQ) do |reader|
          reader.each do |entry|
            expected << {entry.entry_id, reader.entry_start_pos, reader.entry_ended_pos}
          end
        end
        expected.size.should eq(3)
        Bio::FlatFileIndex.open(dir) do |index|
          index.size.should eq(3)
          expected.each do |(entry_id, offset, stop)|
            id = entry_id.to_s
            location = index.locate(id).first
            {location.offset, location.end_offset}.should eq({offset, stop})
            entry = index[id].as(Bio::Fastq)
            entry.byte_offset.should eq(offset)
            entry.quality_string.size.should eq(entry.seq.size)
          end
        end
      end
    end

    it "indexes EMBL by ID, AC, and SV" do
      with_tempdir do |dir|
        Bio::FlatFileIndex.build(dir, [EMBL], format: "embl")
        Bio::FlatFileIndex.open(dir) do |index|
          index.namespaces.should eq(["ID", "AC", "SV"])
          index["AB090716"].as(Bio::EMBL).sv.should eq("AB090716.1")
          index.locate("AB090716.1", "SV").map(&.key).should eq(["AB090716"])
        end
      end
    end

    it "indexes GenPept and UniProtKB" do
      with_tempdir do |dir|
        Bio::FlatFileIndex.build(File.join(dir, "gp"), [GENPEPT], format: Bio::GenPept)
        Bio::FlatFileIndex.open(File.join(dir, "gp"), &.["CAA35997.1"].entry_id).should eq("CAA35997")

        Bio::FlatFileIndex.build(File.join(dir, "sp"), UNIPROT, format: Bio::UniProtKB)
        Bio::FlatFileIndex.open(File.join(dir, "sp")) do |index|
          index.size.should eq(3)
          index["O00122"].entry_id.should eq("CD38_HUMAN")
          index["5HT1B_RABIT"].as(Bio::UniProtKB).accession.should eq("P49144")
        end
      end
    end

    it "detects the format of the first source when none is given" do
      with_tempdir do |dir|
        Bio::FlatFileIndex.build(dir, [EMBL])
        Bio::FlatFileIndex.open(dir, &.format).should eq("EMBL")
      end
    end

    it "indexes several sources and finds a key in each" do
      with_tempdir do |dir|
        first = write_source(dir, "one.fa", fasta("x1", "x2"))
        Bio::FlatFileIndex.build(File.join(dir, "idx"), [first, EXAMPLE2, first], format: "FASTA")
        Bio::FlatFileIndex.open(File.join(dir, "idx")) do |index|
          index.sources.map(&.path).should eq([first, EXAMPLE2])
          index.locate("x2").first.file_id.should eq(0)
          index.locate("At1g11545.1").first.file_id.should eq(1)
          index["At1g11545.1"].definition.to_s.should start_with("At1g11545.1 68414.m01326")
        end
      end
    end

    it "finds every key among many with shared prefixes" do
      with_tempdir do |dir|
        ids = (0...1500).map { |number| "s#{number}" }
        source = write_source(dir, "many.fa", fasta(ids.shuffle(Random.new(7))))
        Bio::FlatFileIndex.build(File.join(dir, "idx"), [source], format: "FASTA")
        Bio::FlatFileIndex.open(File.join(dir, "idx")) do |index|
          index.size.should eq(ids.size)
          ids.each { |id| index.locate(id).map(&.key).should eq([id]) }
          %w[s s1500 s01 t a].each { |id| index.locate(id).should be_empty }
          keys = [] of String
          index.each_location { |location| keys << location.key }
          keys.should eq(ids.sort)
        end
      end
    end

    it "indexes FASTA accessions from the header" do
      with_tempdir do |dir|
        source = write_source(dir, "nr.fa", ">gi|671595|emb|CAA85678.1| rubisco\nMK\n>sp|P12345|AAT_RABIT x\nMK\n")
        Bio::FlatFileIndex.build(File.join(dir, "idx"), [source], format: Bio::FastaFormat)
        Bio::FlatFileIndex.open(File.join(dir, "idx")) do |index|
          index.locate("CAA85678", "ACC").map(&.key).should eq(["gi|671595|emb|CAA85678.1|"])
          index["P12345"].entry_id.should eq("sp|P12345|AAT_RABIT")
        end
      end
    end

    it "limits secondary namespaces to the ones asked for" do
      with_tempdir do |dir|
        Bio::FlatFileIndex.build(dir, [GENBANK], format: "GenBank", namespaces: ["VERSION"])
        File.exists?(File.join(dir, "id_ACCESSION.index")).should be_false
        Bio::FlatFileIndex.open(dir) do |index|
          index.secondary_namespaces.should eq(["VERSION"])
          index.includes?("U49845").should be_false
          index.includes?("U49845.1").should be_true
        end
        expect_raises(ArgumentError, /GenBank has no namespace "GI"/) do
          Bio::FlatFileIndex.build(dir, [GENBANK], format: "GenBank", namespaces: ["GI"])
        end
      end
    end

    it "builds an empty index for a given format" do
      with_tempdir do |dir|
        Bio::FlatFileIndex.build(dir, [] of String, format: "FASTQ")
        Bio::FlatFileIndex.open(dir) do |index|
          index.size.should eq(0)
          index["x"]?.should be_nil
        end
        expect_raises(ArgumentError, /without sources/) { Bio::FlatFileIndex.build(dir, [] of String) }
      end
    end

    it "rejects entries without an ID" do
      with_tempdir do |dir|
        source = write_source(dir, "bare.fa", ">a\nAC\n>\nGT\n")
        expect_raises(Bio::FlatFileIndex::Error, /byte 6 .*bare\.fa has no usable ID ID \(nil\)/) do
          Bio::FlatFileIndex.build(File.join(dir, "idx"), [source], format: "FASTA")
        end
        Dir.exists?(File.join(dir, "idx")).should be_false
      end
    end

    it "raises ParseError for malformed sources unless lenient" do
      with_tempdir do |dir|
        source = write_source(dir, "junk.fa", "junk\n>a\nAC\n")
        expect_raises(Bio::ParseError, /Expected ">"/) do
          Bio::FlatFileIndex.build(File.join(dir, "idx"), [source], format: "FASTA")
        end
        Log.capture("bio.fasta") do
          Bio::FlatFileIndex.build(File.join(dir, "idx"), [source], format: "FASTA", lenient: true)
        end
        Bio::FlatFileIndex.open(File.join(dir, "idx"), &.locate("a").first.offset).should eq(5)
      end
    end
  end

  describe "duplicate IDs" do
    it "raises by default, naming each location, and writes nothing" do
      with_tempdir do |dir|
        error = expect_raises(Bio::FlatFileIndex::DuplicateKeyError) do
          Bio::FlatFileIndex.build(dir, [EXAMPLE1], format: "FASTA")
        end
        error.key.should eq("At1g02580")
        error.locations.map(&.offset).should eq([0, File.read(EXAMPLE1).index!(">At1g02580 -")])
        error.message.to_s.should contain("example1.txt byte 0")
        Dir.children(dir).should be_empty
      end
    end

    it "keeps the first entry with Duplicates::First and logs the rest" do
      with_tempdir do |dir|
        Log.capture("bio.flat_file_index") do |logs|
          Bio::FlatFileIndex.build(dir, [EXAMPLE1], format: "FASTA", duplicates: :first)
          logs.check(:warn, /Duplicate primary ID "At1g02580".*dropped 1 later/)
          logs.check(:warn, /Duplicate primary ID "At1g65300:".*dropped 2 later/)
        end
        Bio::FlatFileIndex.open(dir) do |index|
          index.duplicates.should eq(Bio::FlatFileIndex::Duplicates::First)
          index.size.should eq(2)
          index["At1g65300:"].definition.should eq("At1g65300: mRNA 837bp")
        end
      end
    end

    it "keeps every entry with Duplicates::All, in source order" do
      with_tempdir do |dir|
        Bio::FlatFileIndex.build(dir, [EXAMPLE1], format: "FASTA", duplicates: :all)
        Bio::FlatFileIndex.open(dir) do |index|
          index.size.should eq(5)
          index.fetch_all("At1g65300:").map(&.definition).should eq([
            "At1g65300: mRNA 837bp",
            "At1g65300: mRNA 837bp (shortened at end)",
            "At1g65300: mRNA 837bp (shortened from start)",
          ])
          index["At1g02580"].definition.should eq("At1g02580 mRNA (2291 bp) UTR's and CDS")
          both = index.get_by_id("At1g02580")
          both.should eq(index.locate("At1g02580").join { |location| index.raw(location) })
          both.should start_with(">At1g02580 mRNA")
          both.should contain("\n>At1g02580 - shortened")
          index.get_by_id("missing").should eq("")
        end
      end
    end

    it "detects duplicates across sources" do
      with_tempdir do |dir|
        a = write_source(dir, "a.fa", fasta("x", "y"))
        b = write_source(dir, "b.fa", fasta("y"))
        error = expect_raises(Bio::FlatFileIndex::DuplicateKeyError) do
          Bio::FlatFileIndex.build(File.join(dir, "idx"), [a, b], format: "FASTA")
        end
        error.locations.map(&.path).should eq([a, b])
      end
    end
  end

  describe "persistence" do
    it "writes an OBDA flat/1 directory and reopens it" do
      with_tempdir do |dir|
        Bio::FlatFileIndex.build(dir, [GENBANK], format: Bio::GenBank)
        Dir.children(dir).sort.should eq(["config.dat", "id_ACCESSION.index", "id_VERSION.index", "key_LOCUS.key"])
        config = File.read(File.join(dir, "config.dat")).lines
        config[0..2].should eq(["index\tflat/1", "format\tURN:LSID:open-bio.org:genbank",
                                "fileid_0\t#{GENBANK}\t#{File.size(GENBANK)}"])
        config.should contain("primary_namespace\tLOCUS")
        config.should contain("secondary_namespaces\tACCESSION\tVERSION")
        config.should contain("bio_crystal_duplicates\traise")
        config.any?(&.starts_with?("bio_crystal_mtime_0\t")).should be_true

        key = File.read(File.join(dir, "key_LOCUS.key"))
        record = "SCU49845\t0\t0\t#{File.size(GENBANK) - 1}"
        key.should eq(record.size.to_s.rjust(4, '0') + record)
        File.read(File.join(dir, "id_ACCESSION.index")).should eq("0015U49845\tSCU49845")
        File.info(File.join(dir, "config.dat")).permissions.value.should eq(0o644)

        2.times do
          Bio::FlatFileIndex.open(dir, &.["U49845.1"].entry_id).should eq("SCU49845")
        end
      end
    end

    it "pads records to a fixed width" do
      with_tempdir do |dir|
        source = write_source(dir, "pad.fa", fasta("a", "long_identifier"))
        Bio::FlatFileIndex.build(File.join(dir, "idx"), [source], format: "FASTA")
        key = File.read(File.join(dir, "idx", "key_ID.key"))
        width = key[0, 4].to_i
        (key.bytesize - 4).should eq(2 * width)
        key[4, width].should eq("a\t0\t0\t#{RECORD}".ljust(width))
      end
    end

    it "replaces an earlier index in the same directory" do
      with_tempdir do |dir|
        idx = File.join(dir, "idx")
        Bio::FlatFileIndex.build(idx, [GENBANK], format: Bio::GenBank)
        Bio::FlatFileIndex.build(idx, [EMBL], format: Bio::EMBL)
        Dir.children(idx).sort.should eq(["config.dat", "id_AC.index", "id_SV.index", "key_ID.key"])
        Bio::FlatFileIndex.open(idx) do |index|
          index.includes?("SCU49845").should be_false
          index.includes?("AB090716").should be_true
        end
      end
    end

    it "opens indexes written by other OBDA implementations" do
      with_tempdir do |dir|
        File.write(File.join(dir, "config.dat"), <<-CONFIG)
          index\tflat/1
          format\tgenbank
          fileid_0\t#{GENBANK}\t#{File.size(GENBANK)}
          primary_namespace\tLOCUS
          secondary_namespaces\tACCESSION

          CONFIG
        record = "SCU49845\t0\t0\t#{File.size(GENBANK) - 1}"
        File.write(File.join(dir, "key_LOCUS.key"), "0040" + record.ljust(40))
        File.write(File.join(dir, "id_ACCESSION.index"), "0020" + "U49845\tSCU49845".ljust(20, '\0'))
        Bio::FlatFileIndex.open(dir) do |index|
          index.sources.first.mtime.should be_nil
          index.duplicates.should eq(Bio::FlatFileIndex::Duplicates::Raise)
          index["U49845"].entry_id.should eq("SCU49845")
          index.stale_sources.should be_empty
        end
      end
    end

    it "raises InvalidIndexError for missing, foreign, and damaged indexes" do
      with_tempdir do |dir|
        expect_raises(Bio::FlatFileIndex::InvalidIndexError, /No flat-file index in/) do
          Bio::FlatFileIndex.open(File.join(dir, "absent"))
        end

        File.write(File.join(dir, "config.dat"), "index\tBerkeleyDB/1\nformat\tgenbank\n")
        expect_raises(Bio::FlatFileIndex::InvalidIndexError, /Berkeley DB index, which is not supported/) do
          Bio::FlatFileIndex.open(dir)
        end

        File.write(File.join(dir, "config.dat"), "index\tflat/1\nformat\tURN:LSID:open-bio.org:pdb\nprimary_namespace\tID\n")
        expect_raises(Bio::FlatFileIndex::InvalidIndexError, /No flat-file index scheme for/) do
          Bio::FlatFileIndex.open(dir)
        end

        Bio::FlatFileIndex.build(dir, [GENBANK], format: Bio::GenBank)
        key = File.join(dir, "key_LOCUS.key")
        File.write(key, File.read(key)[0...-1])
        expect_raises(Bio::FlatFileIndex::InvalidIndexError, /Truncated index file/) do
          Bio::FlatFileIndex.open(dir, &.size)
        end
        File.write(key, "xx")
        expect_raises(Bio::FlatFileIndex::InvalidIndexError, /Bad record width/) do
          Bio::FlatFileIndex.open(dir, &.size)
        end
      end
    end

    it "raises on a closed index" do
      with_tempdir do |dir|
        Bio::FlatFileIndex.build(dir, [GENBANK], format: Bio::GenBank)
        index = Bio::FlatFileIndex.open(dir)
        index.close
        index.close
        index.closed?.should be_true
        expect_raises(IO::Error, /Closed/) { index.locate("SCU49845") }
      end
    end
  end

  describe "stale and truncated sources" do
    it "raises StaleSourceError when a source grows or shrinks" do
      with_tempdir do |dir|
        source = write_source(dir, "s.fa", fasta("a", "b"))
        idx = File.join(dir, "idx")
        Bio::FlatFileIndex.build(idx, [source], format: "FASTA")

        File.open(source, "a", &.print(fasta("c")))
        Bio::FlatFileIndex.open(idx) do |index|
          index.stale_sources.should eq([source])
          error = expect_raises(Bio::FlatFileIndex::StaleSourceError, /Source changed since it was indexed/) { index["a"] }
          error.path.should eq(source)
          error.message.to_s.should contain("Bio::FlatFileIndex.update")
        end

        File.write(source, fasta("a")[0, 10])
        Bio::FlatFileIndex.open(idx) do |index|
          expect_raises(Bio::FlatFileIndex::StaleSourceError) { index["b"] }
        end

        File.delete(source)
        Bio::FlatFileIndex.open(idx) do |index|
          index.stale_sources.should eq([source])
          expect_raises(Bio::FlatFileIndex::StaleSourceError) { index["a"] }
        end
      end
    end

    it "checks the entry itself when size and time are unchanged" do
      with_tempdir do |dir|
        source = write_source(dir, "s.fa", fasta("a", "b"))
        idx = File.join(dir, "idx")
        Bio::FlatFileIndex.build(idx, [source], format: "FASTA")

        # Same size, same time, entries swapped: a different ID at the offset.
        rewrite_keeping_mtime(source, fasta("b", "a"))
        Bio::FlatFileIndex.open(idx) do |index|
          index.stale_sources.should be_empty
          expect_raises(Bio::FlatFileIndex::StaleSourceError, /byte 0 is no longer "a"/) { index["a"] }
          expect_raises(Bio::FlatFileIndex::StaleSourceError) { index.raw?("b") }
        end

        # Same size and time, but the offset now falls inside an entry.
        rewrite_keeping_mtime(source, ">ab record a\nACGTACGTTTGGAA\n" + fasta("b")[0, 2 * RECORD - 28])
        Bio::FlatFileIndex.open(idx) do |index|
          expect_raises(Bio::FlatFileIndex::StaleSourceError, /not a FASTA entry|not one FASTA entry/) { index["b"] }
        end
      end
    end

    it "raises when a record points past the end of its source" do
      with_tempdir do |dir|
        # A source of the recorded size, but a record from a longer version.
        source = write_source(dir, "s.fa", fasta("a"))
        File.write(File.join(dir, "config.dat"),
          "index\tflat/1\nformat\tfasta\nfileid_0\t#{source}\t#{RECORD}\nprimary_namespace\tID\n")
        File.write(File.join(dir, "key_ID.key"), "0009b\t0\t#{RECORD}\t#{RECORD}")
        Bio::FlatFileIndex.open(dir) do |index|
          expect_raises(Bio::FlatFileIndex::StaleSourceError, /shorter than the indexed entry "b"/) { index["b"] }
        end
      end
    end
  end

  describe ".update" do
    it "adds new sources and reads only those" do
      with_tempdir do |dir|
        a = write_source(dir, "a.fa", fasta("a1", "a2"))
        b = write_source(dir, "b.fa", fasta("b1"))
        idx = File.join(dir, "idx")
        Bio::FlatFileIndex.build(idx, [a], format: "FASTA")

        Bio::FlatFileIndex.update(idx, [b, a]).should eq([b])
        Bio::FlatFileIndex.open(idx) do |index|
          index.sources.map(&.path).should eq([a, b])
          index["a2"].entry_id.should eq("a2")
          index.locate("b1").first.file_id.should eq(1)
        end
      end
    end

    it "does nothing, and rewrites nothing, when no source changed" do
      with_tempdir do |dir|
        a = write_source(dir, "a.fa", fasta("a1"))
        idx = File.join(dir, "idx")
        Bio::FlatFileIndex.build(idx, [a], format: "FASTA")
        before = index_bytes(idx)
        Bio::FlatFileIndex.update(idx).should be_empty
        Bio::FlatFileIndex.update(idx, [a]).should be_empty
        index_bytes(idx).should eq(before)
      end
    end

    it "re-reads changed sources and drops their old IDs and accessions" do
      with_tempdir do |dir|
        a = write_source(dir, "a.fa", ">gi|1|emb|AAA11111.1| one\nMK\n>gi|2|emb|BBB22222.1| two\nMK\n")
        b = write_source(dir, "b.fa", ">gi|3|emb|CCC33333.1| three\nMK\n")
        idx = File.join(dir, "idx")
        Bio::FlatFileIndex.build(idx, [a, b], format: "FASTA")

        File.write(a, ">gi|2|emb|DDD44444.1| two again\nMKV\n>gi|5|emb|EEE55555.1| five\nMK\n")
        Bio::FlatFileIndex.update(idx).should eq([a])
        Bio::FlatFileIndex.open(idx) do |index|
          index.stale_sources.should be_empty
          index.includes?("gi|1|emb|AAA11111.1|").should be_false
          index.includes?("AAA11111").should be_false
          index.includes?("BBB22222").should be_false
          index["DDD44444"].definition.should eq("gi|2|emb|DDD44444.1| two again")
          index["EEE55555"].entry_id.should eq("gi|5|emb|EEE55555.1|")
          index["CCC33333"].entry_id.should eq("gi|3|emb|CCC33333.1|")
          index.size.should eq(3)
        end
      end
    end

    it "keeps secondary IDs right when a changed source shares IDs with a kept one" do
      with_tempdir do |dir|
        a = write_source(dir, "a.fa", ">gi|1|emb|AAA11111.1| first\nMK\n")
        b = write_source(dir, "b.fa", ">gi|1|emb|AAA11111.1| second\nMK\n>other\nMK\n")
        idx = File.join(dir, "idx")
        Bio::FlatFileIndex.build(idx, [a, b], format: "FASTA", duplicates: :all)

        File.write(b, ">other\nMKV\n")
        Bio::FlatFileIndex.update(idx).should eq([b])
        Bio::FlatFileIndex.open(idx) do |index|
          index.fetch_all("AAA11111").map(&.definition).should eq(["gi|1|emb|AAA11111.1| first"])
          index.fetch_all("gi|1|emb|AAA11111.1|").size.should eq(1)
        end
      end
    end

    it "drops the accessions of an entry another source takes its ID from" do
      with_tempdir do |dir|
        # Under First, a changed earlier source takes over an ID a later one held.
        original = File.read(GENBANK)
        a = write_source(dir, "a.gb", original.sub("LOCUS       SCU49845", "LOCUS       SCX49845"))
        b = write_source(dir, "b.gb", original.sub("ACCESSION   U49845", "ACCESSION   U99999"))
        idx = File.join(dir, "idx")
        Bio::FlatFileIndex.build(idx, [a, b], format: "GenBank", duplicates: :first)
        Bio::FlatFileIndex.open(idx, &.locate("U99999").map(&.path)).should eq([b])

        File.write(a, original)
        Bio::FlatFileIndex.update(idx).should eq([a])
        Bio::FlatFileIndex.open(idx) do |index|
          index.includes?("SCX49845").should be_false
          index.locate("SCU49845").map(&.path).should eq([a])
          index.locate("U49845").map(&.path).should eq([a])
          index.locate("U99999").should be_empty
        end
      end
    end

    it "keeps the duplicate policy and leaves the index unchanged when it fails" do
      with_tempdir do |dir|
        a = write_source(dir, "a.fa", fasta("x"))
        b = write_source(dir, "b.fa", fasta("x"))
        idx = File.join(dir, "idx")
        Bio::FlatFileIndex.build(idx, [a], format: "FASTA")
        before = index_bytes(idx)

        expect_raises(Bio::FlatFileIndex::DuplicateKeyError) { Bio::FlatFileIndex.update(idx, [b]) }
        index_bytes(idx).should eq(before)

        File.delete(a)
        expect_raises(Bio::FlatFileIndex::StaleSourceError, /missing/) { Bio::FlatFileIndex.update(idx, [b]) }
        index_bytes(idx).should eq(before)
        Dir.children(idx).none?(&.ends_with?(".tmp")).should be_true
      end
    end
  end

  describe "unseekable sources" do
    it "rejects a FIFO without opening it" do
      with_tempdir do |dir|
        fifo = File.join(dir, "fifo")
        LibC.mkfifo(fifo.check_no_null_byte, 0o600).should eq(0)
        error = expect_raises(Bio::FlatFileIndex::UnseekableSourceError, /Cannot index a pipe; index needs a regular file/) do
          Bio::FlatFileIndex.build(File.join(dir, "idx"), [fifo], format: "FASTA")
        end
        error.path.should eq(fifo)
        Dir.exists?(File.join(dir, "idx")).should be_false
      end
    end

    it "rejects directories and character devices" do
      with_tempdir do |dir|
        expect_raises(Bio::FlatFileIndex::UnseekableSourceError, /Cannot index a directory/) do
          Bio::FlatFileIndex.build(File.join(dir, "idx"), [dir], format: "FASTA")
        end
        expect_raises(Bio::FlatFileIndex::UnseekableSourceError, /Cannot index a character device/) do
          Bio::FlatFileIndex.build(File.join(dir, "idx"), ["/dev/null"], format: "FASTA")
        end
        expect_raises(Bio::FlatFileIndex::Error, /No such source file/) do
          Bio::FlatFileIndex.build(File.join(dir, "idx"), [File.join(dir, "absent.fa")], format: "FASTA")
        end
      end
    end

    it "rejects gzip-compressed files" do
      with_tempdir do |dir|
        path = File.join(dir, "seqs.fa.gz")
        File.open(path, "wb") { |file| Compress::Gzip::Writer.open(file, &.print(fasta("a"))) }
        expect_raises(Bio::FlatFileIndex::UnseekableSourceError, /gzip.*seqs\.fa\.gz/) do
          Bio::FlatFileIndex.build(File.join(dir, "idx"), [path], format: "FASTA")
        end
        Bio::FlatFileIndex.build(File.join(dir, "idx"), [] of String, format: "FASTA")
        expect_raises(Bio::FlatFileIndex::UnseekableSourceError, /gzip/) do
          Bio::FlatFileIndex.update(File.join(dir, "idx"), [path])
        end
      end
    end

    it "scans seekable IOs and rejects pipes and wrappers" do
      text = fasta("a", "b")
      found = [] of {String?, Int64, Int64}
      Bio::FlatFileIndex.scan(IO::Memory.new(text), Bio::FastaFormat) do |entry, offset, length|
        found << {entry.entry_id, offset, length}
      end
      found.should eq([{"a", 0, RECORD}, {"b", RECORD, RECORD}])

      IO.pipe do |reader, writer|
        writer.print(text)
        writer.close
        expect_raises(Bio::FlatFileIndex::UnseekableSourceError, /Cannot index a pipe/) do
          Bio::FlatFileIndex.scan(reader, "FASTA") { }
        end
      end
      expect_raises(Bio::FlatFileIndex::UnseekableSourceError, /Cannot index a ChunkedIO/) do
        Bio::FlatFileIndex.scan(ChunkedIO.new(IO::Memory.new(text)), "FASTA") { }
      end
      expect_raises(ArgumentError, /No flat-file index scheme for GFF3/) do
        Bio::FlatFileIndex.scan(IO::Memory.new(text), "GFF3") { }
      end
    end
  end

  describe Bio::FlatFileIndex::Scheme do
    it "looks schemes up by format, OBDA name, URN, and class" do
      scheme = Bio::FlatFileIndex::Scheme
      scheme.for("GenBank").should be(scheme.for(Bio::GenBank))
      scheme.for("genbank").format.should eq("GenBank")
      scheme.for("URN:LSID:open-bio.org:swiss").format.should eq("UniProtKB")
      scheme.names.should eq(["FASTA", "FASTQ", "GenBank", "GenPept", "EMBL", "UniProtKB"])
      expect_raises(ArgumentError, /Invalid namespace name "a b"/) do
        scheme.new("X", "x", Bio::FastaFormat, "a b")
      end
    end
  end
end
