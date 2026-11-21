require "../spec_helper"
require "log/spec"

# Runs *block* strictly and expects a ParseError in *format* on *line*.
private def strict_error(format : String, line : Int, message : Regex, & : ->) : Nil
  error = expect_raises(Bio::ParseError, message) { yield }
  error.format.should eq(format)
  error.line_number.should eq(line)
end

describe Bio::UCSC::RefFlat do
  row = "MYGENE\tNM_1.1\tchr1\t+\t100\t400\t130\t380\t2\t100,300,\t200,400,"

  it "reads rows, strands, and noncoding transcripts" do
    text = "#geneName\tname\n#{row}\n" \
           "MYGENE\tNM_1.2\tchr1\t+\t100\t400\t150\t150\t2\t100,300\t200,400\n" \
           "REV\tNM_2.1\tchr2\t-\t50\t90\t60\t80\t1\t50,\t90,\n"
    records = Bio::UCSC::RefFlat.parse(text)
    records.size.should eq(3)
    first = records[0]
    first.gene_name.should eq("MYGENE")
    first.name.should eq("NM_1.1")
    first.chrom.should eq("chr1")
    first.tx.to_range.should eq(100...400)
    first.cds.not_nil!.to_range.should eq(130...380)
    first.exons.map(&.to_range).should eq([100...200, 300...400])
    first.line_number.should eq(2)
    records[1].cds.should be_nil
    records[1].to_transcript.coding?.should be_false
    records[2].strand.should eq(Bio::Strand::Reverse)
    tx = first.to_transcript
    tx.genomic_to_protein?(130).should eq(0)
    tx.attributes["gene_name"].should eq("MYGENE")
    tx.genomic_to_mrna?(300).should eq(100)
  end

  it "builds an annotation grouped by gene" do
    model = Bio::UCSC::RefFlat.gene_models(row + "\n" + row.sub("NM_1.1", "NM_1.2"))
    model["chr1"]["MYGENE"].transcripts.size.should eq(2)
    Bio::UCSC::RefFlat.parse(IO::Memory.new(row)).size.should eq(1)
  end

  it "ignores blank lines, CRLF endings, and a missing final newline" do
    Bio::UCSC::RefFlat.parse("\n#{row}\r\n\r\n#{row.sub("NM_1.1", "NM_1.2")}").size.should eq(2)
  end

  it "accepts exons that touch and a CDS at the exon ends" do
    rec = Bio::UCSC::RefFlat.parse("G\tT\tc\t+\t0\t20\t0\t20\t2\t0,10\t10,20").first
    rec.cds.not_nil!.to_range.should eq(0...20)
  end

  malformed = {
    "column count"           => "G\tT\tchr1\t+\t1\t2",
    "empty name"             => "G\t\tchr1\t+\t100\t400\t130\t380\t2\t100,300\t200,400",
    "bad strand"             => "G\tT\tchr1\t.\t100\t400\t130\t380\t2\t100,300\t200,400",
    "non-integer coordinate" => "G\tT\tchr1\t+\t1x0\t400\t130\t380\t2\t100,300\t200,400",
    "negative coordinate"    => "G\tT\tchr1\t+\t-5\t400\t130\t380\t2\t100,300\t200,400",
    "txStart after txEnd"    => "G\tT\tchr1\t+\t400\t100\t130\t380\t2\t100,300\t200,400",
    "cdsStart after cdsEnd"  => "G\tT\tchr1\t+\t100\t400\t380\t130\t2\t100,300\t200,400",
    "exon count mismatch"    => "G\tT\tchr1\t+\t100\t400\t130\t380\t3\t100,300\t200,400",
    "zero exons"             => "G\tT\tchr1\t+\t100\t400\t130\t380\t0\t\t",
    "empty exon"             => "G\tT\tchr1\t+\t100\t400\t130\t380\t2\t100,300\t100,400",
    "overlapping exons"      => "G\tT\tchr1\t+\t100\t400\t130\t380\t2\t100,150\t200,400",
    "bad exon list item"     => "G\tT\tchr1\t+\t100\t400\t130\t380\t2\t100,3z0\t200,400",
    "tx bounds not exons"    => "G\tT\tchr1\t+\t90\t400\t130\t380\t2\t100,300\t200,400",
    "cds in intron"          => "G\tT\tchr1\t+\t100\t400\t130\t250\t2\t100,300\t200,400",
  }

  malformed.each do |name, bad|
    it "rejects a row with #{name} (strict) and skips it (lenient)" do
      strict_error("refFlat", 2, /./) { Bio::UCSC::RefFlat.parse("#{row}\n#{bad}\n") }
      Log.capture("bio.refflat") do |logs|
        Bio::UCSC::RefFlat.parse("#{row}\n#{bad}\n#{row}\n", lenient: true).size.should eq(2)
        logs.check(:warn, /skipping the row/)
      end
    end
  end

  it "reports the byte offset of the bad row" do
    error = expect_raises(Bio::ParseError) { Bio::UCSC::RefFlat.parse("#{row}\nbad\n") }
    error.byte_offset.should eq(row.bytesize + 1)
  end
end

describe Bio::UCSC::CytoBand do
  text = "chr1\t0\t2300000\tp36.33\tgneg\n" \
         "chr1\t2300000\t5400000\tp36.32\tgpos25\n" \
         "chr1\t121700000\t125100000\tp11.1\tacen\n" \
         "chr1\t125100000\t128900000\tq11\tacen\n" \
         "chr1\t128900000\t143200000\tq12\tgvar\n" \
         "chrX\t0\t4300000\tp22.33\tgneg\n"

  it "reads bands" do
    map = Bio::UCSC::CytoBand.parse(text)
    map.bands.size.should eq(6)
    map.chromosomes.should eq(["chr1", "chrX"])
    map.bands("chr1").first.name.should eq("p36.33")
    map.bands("chr1").first.stain.should eq(Bio::UCSC::CytoBand::Stain::Gneg)
    map.bands("chr1")[2].centromere?.should be_true
    map.bands("chr1")[3].arm.should eq('q')
    map.bands("chr1").first.arm.should eq('p')
  end

  it "finds the band at a zero-based position" do
    map = Bio::UCSC::CytoBand.parse(text)
    map.band_at?("chr1", 0).not_nil!.name.should eq("p36.33")
    map.band_at?("chr1", 2_299_999).not_nil!.name.should eq("p36.33")
    map.band_at?("chr1", 2_300_000).not_nil!.name.should eq("p36.32") # half-open
    map.band_at?("chr1", 5_400_000).should be_nil                     # a gap
    map.band_at?("chr1", -1).should be_nil
    map.band_at?("chr9", 5).should be_nil
    map.band_at("1", 0).name.should eq("p36.33") # chr prefix is optional
    expect_raises(KeyError, /chr1:5400000/) { map.band_at("chr1", 5_400_000) }
  end

  it "writes a cytogenetic locus for a span" do
    map = Bio::UCSC::CytoBand.parse(text)
    map.locus("chr1", Bio::Span.new(1_000_000, 3_000_000)).should eq("1p36.33-p36.32")
    map.locus("chr1", Bio::Span.new(1_000_000, 2_300_000)).should eq("1p36.33")
    map.locus("chr1", Bio::Span.new(2_300_000, 2_300_000)).should eq("1p36.32") # a site
    map.locus("chr1", Bio::Span.new(120_000_000, 130_000_000)).should eq("1p11.1-q12")
    map.locus("chrX", Bio::Span.new(0, 10)).should eq("Xp22.33")
    map.locus("chr1", Bio::Span.new(5_400_000, 6_000_000)).should be_nil
    map.bands_in("chr1", Bio::Span.new(2_299_999, 2_300_001)).map(&.name).should eq(["p36.33", "p36.32"])
  end

  malformed = {
    "column count"      => "chr1\t0\t10\tp1",
    "empty band"        => "chr1\t0\t10\t\tgneg",
    "non-integer start" => "chr1\tx\t10\tp1\tgneg",
    "empty interval"    => "chr1\t10\t10\tp1\tgneg",
    "reversed interval" => "chr1\t10\t5\tp1\tgneg",
    "negative start"    => "chr1\t-1\t5\tp1\tgneg",
  }

  malformed.each do |name, bad|
    it "rejects a row with #{name} (strict) and skips it (lenient)" do
      strict_error("cytoBand", 2, /./) { Bio::UCSC::CytoBand.parse("chr1\t0\t5\tp1\tgneg\n#{bad}\n") }
      Log.capture("bio.cytoband") do |logs|
        Bio::UCSC::CytoBand.parse("chr1\t0\t5\tp1\tgneg\n#{bad}\n", lenient: true).bands.size.should eq(1)
        logs.check(:warn, /skipping the row/)
      end
    end
  end

  it "handles an unknown stain by policy" do
    strict_error("cytoBand", 1, /Unknown stain "gpos33"/) { Bio::UCSC::CytoBand.parse("chr1\t0\t5\tp1\tgpos33\n") }
    Log.capture("bio.cytoband") do |logs|
      band = Bio::UCSC::CytoBand.parse("chr1\t0\t5\tp1\tgpos33\n", lenient: true).bands.first
      band.stain.should eq(Bio::UCSC::CytoBand::Stain::Unknown)
      logs.check(:warn, /keeping the band/)
    end
  end

  it "rejects overlapping bands" do
    overlap = "chr1\t0\t10\tp1\tgneg\nchr1\t5\t20\tp2\tgneg\n"
    strict_error("cytoBand", 2, /overlaps the previous band/) { Bio::UCSC::CytoBand.parse(overlap) }
    Bio::UCSC::CytoBand.parse(overlap, lenient: true).bands.size.should eq(1)
  end

  it "skips comments and blank lines" do
    Bio::UCSC::CytoBand.parse("# header\n\nchr1\t0\t5\tp1\tgneg\n").bands.size.should eq(1)
  end
end

describe Bio::HGNC do
  header = "HGNC ID\tApproved symbol\tApproved name\tStatus\tLocus type\tChromosome\tAlias symbols\tPrevious symbols\tPrevious names\tNCBI Gene ID\tEnsembl gene ID\tUniProt IDs\tCustom col"
  rows = [
    "HGNC:5\tA1BG\talpha-1-B glycoprotein\tApproved\tgene with protein product\t19q13.43\tABG, GAB\t\t\t1\tENSG00000121410\tP04217\tx",
    "HGNC:37133\tA1BG-AS1\tA1BG antisense RNA 1\tApproved\tRNA, long non-coding\t19q13.43\tFLJ23569|NCRNA00181\tNCRNA00181\t\"A1BG antisense RNA (non-protein coding) 1|other, name\"\t503538\t\t\t",
    "HGNC:7\tOLD1\told gene\tSymbol Withdrawn\t\t\tGAB\t\t\t\t\t\t",
  ]
  text = ([header] + rows).join("\n") + "\n"

  it "reads the legacy download by header" do
    table = Bio::HGNC.parse(text)
    table.size.should eq(3)
    a1bg = table["A1BG"]
    a1bg.hgnc_id.should eq("HGNC:5")
    a1bg.name.should eq("alpha-1-B glycoprotein")
    a1bg.approved?.should be_true
    a1bg.location.should eq("19q13.43")
    a1bg.aliases.should eq(["ABG", "GAB"])
    a1bg.entrez_id.should eq("1")
    a1bg.ensembl_gene_id.should eq("ENSG00000121410")
    a1bg.uniprot_ids.should eq(["P04217"])
    a1bg.extra.should eq({"custom_col" => "x"})
    a1bg.previous_symbols.should be_empty
    table["OLD1"].approved?.should be_false
    table["A1BG-AS1"].previous_names.should eq(["A1BG antisense RNA (non-protein coding) 1", "other, name"])
    table["A1BG-AS1"].previous_symbols.should eq(["NCRNA00181"])
    table["A1BG-AS1"].aliases.should eq(["FLJ23569", "NCRNA00181"])
  end

  it "reads the current column names and bare numeric IDs" do
    modern = "hgnc_id\tsymbol\tname\tlocus_group\tlocation\talias_symbol\tprev_symbol\tentrez_id\n" \
             "5\tA1BG\talpha-1-B glycoprotein\tprotein-coding gene\t19q13.43\t\"ABG|GAB\"\t\t1\n"
    record = Bio::HGNC.parse(modern)["A1BG"]
    record.hgnc_id.should eq("HGNC:5")
    record.locus_group.should eq("protein-coding gene")
    record.aliases.should eq(["ABG", "GAB"])
  end

  it "looks symbols up as approved, previous, or alias" do
    table = Bio::HGNC.parse(text)
    table.match("A1BG").map(&.[1]).should eq([Bio::HGNC::Match::Approved])
    table.match("NCRNA00181").map { |r, m| {r.symbol, m} }.should eq([{"A1BG-AS1", Bio::HGNC::Match::Previous}])
    table.lookup("GAB").map(&.symbol).sort!.should eq(["A1BG", "OLD1"]) # ambiguous alias
    table.lookup("ABG").map(&.symbol).should eq(["A1BG"])
    table.lookup("nope").should be_empty
    table["nope"]?.should be_nil
    expect_raises(KeyError, /nope/) { table["nope"] }
    table.by_id?("HGNC:5").not_nil!.symbol.should eq("A1BG")
    table.by_entrez?(503538).not_nil!.symbol.should eq("A1BG-AS1")
    table.by_entrez?("999").should be_nil
  end

  it "rejects a missing or unusable header whatever the mode" do
    expect_raises(Bio::ParseError, /No header/) { Bio::HGNC.parse("") }
    expect_raises(Bio::ParseError, /HGNC ID and a symbol/) { Bio::HGNC.parse("a\tb\n1\t2\n", lenient: true) }
    expect_raises(Bio::ParseError, /HGNC ID and a symbol/) { Bio::HGNC.parse("HGNC ID\tName\nHGNC:1\tx\n") }
  end

  malformed = {
    "column count" => "HGNC:1\tA",
    "empty ID"     => "\tA\tn",
    "malformed ID" => "HGNC:x1\tA\tn",
    "empty symbol" => "HGNC:1\t\tn",
    "duplicate ID" => "HGNC:5\tZZZ\tn",
  }

  malformed.each do |name, bad|
    it "rejects a row with #{name} (strict) and skips it (lenient)" do
      head = "HGNC ID\tApproved symbol\tApproved name\n"
      good = "HGNC:5\tA1BG\tx\n"
      strict_error("HGNC", 3, /./) { Bio::HGNC.parse("#{head}#{good}#{bad}\n") }
      Log.capture("bio.hgnc") do |logs|
        table = Bio::HGNC.parse("#{head}#{good}#{bad}\n", lenient: true)
        table.size.should eq(1)
        table["A1BG"].hgnc_id.should eq("HGNC:5") # the first duplicate is kept
        logs.check(:warn, /skipping the row/)
      end
    end
  end
end

describe Bio::GeneID do
  text = "# geneid report\n" \
         "ctg1\tgeneid_v1.4\tFirst\t101\t200\t5.2\t+\t0\tctg1_1\n" \
         "ctg1\tgeneid_v1.4\tInternal\t201\t300\t4.0\t+\t1\tctg1_1\n" \
         "ctg1\tgeneid_v1.4\tTerminal\t401\t500\t3.1\t+\t2\tctg1_1\n" \
         "ctg1\tgeneid_v1.4\tSingle\t901\t990\t9.9\t-\t.\tctg1_2\n" \
         "ctg1\tgeneid_v1.4\tPromoter\t50\t60\t1.0\t+\t.\tctg1_1\n"

  it "builds one transcript per gene, with the first exon's frame as phase" do
    report = Bio::GeneID.parse(text)
    report.rows.size.should eq(5)
    report.sites.map(&.feature).should eq(["Promoter"])
    report.transcripts.map(&.id).should eq(["ctg1_1", "ctg1_2"])
    one = report.transcripts[0]
    one.exons.to_a.map(&.to_range).should eq([100...300, 400...500]) # touching First/Internal merge
    one.cds.not_nil!.to_range.should eq(100...500)
    one.phase.should eq(0)
    two = report.transcripts[1]
    two.strand.should eq(Bio::Strand::Reverse)
    two.exons.to_a.map(&.to_range).should eq([900...990])
    two.phase.should eq(0)
    report.genes.map(&.id).sort!.should eq(["ctg1_1", "ctg1_2"])
    report.rows[0].score.should eq(5.2)
    report.rows[3].frame.should be_nil
  end

  it "takes the phase from the 3'-most row on the reverse strand" do
    rev = "c\tg\tFirst\t301\t400\t1\t-\t2\tx\nc\tg\tTerminal\t101\t200\t1\t-\t0\tx\n"
    Bio::GeneID.parse(rev).transcripts.first.phase.should eq(2)
  end

  it "reads whitespace-separated rows" do
    spaced = "ctg1 geneid_v1.4 Single 11 40 2.0 + 0 ctg1_9 extra words\n"
    report = Bio::GeneID.parse(spaced)
    report.rows.first.group.should eq("ctg1_9 extra words")
    report.rows.first.gene_id.should eq("ctg1_9")
    report.transcripts.first.exons.first.to_range.should eq(10...40)
  end

  malformed = {
    "column count"   => "ctg1\tgeneid\tFirst\t1\t9\t1\t+\t0",
    "bad start"      => "ctg1\tgeneid\tFirst\tx\t9\t1\t+\t0\tg",
    "zero start"     => "ctg1\tgeneid\tFirst\t0\t9\t1\t+\t0\tg",
    "reversed range" => "ctg1\tgeneid\tFirst\t9\t1\t1\t+\t0\tg",
    "bad strand"     => "ctg1\tgeneid\tFirst\t1\t9\t1\t.\t0\tg",
  }

  malformed.each do |name, bad|
    it "rejects a row with #{name} (strict) and skips it (lenient)" do
      strict_error("GeneID", 2, /./) { Bio::GeneID.parse("ctg1\tgeneid\tSingle\t1\t9\t1\t+\t0\tok\n#{bad}\n") }
      Log.capture("bio.geneid") do |logs|
        report = Bio::GeneID.parse("ctg1\tgeneid\tSingle\t1\t9\t1\t+\t0\tok\n#{bad}\n", lenient: true)
        report.rows.size.should eq(1)
        logs.check(:warn, /skipping the row/)
      end
    end
  end

  it "recovers from a bad score or frame only in lenient mode" do
    {"ctg1\tg\tFirst\t1\t9\tabc\t+\t0\tg" => "score", "ctg1\tg\tFirst\t1\t9\t1\t+\t7\tg" => "frame"}.each do |row, what|
      strict_error("GeneID", 1, /#{what}|Frame|Score/i) { Bio::GeneID.parse(row + "\n") }
      Log.capture("bio.geneid") do |logs|
        report = Bio::GeneID.parse(row + "\n", lenient: true)
        report.rows.size.should eq(1)
        logs.check(:warn, /reading it as/)
      end
    end
  end

  it "rejects genes with overlapping exons, or on two strands" do
    overlap = "c\tg\tFirst\t1\t50\t1\t+\t0\tx\nc\tg\tTerminal\t40\t90\t1\t+\t0\tx\n"
    expect_raises(Bio::ParseError, /overlapping/) { Bio::GeneID.parse(overlap) }
    Log.capture("bio.geneid") do |logs|
      Bio::GeneID.parse(overlap, lenient: true).transcripts.should be_empty
      logs.check(:warn, /skipping the gene/)
    end
    mixed = "c\tg\tFirst\t1\t50\t1\t+\t0\tx\nc\tg\tTerminal\t60\t90\t1\t-\t0\tx\n"
    expect_raises(Bio::ParseError, /different strands/) { Bio::GeneID.parse(mixed) }
  end
end

describe Bio::GeneMark do
  attrs = ->(gene : String, tx : String) { %(gene_id "#{gene}"; transcript_id "#{tx}";) }
  text = [
    "ctg1\tGeneMark.hmm\tCDS\t101\t200\t.\t+\t0\t#{attrs.call("1_g", "1_t")}",
    "ctg1\tGeneMark.hmm\tCDS\t301\t397\t.\t+\t1\t#{attrs.call("1_g", "1_t")}",
    "ctg1\tGeneMark.hmm\tstop_codon\t398\t400\t.\t+\t0\t#{attrs.call("1_g", "1_t")}",
    "ctg1\tGeneMark.hmm\tstart_codon\t101\t103\t.\t+\t0\t#{attrs.call("1_g", "1_t")}",
    "ctg1\tGeneMark.hmm\tCDS\t601\t690\t.\t-\t0\t#{attrs.call("2_g", "2_t")}",
    "# comment",
  ].join("\n") + "\n"

  it "groups CDS rows into transcripts and adds an outside stop codon" do
    report = Bio::GeneMark.parse(text)
    report.rows.size.should eq(5)
    report.transcripts.map(&.id).should eq(["1_t", "2_t"])
    one = report.transcripts[0]
    one.cds.not_nil!.to_range.should eq(100...400)
    one.exons.to_a.map(&.to_range).should eq([100...200, 300...400]) # stop codon joined its exon
    one.cds_spans.map(&.to_range).should eq([100...200, 300...400])
    one.phase.should eq(0)
    two = report.transcripts[1]
    two.strand.should eq(Bio::Strand::Reverse)
    two.cds.not_nil!.to_range.should eq(600...690)
    report.gene_models["ctg1"]["1_g"].transcripts.first.id.should eq("1_t")
    report.rows[1].frame.should eq(1)
  end

  it "does not duplicate a stop codon already inside the CDS" do
    inside = "c\tg\tCDS\t1\t12\t.\t+\t0\t#{attrs.call("g", "t")}\nc\tg\tstop_codon\t10\t12\t.\t+\t0\t#{attrs.call("g", "t")}\n"
    Bio::GeneMark.parse(inside).transcripts.first.cds.not_nil!.to_range.should eq(0...12)
  end

  it "adds a stop codon on the reverse strand at the low end" do
    rev = "c\tg\tCDS\t4\t12\t.\t-\t0\t#{attrs.call("g", "t")}\nc\tg\tstop_codon\t1\t3\t.\t-\t0\t#{attrs.call("g", "t")}\n"
    tx = Bio::GeneMark.parse(rev).transcripts.first
    tx.cds.not_nil!.to_range.should eq(0...12)
    tx.cds_size.should eq(12)
    tx.codon_count.should eq(4)
    tx.protein("ttagggtttcat").seq.should eq("MKP") # revcomp of atg aaa ccc taa, stop trimmed
    tx.protein("ttagggtttcat", stop: true).seq.should eq("MKP*")
  end

  it "uses exon rows for the exons when present" do
    rows = [
      "c\tg\texon\t1\t30\t.\t+\t.\t#{attrs.call("g", "t")}",
      "c\tg\tCDS\t10\t21\t.\t+\t0\t#{attrs.call("g", "t")}",
    ].join("\n")
    tx = Bio::GeneMark.parse(rows).transcripts.first
    tx.exons.to_a.map(&.to_range).should eq([0...30])
    tx.cds.not_nil!.to_range.should eq(9...21)
    tx.utr5.map(&.to_range).should eq([0...9])
    tx.utr3.map(&.to_range).should eq([21...30])
  end

  it "parses attribute text" do
    Bio::GeneMark.attributes(%(gene_id "g1"; transcript_id "t 1"; count 3;)).should eq({"gene_id" => "g1", "transcript_id" => "t 1", "count" => "3"})
    expect_raises(Bio::ParseError, /Malformed attribute/) { Bio::GeneMark.attributes("gene_id") }
  end

  both_ids = %(gene_id "a"; transcript_id "b";)
  gene_only = %(gene_id "a";)
  malformed = {
    "column count"        => "c\tg\tCDS\t1\t9\t.\t+\t0",
    "bad start"           => "c\tg\tCDS\tx\t9\t.\t+\t0\t#{both_ids}",
    "reversed range"      => "c\tg\tCDS\t9\t1\t.\t+\t0\t#{both_ids}",
    "bad strand on a CDS" => "c\tg\tCDS\t1\t9\t.\t.\t0\t#{both_ids}",
    "malformed attribute" => "c\tg\tCDS\t1\t9\t.\t+\t0\tgene_id",
    "missing transcript"  => "c\tg\tCDS\t1\t9\t.\t+\t0\t#{gene_only}",
  }

  malformed.each do |name, bad|
    it "rejects a row with #{name} (strict) and skips it (lenient)" do
      good = "c\tg\tCDS\t1\t9\t.\t+\t0\t#{attrs.call("ok", "ok_t")}"
      strict_error("GeneMark", 2, /./) { Bio::GeneMark.parse("#{good}\n#{bad}\n") }
      Log.capture("bio.genemark") do |logs|
        Bio::GeneMark.parse("#{good}\n#{bad}\n", lenient: true).rows.size.should eq(1)
        logs.check(:warn, /skipping the row/)
      end
    end
  end

  it "recovers from a bad frame only in lenient mode" do
    row = "c\tg\tCDS\t1\t9\t.\t+\t5\t#{attrs.call("a", "b")}\n"
    strict_error("GeneMark", 1, /Frame/) { Bio::GeneMark.parse(row) }
    Log.capture("bio.genemark") do |logs|
      Bio::GeneMark.parse(row, lenient: true).rows.first.frame.should be_nil
      logs.check(:warn, /reading it as/)
    end
  end

  it "skips a transcript with overlapping CDS rows, or mixed strands" do
    overlap = "c\tg\tCDS\t1\t50\t.\t+\t0\t#{attrs.call("a", "b")}\nc\tg\tCDS\t40\t90\t.\t+\t0\t#{attrs.call("a", "b")}\n"
    expect_raises(Bio::ParseError, /overlapping/) { Bio::GeneMark.parse(overlap) }
    Log.capture("bio.genemark") do |logs|
      Bio::GeneMark.parse(overlap, lenient: true).transcripts.should be_empty
      logs.check(:warn, /skipping the transcript/)
    end
    mixed = "c\tg\tCDS\t1\t9\t.\t+\t0\t#{attrs.call("a", "b")}\nc\tg\tCDS\t20\t30\t.\t-\t0\t#{attrs.call("a", "b")}\n"
    expect_raises(Bio::ParseError, /different strands/) { Bio::GeneMark.parse(mixed) }
  end

  it "keeps non-coding features out of transcripts" do
    other = "c\tg\tintron\t1\t9\t.\t.\t.\t#{attrs.call("a", "b")}\n"
    report = Bio::GeneMark.parse(other)
    report.rows.size.should eq(1)
    report.transcripts.should be_empty
  end
end
