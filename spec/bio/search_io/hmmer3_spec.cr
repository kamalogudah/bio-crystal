require "../../spec_helper"

# Original HMMER 3.4-layout reports of invented sequences (see
# LICENSES/provenance.md); no upstream fixture is imported.

private alias SIO = Bio::SearchIO

private def hmmer3(name : String) : String
  File.read(fixture_path("search_io", "hmmer3", name))
end

describe Bio::SearchIO::HMMER3 do
  describe ".parse_text (hmmsearch)" do
    result = SIO::HMMER3.parse_text(hmmer3("hmmsearch.out")).first

    it "reads the query, header, and statistics" do
      {result.format, result.id, result.accession, result.description, result.seq_len}.should eq(
        {SIO::Format::Hmmer3Text, "toy", "TOY001.1", "An invented toy domain", 80})
      {result.program, result.version, result.db}.should eq({"hmmsearch", "HMMER 3.4 (Aug 2023)", "toy.fa"})
      result.parameters["query HMM file"].should eq("toy.hmm")
      result.attributes["query_kind"].should eq("model")
      result.statistics.should eq({"query_models" => 1_i64, "query_models_nodes" => 80_i64, "z" => 3_i64, "dom_z" => 3_i64})
    end

    it "reads each hit's full-sequence scores and domain summary, skipping the inclusion rule" do
      result.hits.map(&.id).to_a.should eq(%w[seq1 seq2 seq3])
      hit = result["seq1"]
      {hit.description, hit.evalue, hit.bitscore}.should eq({"first toy sequence", 1.2e-10, 38.1})
      hit.attributes.should eq({"bias" => 0.4, "best_domain_evalue" => 1.5e-10, "best_domain_score" => 37.8,
                                "best_domain_bias" => 0.4, "exp" => 1.0, "n" => 1})
      result["seq2"].attributes["n"].should eq(2)
    end

    it "takes the model range as the query and the alignment range as the hit (hmmsearch)" do
      hsp = result["seq1"].hsps.first
      hsp.query_span.to_range.should eq(0...75)
      hsp.hit_span.not_nil!.to_range.should eq(4...79)
      {hsp.num, hsp.score, hsp.bitscore, hsp.evalue}.should eq({1, 37.8, 37.8, 1.5e-10})
      hsp.fragments.size.should eq(1)
    end

    it "keeps the rest of the domain row" do
      attributes = result["seq1"].hsps.first.attributes
      {attributes["c_evalue"], attributes["bias"], attributes["inclusion"], attributes["acc"]}.should eq({4.5e-14, 0.4, "!", 0.97})
      {attributes["env_from"], attributes["env_to"]}.should eq({4_i64, 80_i64})
      {attributes["hmm_bounds"], attributes["ali_bounds"], attributes["env_bounds"]}.should eq({"[.", "..", ".]"})
      result["seq2"].hsps[0].attributes["inclusion"].should eq("?")
    end

    it "joins the alignment blocks of a domain, with the match line in the sequence's columns" do
      fragment = result["seq1"].hsps.first.fragments.first
      query_seq, hit_seq, midline = fragment.query_seq.not_nil!, fragment.hit_seq.not_nil!, fragment.midline.not_nil!
      {query_seq.size, hit_seq.size, midline.size, fragment.align_len}.should eq({75, 75, 75, 75})
      query_seq[0, 12].should eq("ACDEFGHIKLMN")
      # A conservative substitution (+) at column 31, an unrelated one at column 61.
      {midline[30], hit_seq[30]}.should eq({'+', 'S'})
      {midline[60], hit_seq[60], query_seq[60]}.should eq({' ', 'T', 'A'})
      midline[61, 14].should eq("CDEFGHIKLMNPQR")
    end

    it "counts identities, positives, and gaps from the match line" do
      hsp = result["seq1"].hsps.first
      {hsp.identity_count, hsp.positive_count, hsp.gap_count, hsp.align_len}.should eq({73, 74, 0, 75})
      hsp.percent_identity.not_nil!.should be_close(100.0 * 73 / 75, 1e-9)
    end

    it "keeps the posterior-probability and annotation rows" do
      attributes = result["seq1"].hsps.first.attributes
      attributes["pp"].as(String).size.should eq(75)
      attributes["pp"].as(String)[0, 3].should eq("999")
      attributes["cs"].as(String).should start_with("EEEEEEEEEEHHHH")
      attributes["cs"].as(String).size.should eq(75)
      attributes.has_key?("rf").should be_false
    end

    it "reads several domains of one sequence, with gaps in both rows" do
      domains = result["seq2"].hsps
      domains.map(&.num).to_a.should eq([1, 2])
      domains[0].query_span.to_range.should eq(0...18)
      domains[1].query_span.to_range.should eq(39...53)
      domains[1].hit_span.not_nil!.to_range.should eq(39...55)
      # `.` marks the model's insert columns, `-` the sequence's deletions.
      {domains[0].hit_seq, domains[0].gap_count}.should eq({"ACDEF-HIKLMNPQRSTV", 1})
      {domains[1].query_seq, domains[1].hit_seq, domains[1].gap_count}.should eq({"KLMNPQRS..TVWYAC", "KLMNPQRSAGTVWYAC", 2})
      domains[1].align_len.should eq(16)
    end

    it "reads a domain without an alignment (hmmsearch --noali)" do
      hsp = result["seq3"].hsps.first
      {hsp.query_span.to_range, hsp.hit_span.not_nil!.to_range, hsp.evalue}.should eq({1...10, 6...15, 0.07})
      {hsp.query_seq, hsp.hit_seq, hsp.midline, hsp.identity_count, hsp.align_len}.should eq({nil, nil, nil, nil, nil})
      hsp.fragments.first.aligned?.should be_false
    end
  end

  describe ".parse_text (hmmscan)" do
    result = SIO::HMMER3.parse_text(hmmer3("hmmscan.out")).first

    it "takes the sequence as the query and the model as the hit" do
      {result.id, result.description, result.accession, result.seq_len, result.program}.should eq(
        {"seqA", "invented query sequence", nil, 100, "hmmscan"})
      result.db.should eq("toy.hmm")
      result.attributes["query_kind"].should eq("sequence")
      hit = result.hits.first
      {hit.id, hit.description, hit.evalue}.should eq({"toy", "An invented toy domain", 2.0e-6})
      hsp = hit.hsps.first
      hsp.query_span.to_range.should eq(10...30)
      hsp.hit_span.not_nil!.to_range.should eq(0...20)
      {hsp.query_seq, hsp.hit_seq}.should eq({"ACDEFGHIKLMNPQRSTVWY", "ACDEFGHIKLMNPQRSTVWY"})
      hsp.identity_count.should eq(20)
    end
  end

  describe "boundaries" do
    it "reads a report whose queries found nothing" do
      text = hmmer3("hmmsearch.out").sub(/Scores for complete.*?\n\n\nInternal/m, <<-TEXT.rstrip + "\n\nInternal")
        Scores for complete sequences (score includes all domains):
           --- full sequence ---   --- best 1 domain ---    -#dom-
            E-value  score  bias    E-value  score  bias    exp  N  Sequence Description
            ------- ------ -----    ------- ------ -----   ---- --  -------- -----------

          [No hits detected that satisfy reporting thresholds]


        Domain annotation for each sequence (and alignments):
        [No targets detected that satisfy reporting thresholds.]

        TEXT
      result = SIO::HMMER3.parse_text(text).first
      result.empty?.should be_true
      result.id.should eq("toy")
    end

    it "reads several queries, each ended by //" do
      text = hmmer3("hmmsearch.out")
      second = text[text.index("Query:").not_nil!..].sub("Query:       toy ", "Query:       toy2")
      results = SIO::HMMER3.parse_text(text.sub("[ok]\n", "") + second)
      results.map(&.id).should eq(%w[toy toy2])
      results.map(&.hits.size).should eq([3, 3])
    end

    it "yields results one at a time" do
      ids = [] of String?
      SIO::HMMER3.parse_text(IO::Memory.new(hmmer3("hmmsearch.out"))) { |result| ids << result.id }
      ids.should eq(["toy"])
    end

    it "does not need a header" do
      text = hmmer3("hmmsearch.out")
      result = SIO::HMMER3.parse_text(text[text.index("Query:").not_nil!..]).first
      {result.id, result.program, result.version}.should eq({"toy", "hmmsearch", nil})
    end

    it "rejects text that is not a HMMER 3 report" do
      expect_raises(Bio::ParseError, "no Query: line") { SIO::HMMER3.parse_text("hello\n") }
      expect_raises(Bio::ParseError, "Invalid Query line") { SIO::HMMER3.parse_text("Query: toy\n") }
      expect_raises(Bio::ParseError, "not valid UTF-8") { SIO::HMMER3.parse_text(String.new(Bytes[0xff, 0xfe])) }
    end

    it "rejects nhmmer and jackhmmer reports instead of reading part of them" do
      text = hmmer3("hmmsearch.out")
      expect_raises(Bio::ParseError, "nhmmer reports are not supported") do
        SIO::HMMER3.parse_text(text.sub("# hmmsearch ::", "# nhmmer ::"))
      end
      error = expect_raises(Bio::ParseError, "Iterative (jackhmmer)") do
        SIO::HMMER3.parse_text(text.sub("Scores for complete", "@@ Round:                  1\nScores for complete"))
      end
      error.entry_id.should eq("toy")
    end

    it "rejects a malformed hit row and a bad number, naming the query" do
      text = hmmer3("hmmsearch.out")
      expect_raises(Bio::ParseError, "Invalid hit row") do
        SIO::HMMER3.parse_text(text.sub("    1.2e-10   38.1   0.4    1.5e-10   37.8   0.4    1.0   1  seq1     first toy sequence", "    1.2e-10   38.1"))
      end
      error = expect_raises(Bio::ParseError, %(Invalid score "abc")) do
        SIO::HMMER3.parse_text(text.sub("1.2e-10   38.1", "1.2e-10    abc"))
      end
      error.entry_id.should eq("toy")
    end

    it "rejects an alignment of a domain the table does not list" do
      text = hmmer3("hmmsearch.out").sub("== domain 1  score: 37.8", "== domain 7  score: 37.8")
      expect_raises(Bio::ParseError, "Alignment of domain 7 without a table row") { SIO::HMMER3.parse_text(text) }
    end

    it "rejects an alignment missing its sequence row" do
      text = hmmer3("hmmsearch.out").sub(/\n  seq2       3 ACDEF-HIKLMNPQRSTV 19\n[^\n]*PP\n/, "\n")
      expect_raises(Bio::ParseError, "without its sequence row") { SIO::HMMER3.parse_text(text) }
    end
  end

  describe ".parse_tblout" do
    results = SIO::HMMER3.parse_tblout(hmmer3("hmmsearch.tbl"))

    it "reads the hits of each query, without alignments" do
      results.size.should eq(1)
      result = results.first
      {result.format, result.id, result.accession, result.program, result.version, result.db}.should eq(
        {SIO::Format::Hmmer3Tblout, "toy", "TOY001.1", "hmmsearch", "3.4 (Aug 2023)", "toy.fa"})
      result.hits.map(&.id).to_a.should eq(%w[seq1 seq2])
      hit = result.hits.first
      {hit.description, hit.accession, hit.evalue, hit.bitscore, hit.seq_len}.should eq({"first toy sequence", nil, 1.2e-10, 38.1, nil})
      hit.attributes.should eq({"bias" => 0.4, "best_domain_evalue" => 1.5e-10, "best_domain_score" => 37.8,
                                "best_domain_bias" => 0.4, "exp" => 1.0, "reg" => 1, "clu" => 0, "ov" => 0,
                                "env" => 1, "dom" => 1, "rep" => 1, "inc" => 1})
      hit.hsps.should be_empty
    end

    it "groups rows by query in order of appearance, and joins a description with spaces" do
      text = <<-TBL
        s1 - qb - 1e-5 10.0 0.0 1e-5 10.0 0.0 1.0 1 0 0 1 1 1 1 a long   description
        s2 - qa - 1e-6 11.0 0.0 1e-6 11.0 0.0 1.0 1 0 0 1 1 1 1 -
        s3 - qb - 1e-7 12.0 0.0 1e-7 12.0 0.0 1.0 1 0 0 1 1 1 1 plain
        TBL
      grouped = SIO::HMMER3.parse_tblout(text)
      grouped.map(&.id).should eq(%w[qb qa])
      grouped[0].hits.map(&.id).to_a.should eq(%w[s1 s3])
      grouped[0].hits[0].description.should eq("a long   description")
      grouped[1].hits[0].description.should eq("-")
    end

    it "is empty for a table without rows" do
      SIO::HMMER3.parse_tblout("# only comments\n#\n# [ok]\n").should be_empty
    end

    it "rejects rows with too few columns, such as nhmmer's, and bad numbers" do
      expect_raises(Bio::ParseError, "row has 13 columns, not 18 or more") do
        SIO::HMMER3.parse_tblout("t - q - 1 100 1 50 + 1e-5 20.0 0.1 desc\n" + "x " * 3)
      end
      expect_raises(Bio::ParseError, %(Invalid column 1 "oops")) do
        SIO::HMMER3.parse_tblout("s1 - q - oops 10.0 0.0 1e-5 10.0 0.0 1.0 1 0 0 1 1 1 1 d")
      end
    end

    it "rejects an unknown program" do
      expect_raises(ArgumentError, %(Unknown HMMER 3 program "nhmmer")) { SIO::HMMER3.parse_tblout(hmmer3("hmmsearch.tbl"), "nhmmer") }
    end
  end

  describe ".parse_domtblout" do
    it "reads one HSP per domain row, with sequence and query lengths" do
      result = SIO::HMMER3.parse_domtblout(hmmer3("hmmsearch.domtbl")).first
      {result.format, result.id, result.seq_len, result.program}.should eq({SIO::Format::Hmmer3Domtblout, "toy", 80, "hmmsearch"})
      result.hits.map { |hit| {hit.id, hit.seq_len, hit.hsps.size} }.to_a.should eq([{"seq1", 90, 1}, {"seq2", 60, 2}])
      hit = result["seq2"]
      {hit.evalue, hit.bitscore}.should eq({3.4e-4, 18.0})
      first, second = hit.hsps
      {first.num, first.evalue, first.score, first.attributes["c_evalue"], first.attributes["domain_count"]}.should eq(
        {1, 0.02, 9.0, 0.011, 2})
      first.query_span.to_range.should eq(0...18)
      first.hit_span.not_nil!.to_range.should eq(2...19)
      second.query_span.to_range.should eq(39...53)
      {second.attributes["env_from"], second.attributes["env_to"], second.attributes["acc"]}.should eq({39_i64, 56_i64, 0.95})
    end

    it "swaps the sides for hmmscan, from the closing comments or the argument" do
      scan = SIO::HMMER3.parse_domtblout(hmmer3("hmmscan.domtbl")).first
      {scan.id, scan.seq_len, scan.program}.should eq({"seqA", 100, "hmmscan"})
      hsp = scan["toy"].hsps.first
      {hsp.query_span.to_range, hsp.hit_span.not_nil!.to_range, scan["toy"].seq_len}.should eq({10...30, 0...20, 80})

      without_comment = hmmer3("hmmscan.domtbl").sub(/# Program:[^\n]*\n/, "")
      SIO::HMMER3.parse_domtblout(without_comment).first.hits.first.hsps.first.query_span.to_range.should eq(0...20)
      SIO::HMMER3.parse_domtblout(without_comment, "hmmscan").first.hits.first.hsps.first.query_span.to_range.should eq(10...30)
    end

    it "rejects invalid coordinates and short rows" do
      row = "seq1 - 90 toy TOY001.1 80 1e-10 38.1 0.4 1 1 4e-14 1e-10 37.8 0.4 0 75 5 79 4 80 0.97 d"
      expect_raises(Bio::ParseError, "Invalid domain coordinates") { SIO::HMMER3.parse_domtblout(row) }
      expect_raises(Bio::ParseError, "row has 5 columns, not 22 or more") { SIO::HMMER3.parse_domtblout("a b c d e") }
      expect_raises(Bio::ParseError, %(Invalid tlen "x")) { SIO::HMMER3.parse_domtblout(row.sub(" 90 ", " x ")) }
    end
  end
end
