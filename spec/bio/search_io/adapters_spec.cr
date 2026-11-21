require "../../spec_helper"
require "../../../src/bio-crystal/bio/search_io/xml"

# The v1 report types adapt to the unified model without losing a field their
# docs list. `check_blast` compares every field of every report in a fixture;
# the other adapters are checked on their fixtures field by field.

private alias SIO = Bio::SearchIO

private def blast_fixture_paths : Array(String)
  Dir.glob(File.join(FIXTURES_ROOT, "blast", "{*.txt,*.tsv,*.xml}")).sort! +
    Dir.glob(File.join(FIXTURES_ROOT, "blast", "bioruby", "*")).sort!
end

private def attribute(attributes : SIO::Attributes, key : String)
  attributes[key]?
end

private def check_hsp(hsp : Bio::Blast::Hsp, mapped : SIO::HSP) : Nil
  fragment = mapped.fragments.first
  mapped.fragments.size.should eq(1)
  {mapped.num, mapped.bitscore, mapped.evalue, mapped.pvalue}.should eq({hsp.num, hsp.bit_score, hsp.evalue, hsp.pvalue})
  mapped.score.should eq(hsp.score.try(&.to_f64))
  mapped.query_span.should eq(hsp.query_span)
  mapped.hit_span.should eq(hsp.hit_span)
  {fragment.query_span, fragment.hit_span}.should eq({hsp.query_span, hsp.hit_span})
  {mapped.query_frame, mapped.hit_frame}.should eq({hsp.query_frame, hsp.hit_frame})
  {mapped.identity_count, mapped.positive_count, mapped.gap_count, mapped.align_len}.should eq(
    {hsp.identity, hsp.positive, hsp.gaps, hsp.align_len})
  mapped.percent_identity.should eq(hsp.percent_identity)
  {mapped.query_seq, mapped.hit_seq, mapped.midline}.should eq({hsp.qseq, hsp.hseq, hsp.midline})
  attribute(mapped.attributes, "gap_opens").should eq(hsp.gap_opens)
  attribute(mapped.attributes, "mismatch_count").should eq(hsp.mismatch_count)
  attribute(mapped.attributes, "sum_n").should eq(hsp.sum_n)
  attribute(mapped.attributes, "density").should eq(hsp.density)
  attribute(mapped.attributes, "pattern_from").should eq(hsp.pattern_from)
  attribute(mapped.attributes, "pattern_to").should eq(hsp.pattern_to)
end

private def check_blast(report : Bio::Blast::Report, results : Array(SIO::QueryResult)) : Nil
  results.size.should eq(report.iterations.size)
  report.iterations.each_with_index do |iteration, index|
    result = results[index]
    result.format.to_s.should eq(report.format.to_s.sub("WUBlast", "WuBlast").sub(/\A(Text|Tabular|XML)\z/) { "Blast#{$1}" })
    {result.program, result.version, result.db}.should eq({report.program, report.version, report.db})
    result.id.should eq(iteration.query_id || report.query_id)
    result.description.should eq(iteration.query_def || report.query_def)
    result.seq_len.should eq(iteration.query_len || report.query_len)
    result.iteration.should eq(iteration.num)
    result.message.should eq(iteration.message)
    attribute(result.attributes, "reference").should eq(report.reference)
    attribute(result.attributes, "converged").should eq(iteration.converged? ? true : nil)

    parameters = report.parameters
    {"matrix" => parameters.matrix, "expect" => parameters.expect, "inclusion" => parameters.inclusion,
     "sc_match" => parameters.sc_match, "sc_mismatch" => parameters.sc_mismatch, "gap_open" => parameters.gap_open,
     "gap_extend" => parameters.gap_extend, "filter" => parameters.filter, "pattern" => parameters.pattern,
     "entrez_query" => parameters.entrez_query}.each do |key, value|
      attribute(result.parameters, key).should eq(value)
    end
    statistics = iteration.statistics
    {"db_num" => statistics.db_num, "db_len" => statistics.db_len, "hsp_len" => statistics.hsp_len,
     "eff_space" => statistics.eff_space, "kappa" => statistics.kappa, "lambda" => statistics.lambda,
     "entropy" => statistics.entropy, "ungapped_kappa" => statistics.ungapped_kappa,
     "ungapped_lambda" => statistics.ungapped_lambda, "ungapped_entropy" => statistics.ungapped_entropy}.each do |key, value|
      attribute(result.statistics, key).should eq(value)
    end
    result.parameters.size.should eq(report.parameters.empty? ? 0 : result.parameters.size)
    result.statistics.empty?.should eq(statistics.empty?)

    result.hits.size.should eq(iteration.hits.size)
    iteration.hits.each_with_index do |hit, hit_index|
      mapped = result.hits[hit_index]
      mapped.id.should eq(hit.hit_id || hit.accession || "")
      {mapped.description, mapped.accession, mapped.seq_len}.should eq({hit.definition, hit.accession, hit.len})
      {mapped.bitscore, mapped.evalue}.should eq({hit.bit_score, hit.evalue})
      attribute(mapped.attributes, "num").should eq(hit.num)
      mapped.hsps.size.should eq(hit.hsps.size)
      hit.hsps.each_with_index { |hsp, hsp_index| check_hsp(hsp, mapped.hsps[hsp_index]) }
    end
  end
end

describe Bio::SearchIO::BlastAdapter do
  it "adapts every BLAST fixture (text, tabular, XML, WU-BLAST, BioRuby's) without losing a field" do
    paths = blast_fixture_paths
    paths.size.should be >= 25
    paths.each do |path|
      # Bare column lists (no `# Fields:` comment) and the legacy layouts that have their own readers.
      next if path.ends_with?(".fields.tsv") || path.ends_with?(".bl2seq") || path.ends_with?(".rpsblast")
      reports = Bio::Blast.open(path, &.to_a)
      reports.each do |report|
        check_blast(report, SIO::BlastAdapter.adapt(report))
      end
    end
  end

  it "adapts bl2seq and RPS-BLAST reports too" do
    Bio::Blast::Bl2seq.open(fixture_path("blast", "bioruby", "cd8a_cd8b_blastp.bl2seq")).each do |report|
      check_blast(report, SIO::BlastAdapter.adapt(report))
    end
    Bio::Blast::RPSBlast.open(fixture_path("blast", "bioruby", "misc.rpsblast")).each do |report|
      check_blast(report, SIO::BlastAdapter.adapt(report))
    end
  end

  it "gives one QueryResult per PSI-BLAST round, numbered as the report numbers them" do
    report = Bio::Blast.open(fixture_path("blast", "psiblast.xml"), &.to_a).first
    results = SIO::BlastAdapter.adapt(report)
    results.size.should be > 1
    results.map(&.iteration).should eq(report.iterations.map(&.num).to_a)
    results.map(&.hits.size).should eq(report.iterations.map(&.hits.size).to_a)
    results.each { |result| result.id.should eq(report.query_id) }
  end

  it "keeps a text summary's hit scores when the hit has no alignment" do
    results = SIO.parse(File.read(fixture_path("blast", "blastp.txt")))
    summarized = results.flat_map(&.hits.to_a).select(&.hsps.empty?)
    summarized.each { |hit| hit.evalue.should_not be_nil }
  end

  it "reads each layout through SearchIO.parse with the same result as adapting by hand" do
    {"blastn.txt" => SIO::Format::BlastText, "blastn.tsv" => SIO::Format::BlastTabular,
     "blastn.commented.tsv" => SIO::Format::BlastTabular, "blastn.xml" => SIO::Format::BlastXML,
     "wublastp.txt" => SIO::Format::WuBlast}.each do |name, format|
      text = File.read(fixture_path("blast", name))
      results = SIO.parse(text)
      results.each(&.format.should(eq(format)))
      by_hand = Bio::Blast.reports(text).flat_map { |report| SIO::BlastAdapter.adapt(report) }
      results.size.should eq(by_hand.size)
      results.map(&.hits.map(&.id)).should eq(by_hand.map(&.hits.map(&.id)))
    end
  end
end

describe Bio::SearchIO::Hmmer2Adapter do
  {"hmmpfam.out" => false, "hmmsearch.out" => true}.each do |name, model_is_query|
    it "adapts #{name} without losing a field" do
      reports = Bio::HMMER.open(fixture_path("hmmer", "bioruby", name))
      results = SIO.parse(File.read(fixture_path("hmmer", "bioruby", name)))
      results.size.should eq(reports.size)
      reports.each_with_index do |report, index|
        result = results[index]
        result.format.should eq(SIO::Format::Hmmer2)
        {result.id, result.description, result.accession, result.program, result.version}.should eq(
          {report.query_name, report.description, report.accession, report.program, report.version})
        report.parameters.each { |key, value| result.parameters[key].should eq(value) }
        attribute(result.attributes, "program_name").should eq(report.program_name)
        attribute(result.attributes, "copyright").should eq(report.copyright)
        attribute(result.attributes, "license").should eq(report.license)
        attribute(result.attributes, "histogram").should eq(report.histogram)
        attribute(result.statistics, "total_seq_searched").should eq(report.total_seq_searched)
        report.statistical_detail.try &.each { |key, value| result.statistics["detail:#{key}"].should eq(value) }
        report.whole_seq_top_hits.try { |top| result.statistics["whole_seq_total_hits"].should eq(top.total_hits) }
        report.domain_top_hits.try { |top| result.statistics["domain_total_memory"].should eq(top.total_memory) }
        result.hits.size.should eq(report.hits.size)
        report.hits.each_with_index do |hit, hit_index|
          mapped = result.hits[hit_index]
          {mapped.id, mapped.description, mapped.bitscore, mapped.evalue}.should eq({hit.name, hit.description, hit.score, hit.evalue})
          attribute(mapped.attributes, "domain_count").should eq(hit.domain_count)
          mapped.hsps.size.should eq(hit.hsps.size)
          hit.hsps.each_with_index do |hsp, hsp_index|
            domain = mapped.hsps[hsp_index]
            {domain.num, domain.score, domain.bitscore, domain.evalue}.should eq({hsp.domain_index, hsp.score, hsp.score, hsp.evalue})
            attribute(domain.attributes, "domain_count").should eq(hsp.domain_count)
            {attribute(domain.attributes, "seq_ends"), attribute(domain.attributes, "hmm_ends")}.should eq({hsp.seq_ends, hsp.hmm_ends})
            attribute(domain.attributes, "csline").should eq(hsp.csline)
            attribute(domain.attributes, "rfline").should eq(hsp.rfline)
            if model_is_query
              {domain.query_span, domain.hit_span}.should eq({hsp.hmm_span, hsp.seq_span})
              {domain.query_seq, domain.hit_seq}.should eq({hsp.hmmseq, hsp.flatseq})
            else
              {domain.query_span, domain.hit_span}.should eq({hsp.seq_span, hsp.hmm_span})
              {domain.query_seq, domain.hit_seq}.should eq({hsp.flatseq, hsp.hmmseq})
            end
            domain.midline.should eq(hsp.midline)
          end
        end
      end
    end
  end
end

describe Bio::SearchIO::FastaAdapter do
  it "adapts fasta36 -m 10 reports without losing a field" do
    text = File.read(fixture_path("fasta_search", "fasta36-m10.txt"))
    reports = Bio::Fasta::Report.parse(text)
    results = SIO.parse(text)
    results.size.should eq(reports.size)
    reports.each_with_index do |report, index|
      result = results[index]
      result.format.should eq(SIO::Format::Fasta)
      {result.id, result.description, result.seq_len, result.program, result.version}.should eq(
        {report.query_id, report.query_def, report.query_len, report.program_name, report.version})
      report.parameters.each { |key, value| result.parameters[key].should eq(value) }
      {attribute(result.attributes, "preamble"), attribute(result.attributes, "list"),
       attribute(result.attributes, "log"), attribute(result.attributes, "query_type")}.should eq(
        {report.preamble, report.list, report.log, report.query_type})
      result.hits.size.should eq(report.hits.size)
      report.hits.each_with_index do |hit, hit_index|
        mapped = result.hits[hit_index]
        {mapped.id, mapped.description, mapped.seq_len, mapped.bitscore, mapped.evalue}.should eq(
          {hit.target_id, hit.target_def, hit.target_len, hit.bit_score, hit.evalue})
        attribute(mapped.attributes, "definition").should eq(hit.definition)
        hsp = mapped.hsps.first
        {hsp.query_span, hsp.hit_span}.should eq({hit.query.span, hit.target.span})
        {hsp.query_seq, hsp.hit_seq}.should eq({hit.query_seq, hit.target_seq})
        {hsp.score, hsp.bitscore, hsp.evalue, hsp.align_len}.should eq({hit.sw.try(&.to_f64), hit.bit_score, hit.evalue, hit.overlap})
        hsp.percent_identity.should eq(hit.identity.try { |fraction| fraction * 100.0 })
        hit.score.each { |key, value| hsp.attributes[key].should eq(value) }
        attribute(hsp.attributes, "al_cons").should eq(hit.consensus)
      end
    end
  end
end

describe Bio::SearchIO::BlatAdapter do
  {"mrna.psl", "mrna-nohead.psl", "protein.pslx"}.each do |name|
    it "adapts #{name}: rows are HSPs of blocks, grouped into hits by target" do
      text = File.read(fixture_path("blat", name))
      report = Bio::Blat::Report.new(text)
      results = SIO.parse(text)
      results.map(&.id).should eq(report.queries.keys)
      results.each do |result|
        rows = report.queries[result.id.not_nil!]
        result.format.should eq(SIO::Format::BlatPsl)
        result.seq_len.should eq(rows.first.query.size)
        result.hsps.size.should eq(rows.size)
        rows.each do |row|
          hit = result[row.target.name]
          hit.seq_len.should eq(row.target.size)
          hsp = hit.hsps.find { |candidate| candidate.fragments.size == row.block_count && candidate.score == row.score.to_f64 }.not_nil!
          hsp.fragments.map(&.query_span).to_a.should eq(row.blocks.map(&.query_span).to_a)
          hsp.fragments.map(&.hit_span).to_a.should eq(row.blocks.map(&.target_span).to_a)
          hsp.percent_identity.should eq(row.percent_identity)
          hsp.identity_count.should eq((row.matches + row.rep_matches).to_i32)
          {attribute(hsp.attributes, "matches"), attribute(hsp.attributes, "mismatches"),
           attribute(hsp.attributes, "rep_matches"), attribute(hsp.attributes, "n_count"),
           attribute(hsp.attributes, "strand")}.should eq({row.matches, row.mismatches, row.rep_matches, row.n_count, row.strand})
          hsp.fragments.map(&.query_seq).to_a.should eq(row.blocks.map(&.qseq).to_a)
        end
      end
    end
  end

  it "makes one hit of rows with the same query and target" do
    psl = <<-PSL
      60\t0\t0\t0\t0\t0\t0\t0\t+\tq\t200\t0\t60\tt\t900\t100\t160\t1\t60,\t0,\t100,
      40\t0\t0\t0\t0\t0\t0\t0\t+\tq\t200\t100\t140\tt\t900\t500\t540\t1\t40,\t100,\t500,
      30\t0\t0\t0\t0\t0\t0\t0\t+\tq\t200\t150\t180\tu\t900\t10\t40\t1\t30,\t150,\t10,

      PSL
    result = SIO.read(psl, SIO::Format::BlatPsl)
    result.hits.map { |hit| {hit.id, hit.hsps.size} }.to_a.should eq([{"t", 2}, {"u", 1}])
    result["t"].hsps.map(&.num).to_a.should eq([1, 2])
  end
end
