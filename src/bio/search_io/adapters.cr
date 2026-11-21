require "../blast/report"
require "../hmmer"
require "../fasta_search"
require "../blat"
require "./model"

module Bio::SearchIO
  # Adapters from the v1 report models (`Bio::Blast`, `Bio::HMMER`,
  # `Bio::Fasta`, `Bio::Blat`) to `QueryResult`. Each keeps every field its
  # report documents: the ones the unified model has as getters are mapped,
  # and the rest are in `attributes` under the v1 name.

  # BLAST reports of every layout (text, tabular, XML, WU-BLAST).
  module BlastAdapter
    # One `QueryResult` per iteration of *report*, so a PSI-BLAST report
    # gives one per round (`QueryResult#iteration`), and any other one.
    def self.adapt(report : Bio::Blast::Report) : Array(QueryResult)
      report.iterations.map { |iteration| adapt(report, iteration) }.to_a
    end

    def self.adapt(report : Bio::Blast::Report, iteration : Bio::Blast::Iteration) : QueryResult
      hits = iteration.hits.map { |hit| hit(hit) }
      QueryResult.new(format: format(report.format), hits: hits,
        id: iteration.query_id || report.query_id, description: iteration.query_def || report.query_def,
        seq_len: iteration.query_len || report.query_len, program: report.program, version: report.version,
        db: report.db, parameters: parameters(report.parameters), statistics: statistics(iteration.statistics),
        attributes: SearchIO.attrs({"reference", report.reference}, {"converged", iteration.converged? ? true : nil}),
        iteration: iteration.num, message: iteration.message)
    end

    def self.format(format : Bio::Blast::Format) : Format
      case format
      in .text?     then Format::BlastText
      in .tabular?  then Format::BlastTabular
      in .xml?      then Format::BlastXML
      in .wu_blast? then Format::WuBlast
      end
    end

    def self.hit(hit : Bio::Blast::Hit) : Hit
      Hit.new(id: hit.hit_id || hit.accession || "", description: hit.definition, accession: hit.accession,
        seq_len: hit.len, hsps: hit.hsps.map { |hsp| hsp(hsp) }, bitscore: hit.bit_score, evalue: hit.evalue,
        attributes: SearchIO.attrs({"num", hit.num}))
    end

    def self.hsp(hsp : Bio::Blast::Hsp) : HSP
      fragment = Fragment.new(query_span: hsp.query_span, hit_span: hsp.hit_span, query_frame: hsp.query_frame,
        hit_frame: hsp.hit_frame, query_seq: hsp.qseq, hit_seq: hsp.hseq, midline: hsp.midline,
        identity_count: hsp.identity, positive_count: hsp.positive, gap_count: hsp.gaps, align_len: hsp.align_len)
      HSP.new(fragments: [fragment], num: hsp.num, score: hsp.score.try(&.to_f64), bitscore: hsp.bit_score,
        evalue: hsp.evalue, pvalue: hsp.pvalue, identity_count: hsp.identity, positive_count: hsp.positive,
        gap_count: hsp.gaps, align_len: hsp.align_len, percent_identity: hsp.percent_identity,
        attributes: SearchIO.attrs({"gap_opens", hsp.gap_opens}, {"mismatch_count", hsp.mismatch_count},
          {"sum_n", hsp.sum_n}, {"density", hsp.density}, {"pattern_from", hsp.pattern_from},
          {"pattern_to", hsp.pattern_to}))
    end

    def self.parameters(parameters : Bio::Blast::Parameters) : Attributes
      SearchIO.attrs({"matrix", parameters.matrix}, {"expect", parameters.expect},
        {"inclusion", parameters.inclusion}, {"sc_match", parameters.sc_match},
        {"sc_mismatch", parameters.sc_mismatch}, {"gap_open", parameters.gap_open},
        {"gap_extend", parameters.gap_extend}, {"filter", parameters.filter},
        {"pattern", parameters.pattern}, {"entrez_query", parameters.entrez_query})
    end

    def self.statistics(statistics : Bio::Blast::Statistics) : Attributes
      SearchIO.attrs({"db_num", statistics.db_num}, {"db_len", statistics.db_len},
        {"hsp_len", statistics.hsp_len}, {"eff_space", statistics.eff_space}, {"kappa", statistics.kappa},
        {"lambda", statistics.lambda}, {"entropy", statistics.entropy},
        {"ungapped_kappa", statistics.ungapped_kappa}, {"ungapped_lambda", statistics.ungapped_lambda},
        {"ungapped_entropy", statistics.ungapped_entropy})
    end
  end

  # HMMER 2 reports (`hmmpfam` and `hmmsearch`).
  #
  # For `hmmsearch` the query is the model, so `query_span` is the model
  # range and `hit_span` the sequence range; for `hmmpfam` the query is the
  # sequence. `Bio::HMMER::Report#query_is_model?` says which.
  module Hmmer2Adapter
    def self.adapt(report : Bio::HMMER::Report) : QueryResult
      model_is_query = report.query_is_model?
      hits = report.hits.map { |hit| hit(hit, model_is_query) }
      statistics = SearchIO.attrs({"total_seq_searched", report.total_seq_searched})
      report.statistical_detail.try(&.each { |key, value| statistics["detail:#{key}"] = value })
      report.whole_seq_top_hits.try { |top| top(statistics, "whole_seq", top) }
      report.domain_top_hits.try { |top| top(statistics, "domain", top) }
      parameters = Attributes.new
      report.parameters.each { |key, value| parameters[key] = value }
      QueryResult.new(format: Format::Hmmer2, hits: hits, id: report.query_name, description: report.description,
        accession: report.accession, program: report.program, version: report.version,
        parameters: parameters, statistics: statistics,
        attributes: SearchIO.attrs({"program_name", report.program_name}, {"copyright", report.copyright},
          {"license", report.license}, {"histogram", report.histogram}))
    end

    private def self.top(statistics : Attributes, prefix : String, top : Bio::HMMER::TopHits) : Nil
      statistics["#{prefix}_total_hits"] = top.total_hits
      statistics["#{prefix}_satisfying_e_cutoff"] = top.satisfying_e_cutoff
      statistics["#{prefix}_total_memory"] = top.total_memory
    end

    def self.hit(hit : Bio::HMMER::Hit, model_is_query : Bool) : Hit
      Hit.new(id: hit.name, description: hit.description, hsps: hit.hsps.map { |hsp| hsp(hsp, model_is_query) },
        bitscore: hit.score, evalue: hit.evalue, attributes: SearchIO.attrs({"domain_count", hit.domain_count}))
    end

    def self.hsp(hsp : Bio::HMMER::Hsp, model_is_query : Bool) : HSP
      model_span, seq_span = hsp.hmm_span, hsp.seq_span
      model_seq, seq_seq = hsp.hmmseq, hsp.flatseq
      fragment = Fragment.new(query_span: model_is_query ? model_span : seq_span,
        hit_span: model_is_query ? seq_span : model_span,
        query_seq: model_is_query ? model_seq : seq_seq, hit_seq: model_is_query ? seq_seq : model_seq,
        midline: hsp.midline)
      HSP.new(fragments: [fragment], num: hsp.domain_index, score: hsp.score, bitscore: hsp.score,
        evalue: hsp.evalue,
        attributes: SearchIO.attrs({"domain_count", hsp.domain_count}, {"seq_ends", hsp.seq_ends},
          {"hmm_ends", hsp.hmm_ends}, {"csline", hsp.csline}, {"rfline", hsp.rfline}))
    end
  end

  # FASTA package `-m 10` reports: one HSP, with one fragment, per hit.
  module FastaAdapter
    def self.adapt(report : Bio::Fasta::Report) : QueryResult
      parameters = Attributes.new
      report.parameters.each { |key, value| parameters[key] = value }
      QueryResult.new(format: Format::Fasta, hits: report.hits.map { |hit| hit(hit) }, id: report.query_id,
        description: report.query_def, seq_len: report.query_len, program: report.program_name,
        version: report.version, parameters: parameters,
        attributes: SearchIO.attrs({"preamble", report.preamble}, {"list", report.list}, {"log", report.log},
          {"query_type", report.query_type}))
    end

    def self.hit(hit : Bio::Fasta::Report::Hit) : Hit
      Hit.new(id: hit.target_id, description: hit.target_def, seq_len: hit.target_len,
        hsps: [hsp(hit)], bitscore: hit.bit_score, evalue: hit.evalue,
        attributes: SearchIO.attrs({"definition", hit.definition}))
    end

    def self.hsp(hit : Bio::Fasta::Report::Hit) : HSP
      direction = hit.direction
      # FASTA writes the frame or strand as `f`, `r`, or a number.
      frame = direction.try { |value| value == "r" ? -1 : (value == "f" ? 1 : value.to_i?) }
      fragment = Fragment.new(query_span: hit.query.span, hit_span: hit.target.span,
        hit_frame: frame, query_seq: hit.query_seq, hit_seq: hit.target_seq,
        align_len: hit.overlap)
      attributes = Attributes.new
      hit.score.each { |key, value| attributes[key] = value }
      hit.consensus.try { |consensus| attributes["al_cons"] = consensus }
      sw = hit.sw
      HSP.new(fragments: [fragment], score: sw.try(&.to_f64), bitscore: hit.bit_score, evalue: hit.evalue,
        align_len: hit.overlap, percent_identity: hit.identity.try { |fraction| fraction * 100.0 },
        attributes: attributes)
    end
  end

  # PSL (`Bio::Blat`): a row is an HSP whose fragments are its blocks, and
  # rows with the same query and target make one hit.
  #
  # Spans are the nucleotide spans of `Bio::Blat::Block`. `score` is UCSC's
  # `pslScore`, `percent_identity` BLAT's, and `matches`, `mismatches`,
  # `rep_matches`, and `n_count` are in the HSP's attributes.
  module BlatAdapter
    # One `QueryResult` per query name, in order of first appearance.
    def self.adapt(report : Bio::Blat::Report) : Array(QueryResult)
      report.queries.map do |name, rows|
        by_target = {} of String => Array(Bio::Blat::Hit)
        rows.each { |row| (by_target[row.target.name] ||= [] of Bio::Blat::Hit) << row }
        hits = by_target.map do |target, target_rows|
          Hit.new(id: target, seq_len: target_rows.first.target.size,
            hsps: target_rows.map_with_index(1) { |row, index| hsp(row, index) })
        end
        QueryResult.new(format: Format::BlatPsl, hits: hits, id: name, seq_len: rows.first.query.size,
          program: "blat", attributes: SearchIO.attrs({"psl_version", report.psl_version}))
      end
    end

    def self.hsp(row : Bio::Blat::Hit, num : Int32) : HSP
      fragments = row.blocks.map do |block|
        Fragment.new(query_span: block.query_span, hit_span: block.target_span, query_seq: block.qseq,
          hit_seq: block.tseq, align_len: block.size.to_i32)
      end
      HSP.new(fragments: fragments, num: num, score: row.score.to_f64, percent_identity: row.percent_identity,
        identity_count: row.matches.to_i32 + row.rep_matches.to_i32,
        attributes: SearchIO.attrs({"matches", row.matches}, {"mismatches", row.mismatches},
          {"rep_matches", row.rep_matches}, {"n_count", row.n_count}, {"strand", row.strand},
          {"query_gap_count", row.query.gap_count}, {"query_gap_bases", row.query.gap_bases},
          {"target_gap_count", row.target.gap_count}, {"target_gap_bases", row.target.gap_bases}))
    end
  end
end
