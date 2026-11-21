require "../errors"
require "../io/report_text"
require "./model"

module Bio::SearchIO
  # HH-suite result files (`.hhr`, from `hhsearch`, `hhblits`, and
  # `hhalign`).
  #
  # ```
  # result = Bio::SearchIO::HHsuite.parse(File.read("query.hhr")).first
  # hit = result.hits.first
  # {hit.id, hit.evalue, hit.best_hsp.try(&.attributes["probability"])}
  # ```
  #
  # A file is one `QueryResult`: `id` and `description` come from `Query`,
  # `seq_len` from `Match_columns`, `program` from the first word of
  # `Command` (its directory dropped), and `No_of_seqs`, `Neff`,
  # `Searched_HMMs`, and `Date` are in `attributes`. Each hit has one `HSP`
  # with one `Fragment`:
  #
  # * `query_span` and `hit_span` cover the aligned columns, from the first
  #   to the last row of the alignment (one-based in the file, zero-based
  #   here), and the aligned rows, with the match line between them, are
  #   `query_seq`, `hit_seq`, and `midline`;
  # * `evalue` and `pvalue` and `score` (HH-suite's score, not in bits) are
  #   the table's, `identity_count` is derived from `Identities` and
  #   `Aligned_cols`, and `percent_identity` is `Identities`;
  # * `attributes` has `"probability"` (`Probab`, percent), `"ss"` (the
  #   secondary-structure score), `"similarity"`, `"sum_probs"`, and
  #   `"template_neff"`.
  #
  # The `Hit` has the hit's name line as `description` (its first word is
  # `id`) and the template length as `seq_len`. Raises `Bio::ParseError`
  # (format `HH-suite HHR`) for a file without a `Query` line, a hit block
  # without its alignment, or a value that does not parse.
  module HHsuite
    private FORMAT = "HH-suite HHR"

    def self.parse(input : String | IO) : Array(QueryResult)
      [Parser.new(ReportText.read(input, FORMAT)).result]
    end

    # :nodoc:
    class Parser
      private TABLE_ROW = /\A\s*(\d+)\s+(.+?)\s+(\d+\.\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\d+)\s+(\d+)-(\d+)\s+(\d+)-(\d+)\s+\((\d+)\)\s*\z/
      private SEQ_ROW   = /\A([QT]) (\S+)\s+(\d+)\s+(\S+)\s+(\d+)\s+\((\d+)\)\s*\z/

      private record Summary, pvalue : Float64, ss : Float64

      def initialize(@text : ReportText)
      end

      def result : QueryResult
        header = {} of String => String
        summaries = {} of Int32 => Summary
        while line = @text.peek
          break if line.starts_with?("No ")
          @text.gets
          if m = line.match(/\A(Query|Match_columns|No_of_seqs|Neff|Searched_HMMs|Date|Command)\s+(.*?)\s*\z/)
            header[m[1]] = m[2]
          elsif m = line.match(TABLE_ROW)
            summaries[m[1].to_i] = Summary.new(float(m[5], "P-value"), float(m[7], "SS"))
          end
        end
        query = header["Query"]? || raise ParseError.new("No Query line", format: FORMAT)
        hits = [] of Hit
        while line = @text.gets
          next unless line.matches?(/\ANo \d+\s*\z/)
          hits << read_hit(line.split[1].to_i, summaries)
        end
        id, description = query.split(limit: 2)[0], query.split(limit: 2)[1]?
        command = header["Command"]?
        attributes = SearchIO.attrs({"no_of_seqs", header["No_of_seqs"]?}, {"neff", header["Neff"]?},
          {"searched_hmms", header["Searched_HMMs"]?}, {"date", header["Date"]?}, {"command", command})
        QueryResult.new(format: Format::Hhr, hits: hits, id: id, description: description,
          seq_len: header["Match_columns"]?.try(&.to_i64?), program: command.try { |line| File.basename(line.split.first? || "") }.presence,
          attributes: attributes)
      end

      private def float(text : String, what : String) : Float64
        ReportText.float?(text) || raise @text.error("Invalid #{what} #{text.inspect}")
      end

      private def read_hit(number : Int32, summaries : Hash(Int32, Summary)) : Hit
        name_line = @text.gets || raise @text.error("Hit #{number} without its name line")
        raise @text.error("Hit #{number} without its name line") unless name_line.starts_with?('>')
        name = name_line[1..].strip
        stats_line = @text.gets || raise @text.error("Hit #{number} without its statistics line")
        stats = {} of String => String
        stats_line.scan(/([\w-]+)=(\S+)/) { |pair| stats[pair[1]] = pair[2] }
        probability = float(stats["Probab"]? || raise(@text.error("Hit #{number} without Probab")), "Probab")
        evalue = float(stats["E-value"]? || raise(@text.error("Hit #{number} without E-value")), "E-value")
        score = float(stats["Score"]? || raise(@text.error("Hit #{number} without Score")), "Score")
        query_rows = [] of {Int64, String, Int64}
        hit_rows = [] of {Int64, String, Int64}
        midline = String::Builder.new
        template_len : Int64? = nil
        query_offset = 0
        query_width = 0
        while (line = @text.peek) && !line.matches?(/\ANo \d+\s*\z/)
          @text.gets
          if m = line.match(SEQ_ROW)
            row = {m[3].to_i64, m[4], m[5].to_i64}
            if m[1] == "Q"
              next if m[2] == "Consensus"
              query_rows << row
              query_offset = m.begin(4) || 0
              query_width = m[4].size
              # The match line follows the query rows, in the same columns.
              midline << ""
              @pending_midline = true
            else
              next if m[2] == "Consensus"
              hit_rows << row
              template_len = m[6].to_i64
            end
          elsif @pending_midline && !line.starts_with?("Q ") && !line.starts_with?("T ") && !line.starts_with?("Confidence") && !line.blank?
            midline << line[query_offset, query_width]?.to_s.ljust(query_width)
            @pending_midline = false
          end
        end
        raise @text.error("Hit #{number} without alignment rows") if query_rows.empty? || hit_rows.empty?
        q_from, q_to = query_rows.first[0], query_rows.last[2]
        t_from, t_to = hit_rows.first[0], hit_rows.last[2]
        query_seq = query_rows.map { |entry| entry[1] }.join
        hit_seq = hit_rows.map { |entry| entry[1] }.join
        mid = midline.to_s
        gaps = 0
        query_seq.each_char_with_index { |char, column| gaps += 1 if char == '-' || hit_seq[column]? == '-' }
        columns = stats["Aligned_cols"]?.try(&.to_i?)
        identities = stats["Identities"]?.try { |text| float(text.rchop('%'), "Identities") }
        summary = summaries[number]?
        fragment = Fragment.new(query_span: Span.from_one_based(q_from, q_to), hit_span: Span.from_one_based(t_from, t_to),
          query_seq: query_seq, hit_seq: hit_seq, midline: mid, gap_count: gaps, align_len: query_seq.size)
        hsp = HSP.new(fragments: [fragment], score: score, evalue: evalue, pvalue: summary.try(&.pvalue),
          gap_count: gaps, align_len: columns || query_seq.size, percent_identity: identities,
          identity_count: identities && columns ? (identities * columns / 100.0).round.to_i : nil,
          attributes: SearchIO.attrs({"probability", probability}, {"ss", summary.try(&.ss)},
            {"similarity", stats["Similarity"]?.try { |text| float(text, "Similarity") }},
            {"sum_probs", stats["Sum_probs"]?.try { |text| float(text, "Sum_probs") }},
            {"template_neff", stats["Template_Neff"]?.try { |text| float(text, "Template_Neff") }}))
        id, description = name.split(limit: 2)[0], name
        Hit.new(id: id, description: description, seq_len: template_len, hsps: [hsp],
          attributes: SearchIO.attrs({"num", number}))
      end

      @pending_midline = false
    end
  end
end
