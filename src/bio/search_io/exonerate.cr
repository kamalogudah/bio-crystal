require "../errors"
require "../io/report_text"
require "./model"

module Bio::SearchIO
  # Exonerate output: the `vulgar:` and `cigar:` lines (as `--showvulgar`
  # and `--showcigar` print them), with the `C4 Alignment:` header lines
  # around them when present.
  #
  # ```
  # Bio::SearchIO::Exonerate.parse(File.read("exonerate.out")).each do |result|
  #   result.each { |hit| hit.hsps.each { |hsp| puts hsp.fragments.map(&.hit_span).inspect } }
  # end
  # ```
  #
  # An alignment is an `HSP` whose `Fragment`s are its ungapped runs of
  # match (`M`), codon (`C`), and split-codon (`S`) operations; gaps (`G`),
  # non-equivalenced regions (`N`), splice sites (`5`, `3`), introns (`I`),
  # and frameshifts (`F`) lie between fragments. Fragment spans are in
  # Exonerate's own units: residues for a protein side, bases for a
  # nucleotide side, zero-based and half-open as Exonerate writes them, with
  # `Strand::Reverse` where the strand is `-` or the range runs downwards. A
  # `cigar:` line gives the same, with `I` and `D` as gaps.
  #
  # The `score` is the raw score; Exonerate gives no E-value. The header
  # lines supply `description` (the rest of the `Query:` line), the model
  # (`attributes["model"]`), and, for an alignment without a `vulgar:` or
  # `cigar:` line, one fragment for the whole `Query range` and
  # `Target range` (`attributes["blocks"]` is `false`). The text alignment
  # display is not read: fragments have no sequences. Exonerate states no
  # query or target length, so `seq_len` is `nil`.
  #
  # One `QueryResult` is made for each run of alignments of the same query,
  # and one `Hit` for each target in it. Raises `Bio::ParseError` (format
  # `Exonerate`) for a `vulgar:` or `cigar:` line with a bad field, an
  # unknown operation, or operations that do not end at the stated end.
  module Exonerate
    private FORMAT = "Exonerate"

    # The vulgar operations that align residues of both sequences.
    private VULGAR_ALIGNED = {'M', 'C', 'S'}
    private VULGAR_OPS     = {'M', 'C', 'G', 'N', '5', '3', 'I', 'S', 'F'}

    def self.parse(input : String | IO, &block : QueryResult ->) : Nil
      Parser.new(ReportText.read(input, FORMAT)).each(&block)
    end

    def self.parse(input : String | IO) : Array(QueryResult)
      results = [] of QueryResult
      parse(input) { |result| results << result }
      results
    end

    # :nodoc:
    class Parser
      private record Record, header : Hash(String, String), tokens : Array(String), cigar : Bool, line : Int32

      def initialize(@text : ReportText)
      end

      def each(&block : QueryResult ->) : Nil
        records = [] of Record
        header : Hash(String, String)? = nil
        header_used = false
        last_key : Array(String)? = nil
        flush = ->(pending : Hash(String, String)?, used : Bool) do
          records << Record.new(pending, [] of String, false, @text.size - 1) if pending && !used && pending.has_key?("Query")
        end
        while line = @text.gets
          if line.starts_with?("C4 Alignment:")
            flush.call(header, header_used)
            header = {} of String => String
            header_used = false
          elsif header && !header_used && (m = line.match(/\A\s+(Query|Target|Model|Raw score|Query range|Target range):\s*(.*?)\s*\z/))
            header[m[1]] = m[2]
          elsif line.starts_with?("vulgar:") || line.starts_with?("cigar:")
            tokens = line.split
            cigar = tokens[0] == "cigar:"
            key = tokens[1, 8]
            next if cigar && last_key == key
            last_key = key
            records << Record.new(header || {} of String => String, tokens, cigar, @text.size - 1)
            header_used = true
          elsif line.starts_with?("-- completed exonerate")
            flush.call(header, header_used)
            header = nil
          end
        end
        flush.call(header, header_used)
        group(records, &block)
      end

      private def group(records : Array(Record), &block : QueryResult ->) : Nil
        current_id : String? = nil
        description : String? = nil
        model : String? = nil
        hits = {} of String => Array(HSP)
        hit_descriptions = {} of String => String?
        finish = -> do
          if id = current_id
            result_hits = hits.map { |target, hsps| Hit.new(id: target, description: hit_descriptions[target], hsps: hsps) }
            block.call QueryResult.new(format: Format::Exonerate, hits: result_hits, id: id, description: description,
              program: "exonerate", attributes: SearchIO.attrs({"model", model}))
          end
        end
        records.each do |record|
          id, target, hsp, query_description, target_description, record_model = build(record)
          if id != current_id
            finish.call
            current_id = id
            description = query_description
            model = record_model
            hits = {} of String => Array(HSP)
            hit_descriptions = {} of String => String?
          end
          (hits[target] ||= [] of HSP) << hsp
          hit_descriptions[target] ||= target_description
        end
        finish.call
      end

      private def error(message : String, record : Record) : ParseError
        @text.error(message, record.line, record.header["Query"]?.try(&.split.first?))
      end

      private def build(record : Record) : {String, String, HSP, String?, String?, String?}
        header = record.header
        if record.tokens.empty?
          return from_header(record)
        end
        tokens = record.tokens
        if tokens.size < 10
          raise error("#{tokens[0]} line has #{tokens.size} fields; expected at least 10", record)
        end
        number = ->(at : Int32, what : String) do
          tokens[at].to_i64? || raise error("Invalid #{what} #{tokens[at].inspect}", record)
        end
        query, target = tokens[1], tokens[5]
        q_start, q_end, t_start, t_end = number.call(2, "query start"), number.call(3, "query end"), number.call(6, "target start"), number.call(7, "target end")
        q_strand, t_strand = tokens[4], tokens[8]
        score = tokens[9]?.try(&.to_f64?) || raise error("Invalid score #{tokens[9]?.inspect}", record)
        # Fields are: tag, query id, start, end, strand, target id, start, end, strand, score.
        ops = tokens[10..]
        q_dir = q_start > q_end ? -1_i64 : 1_i64
        t_dir = t_start > t_end ? -1_i64 : 1_i64
        q_reverse = q_strand == "-" || q_dir < 0
        t_reverse = t_strand == "-" || t_dir < 0
        steps = operations(record, ops)
        q_pos, t_pos = q_start, t_start
        fragments = [] of Fragment
        open = nil.as({Int64, Int64, Int64, Int64}?)
        steps.each do |(aligned, q_len, t_len)|
          q_next, t_next = q_pos + q_dir * q_len, t_pos + t_dir * t_len
          if aligned
            q_lo, q_hi = {q_pos, q_next}.minmax
            t_lo, t_hi = {t_pos, t_next}.minmax
            open = if current = open
                     {Math.min(current[0], q_lo), Math.max(current[1], q_hi),
                      Math.min(current[2], t_lo), Math.max(current[3], t_hi)}
                   else
                     {q_lo, q_hi, t_lo, t_hi}
                   end
          elsif current = open
            fragments << fragment(current, q_reverse, t_reverse)
            open = nil
          end
          q_pos, t_pos = q_next, t_next
        end
        open.try { |current| fragments << fragment(current, q_reverse, t_reverse) }
        unless q_pos == q_end && t_pos == t_end
          raise error("Operations end at #{q_pos}/#{t_pos}, not at the stated #{q_end}/#{t_end}", record)
        end
        if fragments.empty?
          q_lo, q_hi = {q_start, q_end}.minmax
          t_lo, t_hi = {t_start, t_end}.minmax
          fragments << fragment({q_lo, q_hi, t_lo, t_hi}, q_reverse, t_reverse)
        end
        hsp = HSP.new(fragments: fragments, score: score,
          attributes: SearchIO.attrs({"query_strand", q_strand}, {"target_strand", t_strand},
            {record.cigar ? "cigar" : "vulgar", ops.join(' ')}))
        query_description = header["Query"]?.try(&.split(limit: 2)[1]?)
        target_description = header["Target"]?.try(&.split(limit: 2)[1]?)
        {query, target, hsp, query_description, target_description, header["Model"]?}
      end

      # The operations of a `vulgar:` (label, query length, target length)
      # or `cigar:` (label, length) line as `{aligned?, query length, target length}`.
      private def operations(record : Record, ops : Array(String)) : Array({Bool, Int64, Int64})
        steps = [] of {Bool, Int64, Int64}
        if record.cigar
          ops.each_slice(2) do |(label, text)|
            length = text.to_i64? || raise error("Invalid length #{text.inspect}", record)
            case label
            when "M" then steps << {true, length, length}
            when "I" then steps << {false, length, 0_i64}
            when "D" then steps << {false, 0_i64, length}
            else          raise error("Unknown cigar operation #{label.inspect}", record)
            end
          end
        else
          unless ops.size % 3 == 0
            raise error("vulgar operations are not a multiple of three fields", record)
          end
          ops.each_slice(3) do |(label, q_text, t_text)|
            op = label.size == 1 ? label[0] : raise error("Unknown vulgar operation #{label.inspect}", record)
            raise error("Unknown vulgar operation #{label.inspect}", record) unless VULGAR_OPS.includes?(op)
            q_len = q_text.to_i64? || raise error("Invalid query length #{q_text.inspect}", record)
            t_len = t_text.to_i64? || raise error("Invalid target length #{t_text.inspect}", record)
            steps << {VULGAR_ALIGNED.includes?(op), q_len, t_len}
          end
        end
        steps
      end

      private def fragment(box : {Int64, Int64, Int64, Int64}, q_reverse : Bool, t_reverse : Bool) : Fragment
        Fragment.new(query_span: Span.new(box[0], box[1], strand: q_reverse ? Strand::Reverse : Strand::Forward),
          hit_span: Span.new(box[2], box[3], strand: t_reverse ? Strand::Reverse : Strand::Forward))
      end

      # An alignment with a header and no `vulgar:` or `cigar:` line.
      private def from_header(record : Record) : {String, String, HSP, String?, String?, String?}
        header = record.header
        ranges = {"Query range", "Target range"}.map do |key|
          value = header[key]? || raise error("Alignment header without #{key}", record)
          m = value.match(/\A(\d+)\s*->\s*(\d+)\z/) || raise error("Invalid #{key} #{value.inspect}", record)
          {m[1].to_i64, m[2].to_i64}
        end
        spans = ranges.map do |(from, to)|
          Span.new(Math.min(from, to), Math.max(from, to), strand: from > to ? Strand::Reverse : Strand::Forward)
        end
        query = header["Query"].split(limit: 2)
        target = (header["Target"]? || raise error("Alignment header without Target", record)).split(limit: 2)
        fragment = Fragment.new(query_span: spans[0], hit_span: spans[1])
        score = header["Raw score"]?.try(&.to_f64?)
        hsp = HSP.new(fragments: [fragment], score: score, attributes: SearchIO.attrs({"blocks", false}))
        {query[0], target[0], hsp, query[1]?, target[1]?, header["Model"]?}
      end
    end
  end
end
