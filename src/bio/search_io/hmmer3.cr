require "../errors"
require "../io/report_text"
require "./model"

module Bio::SearchIO
  # HMMER 3 reports: the text output of `hmmsearch`, `hmmscan`, and
  # `phmmer`, and the `--tblout` and `--domtblout` tables of the same
  # programs.
  #
  # ```
  # Bio::SearchIO::HMMER3.parse_text(File.read("hmmsearch.out")) do |result|
  #   result.each do |hit|
  #     hit.hsps.each { |hsp| puts "#{hit.id}\t#{hsp.hit_span.try(&.to_range)}\t#{hsp.evalue}" }
  #   end
  # end
  # ```
  #
  # ## Query and hit
  #
  # The query is what the program was given to search with: the profile for
  # `hmmsearch`, the sequence for `hmmscan` and `phmmer`. In every layout a
  # domain has an *alignment* range on the sequence side and a *model* range
  # (`hmm from`, `hmm to`) on the model side; for `hmmsearch` and `phmmer`
  # the query is the model side, for `hmmscan` it is the sequence. So for
  # `hmmsearch` `HSP#query_span` is `hmm from`..`hmm to` and `HSP#hit_span`
  # is `ali from`..`ali to`; for `hmmscan` it is the other way round. A
  # `phmmer` query is a sequence and its "model" range is the query's.
  #
  # ## Fields
  #
  # A text-report domain is an `HSP` with one `Fragment`:
  #
  # * `bitscore`/`score` is the domain score, `evalue` the independent
  #   E-value (`i-Evalue`), `attributes["c_evalue"]` the conditional one;
  # * `attributes["bias"]`, `"acc"` (posterior probability accuracy),
  #   `"inclusion"` (`!` or `?`), `"env_from"`, `"env_to"`, `"hmm_bounds"`,
  #   `"ali_bounds"`, `"env_bounds"` keep the rest of the row;
  # * the fragment has the two aligned rows (gaps `-` and `.` as written),
  #   the match line, and, derived from the match line (a letter is an
  #   identity, `+` a positive), `identity_count`, `positive_count`, and
  #   `gap_count`; `attributes["pp"]`, `"cs"`, and `"rf"` hold the posterior
  #   probability, consensus structure, and reference rows when printed.
  #
  # A `Hit` has the full-sequence `evalue`, `bitscore`, and in `attributes`
  # `"bias"`, `"best_domain_evalue"`, `"best_domain_score"`,
  # `"best_domain_bias"`, `"exp"` (expected number of domains), and `"n"`
  # (domains). Tables give hits without alignments; domain tables give one
  # `HSP` per row with the hmm and alignment ranges but no sequences.
  #
  # Raises `Bio::ParseError` (format `HMMER 3 text`, `HMMER 3 tblout`, or
  # `HMMER 3 domtblout`) for malformed rows, and for `nhmmer` and `jackhmmer`
  # text and other layouts it does not read, rather than reading part of them.
  module HMMER3
    # The programs whose reports have the layout read here.
    PROGRAMS = %w[hmmsearch hmmscan phmmer]

    # Parses the text reports in *input*, one `QueryResult` per `Query:` block.
    def self.parse_text(input : String | IO, & : QueryResult ->) : Nil
      TextParser.new(input).each { |result| yield result }
    end

    def self.parse_text(input : String | IO) : Array(QueryResult)
      results = [] of QueryResult
      parse_text(input) { |result| results << result }
      results
    end

    # Parses a `--tblout` table. *program* is `"hmmsearch"` (the default
    # unless the table's closing comments name another), `"hmmscan"`, or
    # `"phmmer"`; it only decides which side of a hit is the query.
    def self.parse_tblout(input : String | IO, program : String? = nil) : Array(QueryResult)
      TableParser.new(input, domains: false, program: program).results
    end

    # Parses a `--domtblout` table, with one `HSP` per row. See `.parse_tblout`.
    def self.parse_domtblout(input : String | IO, program : String? = nil) : Array(QueryResult)
      TableParser.new(input, domains: true, program: program).results
    end

    # :nodoc:
    def self.float(text : String, what : String, error : Proc(String, ParseError)) : Float64
      ReportText.float?(text) || raise error.call("Invalid #{what} #{text.inspect}")
    end

    # :nodoc:
    #
    # Counts identities, positives, and gap columns of an alignment.
    def self.counts(model : String, target : String, midline : String) : {Int32, Int32, Int32}
      identity = midline.count(&.letter?)
      positive = identity + midline.count('+')
      gaps = 0
      model.each_char_with_index do |char, index|
        other = target[index]?
        gaps += 1 if char.in?('-', '.') || other.in?('-', '.')
      end
      {identity, positive, gaps}
    end

    # :nodoc:
    class TextParser
      private FORMAT     = "HMMER 3 text"
      private QUERY      = /\AQuery:\s+(\S+)\s+\[([ML])=(\d+)\]/
      private SEQ_ROW    = /\A\s+(\S+)\s+(\d+|-)\s+(\S+)\s+(\d+|-)\s*\z/
      private HIT_ROW    = /\A\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\d+)\s+(\S+)(?:\s+(.*?))?\s*\z/
      private DOMAIN_ROW = /\A\s+(\d+)\s+([!?])\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\d+)\s+(\d+)\s+(\S\S)\s+(\d+)\s+(\d+)\s+(\S\S)\s+(\d+)\s+(\d+)\s+(\S\S)\s+(\S+)\s*\z/

      @program : String? = nil
      @version : String? = nil
      @header = {} of String => String
      @index = 0
      @base = 0

      def initialize(input : String | IO)
        @lines = ReportText.read(input, FORMAT)
      end

      def each(& : QueryResult ->) : Nil
        read_header
        while line = @lines.gets
          next unless line.starts_with?("Query:")
          block = [line]
          while more = @lines.gets
            break if more == "//"
            block << more
          end
          yield read_query(block)
        end
      end

      private def read_header : Nil
        while (line = @lines.peek) && !line.starts_with?("Query:")
          @lines.gets
          if match = line.match(/\A# (\w+) :: /)
            @program = match[1]
          elsif match = line.match(/\A# (HMMER \S+[^;]*)/)
            @version = match[1].strip
          elsif match = line.match(/\A# ([^:]+?):\s+(.*?)\s*\z/)
            @header[match[1]] = match[2]
          end
        end
        unless @lines.peek || @program
          raise ParseError.new("Not a HMMER 3 text report: no Query: line", format: FORMAT)
        end
        if (program = @program) && !PROGRAMS.includes?(program)
          raise ParseError.new("#{program} reports are not supported (read: #{PROGRAMS.join(", ")})", format: FORMAT)
        end
      end

      private def read_query(block : Array(String)) : QueryResult
        match = block[0].match(QUERY) || raise ParseError.new("Invalid Query line #{block[0].inspect}", format: FORMAT)
        if block.any?(&.starts_with?("@@ Round:"))
          raise ParseError.new("Iterative (jackhmmer) reports are not supported", format: FORMAT, entry_id: match[1])
        end
        name, kind, length = match[1], match[2], match[3].to_i64
        accession = description = nil
        position = 1
        while position < block.size
          line = block[position]
          if value = line.match(/\AAccession:\s+(\S+)/)
            accession = value[1]
          elsif value = line.match(/\ADescription:\s+(.*?)\s*\z/)
            description = value[1]
          elsif line.starts_with?("Scores for complete") || line.starts_with?("Domain annotation") ||
                line.starts_with?("Internal pipeline")
            break
          end
          position += 1
        end
        by_model = block.any?(&.starts_with?("Domain annotation for each model"))
        program = @program || (by_model ? "hmmscan" : "hmmsearch")
        program = "hmmscan" if by_model && program == "hmmsearch"
        query_is_model = !by_model

        rows = read_rows(block, name)
        domains = read_domains(block, name, by_model, query_is_model)
        hits = rows.map do |row|
          domain_hsps = domains[row[:id]]? || [] of HSP
          Hit.new(id: row[:id], description: row[:description], hsps: domain_hsps, bitscore: row[:score],
            evalue: row[:evalue],
            attributes: SearchIO.attrs({"bias", row[:bias]}, {"best_domain_evalue", row[:best_evalue]},
              {"best_domain_score", row[:best_score]}, {"best_domain_bias", row[:best_bias]},
              {"exp", row[:exp]}, {"n", row[:n]}))
        end
        parameters = Attributes.new
        @header.each { |key, text| parameters[key] = text }
        QueryResult.new(format: Format::Hmmer3Text, hits: hits, id: name, description: description,
          accession: accession, seq_len: length, program: program, version: @version,
          db: @header["target sequence database"]? || @header["target HMM database"]?,
          parameters: parameters, statistics: read_statistics(block),
          attributes: SearchIO.attrs({"query_kind", kind == "M" ? "model" : "sequence"}))
      end

      private alias Row = NamedTuple(id: String, description: String?, evalue: Float64, score: Float64,
        bias: Float64, best_evalue: Float64, best_score: Float64, best_bias: Float64, exp: Float64, n: Int32)

      private def read_rows(block : Array(String), query : String) : Array(Row)
        rows = [] of Row
        start = block.index(&.starts_with?("Scores for complete")) || return rows
        position = start + 1
        # Skip the three header lines.
        while position < block.size && !block[position].matches?(/\A\s*-+\s+-+/)
          position += 1
        end
        position += 1
        while position < block.size && !block[position].blank?
          line = block[position]
          position += 1
          next if line.includes?("inclusion threshold") || line.includes?("[No hits detected")
          match = line.match(HIT_ROW) || raise ParseError.new("Invalid hit row #{line.inspect}", format: FORMAT, entry_id: query)
          rows << {id: match[9], description: match[10]?.presence,
                   evalue: number(match[1], "E-value", query), score: number(match[2], "score", query),
                   bias: number(match[3], "bias", query), best_evalue: number(match[4], "best domain E-value", query),
                   best_score: number(match[5], "best domain score", query),
                   best_bias: number(match[6], "best domain bias", query), exp: number(match[7], "exp", query),
                   n: match[8].to_i}
        end
        rows
      end

      private def number(text : String, what : String, query : String) : Float64
        ReportText.float?(text) || raise ParseError.new("Invalid #{what} #{text.inspect}", format: FORMAT, entry_id: query)
      end

      # One row of the domain table and, once read, its alignment.
      private class Domain
        property model_seq = ""
        property match_line = ""
        property target_seq = ""
        property pp = ""
        property cs = ""
        property rf = ""

        getter match : Regex::MatchData

        def initialize(@match : Regex::MatchData)
        end

        def aligned? : Bool
          !@model_seq.empty?
        end
      end

      private def read_domains(block : Array(String), query : String, by_model : Bool,
                               query_is_model : Bool) : Hash(String, Array(HSP))
        result = {} of String => Array(HSP)
        position = block.index(&.starts_with?("Domain annotation")) || return result
        position += 1
        while position < block.size
          line = block[position]
          break if line.starts_with?("Internal pipeline")
          unless line.starts_with?(">> ")
            position += 1
            next
          end
          id = line[3..].strip.split(limit: 2).first? || ""
          position += 1
          domains = {} of Int32 => Domain
          while position < block.size && !block[position].starts_with?(">> ") &&
                !block[position].starts_with?("Internal pipeline")
            row = block[position]
            if match = row.match(DOMAIN_ROW)
              domains[match[1].to_i] = Domain.new(match)
              position += 1
            elsif number = row.match(/\A\s+== domain (\d+)\s/).try(&.[1].to_i)
              domain = domains[number]? ||
                       raise ParseError.new("Alignment of domain #{number} without a table row", format: FORMAT, entry_id: query)
              position = read_alignment(block, position + 1, domain, number, query)
            else
              position += 1
            end
          end
          result[id] = domains.map { |index, entry| build_hsp(index, entry, query, query_is_model) }
        end
        result
      end

      # Reads the alignment blocks that follow a `== domain N` line into
      # *domain*, and returns the position after them.
      private def read_alignment(block : Array(String), position : Int32, domain : Domain, number : Int32,
                                 query : String) : Int32
        model = String::Builder.new
        target = String::Builder.new
        middle = String::Builder.new
        pp = String::Builder.new
        cs = String::Builder.new
        rf = String::Builder.new
        pending_cs = pending_rf = nil
        while position < block.size
          line = block[position]
          break if line.starts_with?(">> ") || line.starts_with?("Internal pipeline") || line.matches?(/\A\s+== domain /)
          if line.ends_with?(" PP")
            # The probability row follows its sequence row, in the same columns.
            pp << line[0, line.size - 3][@offset, @width]?.to_s.ljust(@width)
            position += 1
          elsif line.ends_with?(" CS") || line.ends_with?(" RF")
            # Annotation rows come before the model row whose columns they use.
            pending_cs = line[0, line.size - 3] if line.ends_with?(" CS")
            pending_rf = line[0, line.size - 3] if line.ends_with?(" RF")
            position += 1
          elsif m = line.match(SEQ_ROW)
            @offset = m.begin(3) || 0
            @width = m[3].size
            model << m[3]
            middle << (block[position + 1]? || "")[@offset, @width]?.to_s.ljust(@width)
            cs << pending_cs[@offset, @width]?.to_s.ljust(@width) if pending_cs
            rf << pending_rf[@offset, @width]?.to_s.ljust(@width) if pending_rf
            pending_cs = pending_rf = nil
            tline = block[position + 2]?.try(&.match(SEQ_ROW)) ||
                    raise ParseError.new("Alignment of domain #{number} without its sequence row", format: FORMAT, entry_id: query)
            target << tline[3]
            position += 3
          else
            position += 1
          end
        end
        domain.model_seq = model.to_s
        domain.match_line = middle.to_s
        domain.target_seq = target.to_s
        domain.pp = pp.to_s
        domain.cs = cs.to_s
        domain.rf = rf.to_s
        position
      end

      @offset = 0
      @width = 0

      private def build_hsp(index : Int32, domain : Domain, query : String, query_is_model : Bool) : HSP
        m = domain.match
        score = number(m[3], "score", query)
        model_span = Span.from_one_based(m[7].to_i64, m[8].to_i64)
        seq_span = Span.from_one_based(m[10].to_i64, m[11].to_i64)
        identity = positive = gaps = columns = nil
        if domain.aligned?
          identity, positive, gaps = HMMER3.counts(domain.model_seq, domain.target_seq, domain.match_line)
          columns = domain.model_seq.size
        end
        aligned = domain.aligned?
        query_seq, hit_seq = query_is_model ? {domain.model_seq, domain.target_seq} : {domain.target_seq, domain.model_seq}
        fragment = Fragment.new(query_span: query_is_model ? model_span : seq_span,
          hit_span: query_is_model ? seq_span : model_span,
          query_seq: aligned ? query_seq : nil, hit_seq: aligned ? hit_seq : nil,
          midline: aligned ? domain.match_line : nil, identity_count: identity, positive_count: positive,
          gap_count: gaps, align_len: columns)
        HSP.new(fragments: [fragment], num: index, score: score, bitscore: score,
          evalue: number(m[6], "i-Evalue", query), identity_count: identity, positive_count: positive,
          gap_count: gaps, align_len: columns,
          attributes: SearchIO.attrs({"c_evalue", number(m[5], "c-Evalue", query)},
            {"bias", number(m[4], "bias", query)}, {"inclusion", m[2]}, {"env_from", m[13].to_i64},
            {"env_to", m[14].to_i64}, {"hmm_bounds", m[9]}, {"ali_bounds", m[12]}, {"env_bounds", m[15]},
            {"acc", number(m[16], "acc", query)}, {"pp", domain.pp.presence}, {"cs", domain.cs.presence},
            {"rf", domain.rf.presence}))
      end

      private def read_statistics(block : Array(String)) : Attributes
        stats = Attributes.new
        block.each do |line|
          if m = line.match(/\A(Query model\(s\)|Query sequence\(s\)|Target sequences|Target model\(s\)):\s+(\d+)\s+\((\d+)\s+(nodes|residues)\)/)
            key = m[1].gsub(/\(s\)/, "s").downcase.tr(" ", "_")
            stats[key] = m[2].to_i64
            stats["#{key}_#{m[4]}"] = m[3].to_i64
          elsif m = line.match(/\AInitial search space \(Z\):\s+(\d+)/)
            stats["z"] = m[1].to_i64
          elsif m = line.match(/\ADomain search space\s+\(domZ\):\s+(\d+)/)
            stats["dom_z"] = m[1].to_i64
          end
        end
        stats
      end
    end

    # :nodoc:
    class TableParser
      private class Entry
        getter hsps = [] of HSP

        def initialize(@id : String, @accession : String?, @description : String?, @seq_len : Int64?,
                       @evalue : Float64, @score : Float64, @attributes : Attributes)
        end

        def hit : Hit
          Hit.new(id: @id, description: @description, accession: @accession, seq_len: @seq_len, hsps: @hsps,
            bitscore: @score, evalue: @evalue, attributes: @attributes)
        end
      end

      private class Group
        getter entries = {} of String => Entry

        def initialize(@accession : String?, @seq_len : Int64?)
        end

        getter accession : String?
        getter seq_len : Int64?
      end

      def initialize(input : String | IO, @domains : Bool, @program : String?)
        @format = @domains ? "HMMER 3 domtblout" : "HMMER 3 tblout"
        @lines = ReportText.read(input, @format)
      end

      def results : Array(QueryResult)
        lines = @lines.lines
        program = @program || lines.each.compact_map { |line| line.match(/\A# Program:\s+(\S+)/).try(&.[1]) }.first? ||
                  "hmmsearch"
        version = lines.each.compact_map { |line| line.match(/\A# Version:\s+(.+?)\s*\z/).try(&.[1]) }.first?
        db = lines.each.compact_map { |line| line.match(/\A# Target file:\s+(.+?)\s*\z/).try(&.[1]) }.first?
        unless program.in?(PROGRAMS)
          raise ArgumentError.new("Unknown HMMER 3 program #{program.inspect} (known: #{PROGRAMS.join(", ")})")
        end
        query_is_model = program != "hmmscan"
        groups = {} of String => Group
        columns = @domains ? 22 : 18
        lines.each_with_index do |line, index|
          next if line.starts_with?('#') || line.blank?
          fields = line.split(limit: columns + 1)
          if fields.size < columns
            raise @lines.error("#{@format} row has #{fields.size} columns, not #{columns} or more", index)
          end
          error = ->(message : String) { @lines.error(message, index) }
          none = ->(text : String) { text == "-" ? nil : text }
          if @domains
            target, target_acc, query, query_acc = fields[0], none.call(fields[1]), fields[3], none.call(fields[4])
            tlen = fields[2].to_i64? || raise error.call("Invalid tlen #{fields[2].inspect}")
            qlen = fields[5].to_i64? || raise error.call("Invalid qlen #{fields[5].inspect}")
            numbers = fields[6, 16]
          else
            target, target_acc, query, query_acc = fields[0], none.call(fields[1]), fields[2], none.call(fields[3])
            tlen = qlen = nil
            numbers = fields[4, 14]
          end
          values = numbers.map_with_index { |text, column| HMMER3.float(text, "column #{column + 1}", error) }
          description = fields[columns]?.try(&.strip.presence)
          group = (groups[query] ||= Group.new(query_acc, qlen))
          entry = group.entries[target]? || begin
            attributes = SearchIO.attrs({"bias", values[2]})
            unless @domains
              attributes["best_domain_evalue"] = values[3]
              attributes["best_domain_score"] = values[4]
              attributes["best_domain_bias"] = values[5]
              attributes["exp"] = values[6]
              {"reg", "clu", "ov", "env", "dom", "rep", "inc"}.each_with_index do |key, column|
                attributes[key] = values[7 + column].to_i
              end
            end
            group.entries[target] = Entry.new(target, target_acc, description, tlen, values[0], values[1], attributes)
          end
          next unless @domains
          begin
            model_span = Span.from_one_based(values[9].to_i64, values[10].to_i64)
            seq_span = Span.from_one_based(values[11].to_i64, values[12].to_i64)
          rescue ex : ArgumentError
            raise error.call("Invalid domain coordinates: #{ex.message}")
          end
          fragment = Fragment.new(query_span: query_is_model ? model_span : seq_span,
            hit_span: query_is_model ? seq_span : model_span)
          entry.hsps << HSP.new(fragments: [fragment], num: values[3].to_i, score: values[7], bitscore: values[7],
            evalue: values[6], attributes: SearchIO.attrs({"c_evalue", values[5]}, {"bias", values[8]},
            {"domain_count", values[4].to_i}, {"env_from", values[13].to_i64}, {"env_to", values[14].to_i64},
            {"acc", values[15]}))
        end
        groups.map do |query, group|
          QueryResult.new(format: @domains ? Format::Hmmer3Domtblout : Format::Hmmer3Tblout,
            hits: group.entries.values.map(&.hit), id: query, accession: group.accession, seq_len: group.seq_len,
            program: program, version: version, db: db)
        end
      end
    end
  end
end
