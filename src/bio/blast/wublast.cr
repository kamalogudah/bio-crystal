require "./text"

module Bio::Blast
  # Reads WU-BLAST 2.0 (WashU BLAST) pairwise text reports. WU-BLAST is
  # discontinued, so there is no runner: this is a parser for saved
  # reports, and `Bio::Blast.reader` picks it for a program line whose
  # version names `WashU`.
  #
  # ```
  # Bio::Blast::WUBlastReader.open("wublastp.txt") do |reader|
  #   reader.each do |report|
  #     report.hits.each { |hit| puts "#{hit.hit_id}\t#{hit.hsps.first?.try(&.pvalue)}" }
  #   end
  # end
  # ```
  #
  # Reports use the same model as NCBI text (`Report` with `format`
  # `Format::WUBlast`), with these differences:
  #
  # * the `Score` line gives the raw score first and the bit score in
  #   parentheses, then the E-value and a P-value (`P =`, or `Sum P(N) =`
  #   for a set of HSPs): `Hsp#pvalue` and `Hsp#sum_n` keep it;
  # * the summary (`Sequences producing High-scoring Segment Pairs`) lists
  #   raw scores and P-values, not bit scores and E-values, so a hit listed
  #   without alignments has `nil` `bit_score` and `evalue`;
  # * `Strand` and `Frame` can follow `Identities` on the same line, and
  #   strands are written `+`/`-` or `Plus`/`Minus`; BLASTN groups HSPs
  #   under `Plus Strand HSPs:` and `Minus Strand HSPs:`;
  # * `*** NONE ***` reads as the message `"No hits found"`;
  # * from the `Parameters:` and `Statistics:` sections it reads the `E=`
  #   threshold, the matrix name and its `Lambda`, `K`, and `H` (ungapped
  #   on the matrix line, gapped on the `Q=,R=` line below it), and the
  #   database size. WU-BLAST's gap costs (`Q=`, `R=`) have no NCBI
  #   equivalent and are not read, so `gap_open` and `gap_extend` are `nil`.
  #
  # Errors are `Bio::ParseError`s with format `WU-BLAST text`.
  class WUBlastReader < TextReader
    private NONE       = /\A\s*\*{3}\s+NONE\s+\*{3}/
    private WU_SUMMARY = /\ASequences producing High-scoring Segment Pairs:/

    @wu_section : Symbol? = nil
    @matrix_table = false
    @matrix_values = false

    def format : Format
      Format::WUBlast
    end

    private def section(line : String) : Nil
      case line
      when WU_SUMMARY
        wu_summary(line)
      when NONE
        current("No hits found").iteration.message = "No hits found"
        @round_pending = false
      when /\AParameters:/
        @wu_section = :parameters
      when /\AStatistics:/
        @wu_section = :statistics
      when /\AEXIT CODE\s+\d+/
        @wu_section = nil
      else
        @wu_section ? wu_footer(line) : super
      end
    end

    # The summary rows: definition, an optional reading frame, the high
    # score, P(N), and N.
    private def wu_summary(header : String) : Nil
      draft = current("Hit summary")
      @round_pending = false
      while text = @lines.peek
        break if text.starts_with?('>') || PROGRAM_LINE.matches?(text) || text.matches?(/\A(?:Parameters:|Statistics:|EXIT CODE)/) ||
                 text.matches?(NONE)
        @lines.gets
        next if text.blank?
        words = text.split
        next if words.size < 4 || !words[-1].matches?(/\A\d+\z/)
        raw = Numbers.int32?(words[-3])
        pvalue = Numbers.float?(words[-2])
        unless raw && pvalue
          raise @lines.error("Invalid score or P-value in summary line: #{text.strip.inspect}", draft.query_def)
        end
        drop = words.size >= 5 && words[-4].matches?(/\A[-+]\d\z/) ? 4 : 3
        definition = words[0...-drop].join(" ").rchop("...").rstrip
        draft.iteration.summary << SummaryLine.new(definition, words[0], nil, nil)
      end
    end

    private def score(line : String, entry : String) : ScoreFields
      unless line =~ /Score\s*=\s*(\d+)\s*\(\s*([\d.]+)\s*bits\s*\),\s*Expect\s*=\s*([^\s,]+),\s*(?:Sum\s+)?P(?:\((\d+)\))?\s*=\s*(\S+)/
        raise @lines.error("Invalid WU-BLAST Score line: #{line.strip.inspect}", entry)
      end
      ScoreFields.new(Numbers.float?($2) || raise(@lines.error("Invalid bit score #{$2.inspect}", entry)),
        Numbers.int32?($1) || raise(@lines.error("Invalid raw score #{$1.inspect}", entry)),
        Numbers.float?($3) || raise(@lines.error("Invalid E-value #{$3.inspect}", entry)),
        Numbers.float?($5) || raise(@lines.error("Invalid P-value #{$5.inspect}", entry)),
        $4?.try(&.to_i))
    end

    private def hsp_header(text : String, fields : HspDraft, entry : String) : Nil
      return super unless text =~ /\A\s*Identities\s*=/
      identities(text, fields, entry)
      if text =~ /Strand\s*=\s*(\+|-|Plus|Minus)\s*\/\s*(\+|-|Plus|Minus)/
        fields.query_frame = $1.in?("+", "Plus") ? 1 : -1
        fields.hit_frame = $2.in?("+", "Plus") ? 1 : -1
      elsif text.includes?("Strand")
        raise @lines.error("Invalid Strand: #{text.strip.inspect}", entry)
      end
      if text =~ /Frame\s*=\s*([-+]\d)(?:\s*\/\s*([-+]\d))?/
        if hit_frame = $2?
          fields.query_frame = $1.to_i
          fields.hit_frame = hit_frame.to_i
        elsif @program.try(&.upcase) == "TBLASTN"
          fields.hit_frame = $1.to_i
        else
          fields.query_frame = $1.to_i
        end
      elsif text.includes?("Frame")
        raise @lines.error("Invalid Frame: #{text.strip.inspect}", entry)
      end
    end

    # Lines of the `Parameters:` and `Statistics:` sections.
    private def wu_footer(line : String) : Nil
      draft = @draft || return
      iteration = draft.iteration
      case line
      when /\A\s*E=(\S+)\s*\z/
        draft.expect = Numbers.float?($1) || raise @lines.error("Invalid E threshold #{$1.inspect}", draft.query_def)
      when /\A\s*Frame\s+MatID\s+Matrix name\s+Lambda\s+K\s+H/
        @matrix_table = true
      when /\A\s*[-+]\d\s+\d+\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)/
        if @matrix_table && !@matrix_values
          draft.matrix ||= $1
          lambda, kappa, entropy = Numbers.float?($2), Numbers.float?($3), Numbers.float?($4)
          if lambda && kappa && entropy
            iteration.ungapped = {kappa, lambda, entropy}
            @matrix_values = true
          end
        end
      when /\A\s+Q=\d+,R=\d+\s+(\S+)\s+(\S+)\s+(\S+)/
        if @matrix_table
          lambda, kappa, entropy = Numbers.float?($1), Numbers.float?($2), Numbers.float?($3)
          iteration.gapped = {kappa, lambda, entropy} if lambda && kappa && entropy
          @matrix_table = false
        end
      when /\A\s*# of letters in database:\s*([\d,]+)/
        iteration.db_len = Numbers.int64?($1)
      when /\A\s*# of sequences in database:\s*([\d,]+)/
        iteration.db_num = Numbers.int64?($1)
      end
    end

    # A program line ends the footer of the run before it.
    private def program_line(line : String) : Report?
      @wu_section = nil
      @matrix_table = @matrix_values = false
      super
    end

    private def query(line : String) : Report?
      @wu_section = nil
      @matrix_table = @matrix_values = false
      super
    end
  end

  register_reader(Format::WUBlast) { |buffer, closer, max_line_size| WUBlastReader.new(buffer, closer, max_line_size) }
end
