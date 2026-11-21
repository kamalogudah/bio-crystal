require "../coordinates"
require "../read_only"

module Bio::Blast
  # The three report layouts the readers parse.
  enum Format
    # Pairwise text, `-outfmt 0` (legacy `blastall -m 0`). See `TextReader`.
    Text
    # Tab-separated, `-outfmt 6` and `7` (legacy `-m 8` and `9`). See `TabularReader`.
    Tabular
    # NCBI BLAST XML, `-outfmt 5` (legacy `-m 7`). See `XMLReader`.
    XML
    # WU-BLAST 2.0 (WashU) pairwise text. Parser only; see `WUBlastReader`.
    WUBlast

    # The `Bio::ParseError#format` name of reports in this layout.
    def error_name : String
      case self
      in Text    then "BLAST text"
      in Tabular then "BLAST tabular"
      in XML     then "BLAST XML"
      in WUBlast then "WU-BLAST text"
      end
    end
  end

  # The search settings a report states. Each field is `nil` when the report
  # does not give it: tabular reports give none, and BLAST+ text reports give
  # them once, after the last query (see `TextReader`).
  struct Parameters
    # Substitution matrix name, such as `"BLOSUM62"`, or for BLASTN text
    # reports the matrix line, such as `"blastn matrix 1 -2"`.
    getter matrix : String?
    # E-value threshold.
    getter expect : Float64?
    # PSI-BLAST inclusion threshold.
    getter inclusion : Float64?
    # Nucleotide match reward.
    getter sc_match : Int32?
    # Nucleotide mismatch penalty (negative).
    getter sc_mismatch : Int32?
    # Gap existence cost. Megablast's linear costs can be fractional.
    getter gap_open : Float64?
    # Gap extension cost.
    getter gap_extend : Float64?
    # Query filter, such as `"L;"` or `"F"`.
    getter filter : String?
    # PHI-BLAST pattern.
    getter pattern : String?
    # Entrez query that limited the database.
    getter entrez_query : String?

    def initialize(*, @matrix : String? = nil, @expect : Float64? = nil, @inclusion : Float64? = nil,
                   @sc_match : Int32? = nil, @sc_mismatch : Int32? = nil, @gap_open : Float64? = nil,
                   @gap_extend : Float64? = nil, @filter : String? = nil, @pattern : String? = nil,
                   @entrez_query : String? = nil)
    end

    # Returns `true` if the report gave no parameter.
    def empty? : Bool
      {@matrix, @expect, @inclusion, @sc_match, @sc_mismatch, @gap_open, @gap_extend,
       @filter, @pattern, @entrez_query}.all?(Nil)
    end
  end

  # Database and Karlin-Altschul statistics of one iteration. Each field is
  # `nil` when the report does not give it.
  struct Statistics
    # Number of sequences in the database.
    getter db_num : Int64?
    # Total residues in the database.
    getter db_len : Int64?
    # Effective HSP length (length adjustment).
    getter hsp_len : Int64?
    # Effective search space.
    getter eff_space : Float64?
    # Karlin-Altschul K, lambda, and H of the search: gapped when the report
    # gives gapped values, as XML does and text does after `Gapped`.
    getter kappa : Float64?
    getter lambda : Float64?
    getter entropy : Float64?
    # Ungapped K, lambda, and H, which only text reports give.
    getter ungapped_kappa : Float64?
    getter ungapped_lambda : Float64?
    getter ungapped_entropy : Float64?

    def initialize(*, @db_num : Int64? = nil, @db_len : Int64? = nil, @hsp_len : Int64? = nil,
                   @eff_space : Float64? = nil, @kappa : Float64? = nil, @lambda : Float64? = nil,
                   @entropy : Float64? = nil, @ungapped_kappa : Float64? = nil,
                   @ungapped_lambda : Float64? = nil, @ungapped_entropy : Float64? = nil)
    end

    # Returns `true` if the report gave no statistic.
    def empty? : Bool
      {@db_num, @db_len, @hsp_len, @eff_space, @kappa, @lambda, @entropy,
       @ungapped_kappa, @ungapped_lambda, @ungapped_entropy}.all?(Nil)
    end
  end

  # One high-scoring segment pair: a local alignment of the query and a hit.
  #
  # ## Coordinates
  #
  # `query_from`/`query_to` and `hit_from`/`hit_to` are BLAST's one-based,
  # closed coordinates in alignment order: `from` is the residue aligned with
  # the first column. On a reverse strand or negative frame `from > to`, as
  # text and tabular reports write it; XML writes some of those pairs the
  # other way round (negative translated frames), and `XMLReader` swaps them,
  # so the same search gives the same values in every format. Translated
  # sequences count nucleotides.
  #
  # `query_span` and `hit_span` give the same intervals as zero-based,
  # half-open `Bio::Span`s, `Strand::Reverse` when `from > to` and
  # `Strand::Forward` otherwise (proteins included).
  class Hsp
    # Position among the hit's HSPs, from 1.
    getter num : Int32
    getter bit_score : Float64
    # Raw score; `nil` in the default tabular columns.
    getter score : Int32?
    getter evalue : Float64
    getter query_from : Int64
    getter query_to : Int64
    getter hit_from : Int64
    getter hit_to : Int64
    # Reading frame (`1`..`3`, `-1`..`-3`) or strand (`1`, `-1`) as the report
    # writes it. For proteins, BLAST+ XML writes `0`, tabular `1`, and text
    # nothing (`nil`).
    getter query_frame : Int32?
    getter hit_frame : Int32?
    # Identical positions.
    getter identity : Int32?
    # Positive-scoring positions.
    getter positive : Int32?
    # Gap columns.
    getter gaps : Int32?
    # Gap openings (tabular `gapopen`).
    getter gap_opens : Int32?
    # Mismatched positions (tabular `mismatch`).
    getter mismatch_count : Int32?
    # Alignment length in columns.
    getter align_len : Int32?
    # WU-BLAST's P-value (`P =` or `Sum P(N) =`); `nil` in NCBI reports.
    getter pvalue : Float64?
    # WU-BLAST's `N` of `Sum P(N)`, the number of HSPs the P-value combines;
    # `nil` for a single-HSP `P =` and in NCBI reports.
    getter sum_n : Int32?
    # Score density (legacy XML).
    getter density : Int32?
    # PHI-BLAST pattern position (legacy XML).
    getter pattern_from : Int64?
    getter pattern_to : Int64?
    # The aligned query and hit, with `-` for gaps, and the line between them.
    getter qseq : String?
    getter hseq : String?
    getter midline : String?

    @percent_identity : Float64?

    def initialize(*, @num : Int32, @bit_score : Float64, @evalue : Float64,
                   @query_from : Int64, @query_to : Int64, @hit_from : Int64, @hit_to : Int64,
                   @score : Int32? = nil, @query_frame : Int32? = nil, @hit_frame : Int32? = nil,
                   @identity : Int32? = nil, @positive : Int32? = nil, @gaps : Int32? = nil,
                   @gap_opens : Int32? = nil, @mismatch_count : Int32? = nil, @align_len : Int32? = nil,
                   @pvalue : Float64? = nil, @sum_n : Int32? = nil,
                   @density : Int32? = nil, @pattern_from : Int64? = nil, @pattern_to : Int64? = nil,
                   @qseq : String? = nil, @hseq : String? = nil, @midline : String? = nil,
                   percent_identity : Float64? = nil)
      @percent_identity = percent_identity
    end

    # Percent identity: as a tabular report writes it, or else `identity`
    # over `align_len`; `nil` without them.
    def percent_identity : Float64?
      @percent_identity || begin
        identity = @identity
        align_len = @align_len
        100.0 * identity / align_len if identity && align_len && align_len > 0
      end
    end

    # The query interval (see "Coordinates" above).
    def query_span : Span
      Hsp.span(@query_from, @query_to)
    end

    # The hit interval (see "Coordinates" above).
    def hit_span : Span
      Hsp.span(@hit_from, @hit_to)
    end

    # :nodoc:
    def self.span(from : Int64, to : Int64) : Span
      if from > to
        Span.from_one_based(to, from, strand: Strand::Reverse)
      else
        Span.from_one_based(from, to)
      end
    end
  end

  # A database sequence with at least one alignment to the query, or listed
  # in a text report's summary.
  #
  # The first HSP is the best: the single-value methods (`identity`,
  # `query_start`, ...) read it, as BioRuby's do. `bit_score` and `evalue`
  # come from the text summary line when the hit has no alignment shown.
  class Hit
    # Position in the iteration, from 1.
    getter num : Int32
    # The identifier: XML `Hit_id`, tabular `sseqid` (or `saccver`, `sacc`),
    # or the first word of a text definition line.
    getter hit_id : String?
    # The description: XML `Hit_def`, tabular `stitle`, or the whole text
    # definition line (identifier included).
    getter definition : String?
    # XML `Hit_accession`, tabular `sacc` or `saccver`.
    getter accession : String?
    # Sequence length (`Hit_len`, `slen`, or text `Length=`).
    getter len : Int64?
    getter hsps : Slice(Hsp)

    @bit_score : Float64?
    @evalue : Float64?

    def initialize(*, @num : Int32, hsps : Enumerable(Hsp) = [] of Hsp, @hit_id : String? = nil,
                   @definition : String? = nil, @accession : String? = nil, @len : Int64? = nil,
                   bit_score : Float64? = nil, evalue : Float64? = nil)
      @hsps = Bio.read_only(hsps)
      @bit_score = bit_score
      @evalue = evalue
    end

    # Yields each HSP.
    def each(& : Hsp ->) : Nil
      @hsps.each { |hsp| yield hsp }
    end

    # The best HSP's bit score, or the text summary's.
    def bit_score : Float64?
      @hsps.first?.try(&.bit_score) || @bit_score
    end

    # The best HSP's E-value, or the text summary's.
    def evalue : Float64?
      @hsps.first?.try(&.evalue) || @evalue
    end

    def target_id : String?
      @accession || @hit_id
    end

    def target_def : String?
      @definition
    end

    def target_len : Int64?
      @len
    end

    def identity : Int32?
      @hsps.first?.try(&.identity)
    end

    def percent_identity : Float64?
      @hsps.first?.try(&.percent_identity)
    end

    # The best HSP's alignment length.
    def overlap : Int32?
      @hsps.first?.try(&.align_len)
    end

    def query_seq : String?
      @hsps.first?.try(&.qseq)
    end

    def target_seq : String?
      @hsps.first?.try(&.hseq)
    end

    def midline : String?
      @hsps.first?.try(&.midline)
    end

    def query_start : Int64?
      @hsps.first?.try(&.query_from)
    end

    def query_end : Int64?
      @hsps.first?.try(&.query_to)
    end

    def target_start : Int64?
      @hsps.first?.try(&.hit_from)
    end

    def target_end : Int64?
      @hsps.first?.try(&.hit_to)
    end

    # `{query_start, query_end, target_start, target_end}` of the best HSP.
    def lap_at : {Int64?, Int64?, Int64?, Int64?}
      {query_start, query_end, target_start, target_end}
    end
  end

  # One search of one query: a single pass for most programs, one round for
  # PSI-BLAST.
  class Iteration
    # The number the report gives: XML `Iteration_iter-num` (which BLAST+
    # counts across all queries), the text round number, or `1`.
    getter num : Int32
    getter hits : Slice(Hit)
    getter statistics : Statistics
    # A note from BLAST, such as `"No hits found"`.
    getter message : String?
    # The query as this iteration names it, when the report does.
    getter query_id : String?
    getter query_def : String?
    getter query_len : Int64?

    def initialize(*, @num : Int32 = 1, hits : Enumerable(Hit) = [] of Hit,
                   @statistics : Statistics = Statistics.new, @message : String? = nil,
                   @query_id : String? = nil, @query_def : String? = nil, @query_len : Int64? = nil,
                   @converged : Bool = false)
      @hits = Bio.read_only(hits)
    end

    # Returns `true` if PSI-BLAST reported convergence after this round.
    def converged? : Bool
      @converged
    end

    # Yields each hit.
    def each(& : Hit ->) : Nil
      @hits.each { |hit| yield hit }
    end
  end

  # The results of one query. A report is complete in itself: it carries the
  # program, database, and settings that its file stated for it.
  #
  # Each iteration holds hits; a PSI-BLAST report has one iteration per
  # round, and other reports have one. `hits`, `statistics`, and `message`
  # read the last iteration, as BioRuby's do.
  class Report
    getter format : Format
    # Program name as the report writes it: `"blastp"` in XML, `"BLASTP"` in
    # text and tabular comments.
    getter program : String?
    # Program and version, as `"BLASTP 2.16.0+"`.
    getter version : String?

    # The version number of `version`, as `"2.16.0+"` or `"2.2.18"`.
    def version_number : String?
      @version.try { |version| version.split[1]? }
    end

    # The date in brackets after the version number, as `"Mar-02-2008"`
    # in `"RPS-BLAST 2.2.18 [Mar-02-2008]"`, or `nil`.
    def version_date : String?
      @version.try { |version| version[/\A\S+\s+\S+\s+\[([^\]]+)\]/, 1]? }
    end

    # The citation the report prints (XML keeps BLAST's `~` line marks).
    getter reference : String?
    # Database name.
    getter db : String?
    # The query identifier: XML `Iteration_query-ID` (`"Query_1"` in
    # BLAST+), or tabular `qseqid`. Text reports give none.
    getter query_id : String?
    # The query's definition line as BLAST writes it.
    getter query_def : String?
    getter query_len : Int64?
    getter parameters : Parameters
    getter iterations : Slice(Iteration)

    def initialize(*, @format : Format, iterations : Enumerable(Iteration), @program : String? = nil,
                   @version : String? = nil, @reference : String? = nil, @db : String? = nil,
                   @query_id : String? = nil, @query_def : String? = nil, @query_len : Int64? = nil,
                   @parameters : Parameters = Parameters.new)
      @iterations = Bio.read_only(iterations)
      raise ArgumentError.new("A report needs at least one iteration") if @iterations.empty?
    end

    delegate matrix, expect, inclusion, sc_match, sc_mismatch, gap_open, gap_extend, filter,
      pattern, entrez_query, to: @parameters

    # The hits of the last iteration.
    def hits : Slice(Hit)
      @iterations.last.hits
    end

    # The statistics of the last iteration.
    def statistics : Statistics
      @iterations.last.statistics
    end

    delegate db_num, db_len, hsp_len, eff_space, kappa, lambda, entropy, to: statistics

    # The message of the last iteration.
    def message : String?
      @iterations.last.message
    end

    # Yields each iteration.
    def each_iteration(& : Iteration ->) : Nil
      @iterations.each { |iteration| yield iteration }
    end

    # Yields each hit of the last iteration.
    def each_hit(& : Hit ->) : Nil
      hits.each { |hit| yield hit }
    end
  end
end
