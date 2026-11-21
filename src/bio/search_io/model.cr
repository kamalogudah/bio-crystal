require "../coordinates"
require "../read_only"

module Bio::SearchIO
  # The report layouts `Bio::SearchIO` reads.
  enum Format
    BlastText
    BlastTabular
    BlastXML
    BlastXML2
    WuBlast
    Hmmer2
    Hmmer3Text
    Hmmer3Tblout
    Hmmer3Domtblout
    Fasta
    Exonerate
    BlatPsl
    InterProScanXML
    Hhr

    # The `Bio::ParseError#format` name of reports in this layout.
    def error_name : String
      case self
      in BlastText       then "BLAST text"
      in BlastTabular    then "BLAST tabular"
      in BlastXML        then "BLAST XML"
      in BlastXML2       then "BLAST XML2"
      in WuBlast         then "WU-BLAST text"
      in Hmmer2          then "HMMER 2"
      in Hmmer3Text      then "HMMER 3 text"
      in Hmmer3Tblout    then "HMMER 3 tblout"
      in Hmmer3Domtblout then "HMMER 3 domtblout"
      in Fasta           then "FASTA -m 10"
      in Exonerate       then "Exonerate"
      in BlatPsl         then "PSL"
      in InterProScanXML then "InterProScan XML"
      in Hhr             then "HH-suite HHR"
      end
    end

    # Returns `true` for the layouts that are read only
    # after `require "bio-crystal/bio/search_io/xml"`.
    def xml? : Bool
      blast_xml? || blast_xml2? || inter_pro_scan_xml?
    end
  end

  # What a format-specific field can hold. Fields every layout has are
  # getters; the rest of what a layout documents is kept by name in an
  # `Attributes` hash, under the name the layout (or `Bio::Blast`,
  # `Bio::HMMER`, ...) uses.
  alias Value = String | Int32 | Int64 | Float64 | Bool
  alias Attributes = Hash(String, Value)

  # :nodoc:
  #
  # An `Attributes` of *pairs* whose value is not `nil`.
  def self.attrs(*pairs : {String, Value?}) : Attributes
    result = Attributes.new
    pairs.each { |(key, value)| result[key] = value unless value.nil? }
    result
  end

  # One contiguous alignment between a query region and a hit region: the
  # unit that `HSP`s are made of.
  #
  # ## Coordinates
  #
  # `query_span` and `hit_span` are zero-based, half-open `Bio::Span`s on
  # the forward strand, with `Strand::Reverse` when the alignment runs on the
  # reverse strand or a negative frame. They are in the units the layout
  # counts: residues for proteins and models, bases for nucleotides (and for
  # the nucleotide side of a translated search). `hit_span` is `nil` when the
  # layout gives no hit coordinates (an InterProScan match without model
  # positions).
  #
  # What a fragment is depends on the program: BLAST, FASTA, HMMER, and HH-suite
  # write one gapped alignment per HSP, so it is one fragment; PSL and
  # Exonerate write blocks without gaps, so each is a fragment and the HSP
  # is the gapped alignment they make together.
  class Fragment
    getter query_span : Span
    getter hit_span : Span?
    # Reading frame (`1`..`3`, `-1`..`-3`) or strand (`1`, `-1`) as the layout
    # writes it, or `nil`.
    getter query_frame : Int32?
    getter hit_frame : Int32?
    # The aligned query and hit with `-` (or `.`) for gaps, and the line
    # between them, as printed.
    getter query_seq : String?
    getter hit_seq : String?
    getter midline : String?
    getter identity_count : Int32?
    getter positive_count : Int32?
    getter gap_count : Int32?
    # Alignment columns.
    getter align_len : Int32?
    getter attributes : Attributes

    def initialize(*, @query_span : Span, @hit_span : Span? = nil, @query_frame : Int32? = nil,
                   @hit_frame : Int32? = nil, @query_seq : String? = nil, @hit_seq : String? = nil,
                   @midline : String? = nil, @identity_count : Int32? = nil, @positive_count : Int32? = nil,
                   @gap_count : Int32? = nil, @align_len : Int32? = nil, @attributes : Attributes = Attributes.new)
    end

    # Returns `true` if the fragment has both aligned sequences.
    def aligned? : Bool
      !@query_seq.nil? && !@hit_seq.nil?
    end

    # Returns `true` if the query and hit are on opposite strands (a
    # reverse-complement match), whichever of them a layout calls reversed.
    def opposite_strands? : Bool
      hit = @hit_span
      !hit.nil? && @query_span.strand != hit.strand
    end

    # This alignment seen with the query on the forward strand. Layouts
    # disagree on which side of a reverse-complement match they mark
    # (BLAST marks the hit, PSL the query); both strands are flipped when
    # the query is reversed, which leaves the coordinates as they are:
    # `Strand::Reverse` on the query and `Forward` on the hit becomes
    # `Forward` and `Reverse`. Frames and sequences are kept.
    def query_forward : Fragment
      return self unless @query_span.strand.reverse?
      Fragment.new(query_span: @query_span.copy_with(strand: @query_span.strand.opposite),
        hit_span: @hit_span.try { |span| span.copy_with(strand: span.strand.opposite) },
        query_frame: @query_frame, hit_frame: @hit_frame, query_seq: @query_seq, hit_seq: @hit_seq,
        midline: @midline, identity_count: @identity_count, positive_count: @positive_count,
        gap_count: @gap_count, align_len: @align_len, attributes: @attributes)
    end
  end

  # A local alignment of a query and a hit, made of one or more `Fragment`s
  # in query order.
  #
  # The scores are the layout's own: `bitscore` and `evalue` are comparable
  # only within a program (HMMER's `i-Evalue` is the domain E-value, BLAST's
  # the HSP's), and a score a layout does not give is `nil`.
  # `query_span` and `hit_span` cover all fragments; the strand is the first
  # fragment's.
  class HSP
    # Position among the hit's HSPs, from 1 (HMMER: the domain number).
    getter num : Int32
    getter fragments : Slice(Fragment)
    # The raw score.
    getter score : Float64?
    getter bitscore : Float64?
    getter evalue : Float64?
    getter pvalue : Float64?
    getter attributes : Attributes

    @identity_count : Int32?
    @positive_count : Int32?
    @gap_count : Int32?
    @align_len : Int32?
    @percent_identity : Float64?

    # Raises `ArgumentError` without a fragment. The counts and
    # *percent_identity*, when given, are the layout's own values and take
    # the place of the sums over the fragments.
    def initialize(*, fragments : Enumerable(Fragment), @num : Int32 = 1, @score : Float64? = nil,
                   @bitscore : Float64? = nil, @evalue : Float64? = nil, @pvalue : Float64? = nil,
                   @identity_count : Int32? = nil, @positive_count : Int32? = nil, @gap_count : Int32? = nil,
                   @align_len : Int32? = nil, percent_identity : Float64? = nil,
                   @attributes : Attributes = Attributes.new)
      @fragments = Bio.read_only(fragments)
      raise ArgumentError.new("An HSP needs at least one fragment") if @fragments.empty?
      @percent_identity = percent_identity
    end

    # The interval of the query that the fragments cover.
    def query_span : Span
      HSP.union(@fragments.map(&.query_span).to_a)
    end

    # The interval of the hit that the fragments cover, or `nil` if a
    # fragment has none.
    def hit_span : Span?
      spans = @fragments.map(&.hit_span).to_a
      return if spans.any?(Nil)
      HSP.union(spans.compact)
    end

    # Returns `true` if the first fragment is a reverse-complement match.
    def opposite_strands? : Bool
      @fragments.first.opposite_strands?
    end

    def query_frame : Int32?
      @fragments.first.query_frame
    end

    def hit_frame : Int32?
      @fragments.first.hit_frame
    end

    def identity_count : Int32?
      @identity_count || sum(&.identity_count)
    end

    def positive_count : Int32?
      @positive_count || sum(&.positive_count)
    end

    def gap_count : Int32?
      @gap_count || sum(&.gap_count)
    end

    # Alignment columns.
    def align_len : Int32?
      @align_len || sum(&.align_len)
    end

    # Percent identity: as the layout writes it, or else `identity_count`
    # over `align_len`.
    def percent_identity : Float64?
      @percent_identity || begin
        identity = identity_count
        columns = align_len
        100.0 * identity / columns if identity && columns && columns > 0
      end
    end

    # The query sequence of the whole alignment, when every fragment has one.
    def query_seq : String?
      joined(&.query_seq)
    end

    def hit_seq : String?
      joined(&.hit_seq)
    end

    def midline : String?
      joined(&.midline)
    end

    def each_fragment(& : Fragment ->) : Nil
      @fragments.each { |fragment| yield fragment }
    end

    # :nodoc:
    def self.union(spans : Array(Span)) : Span
      Span.new(spans.min_of(&.start), spans.max_of(&.stop), strand: spans.first.strand)
    end

    private def sum(& : Fragment -> Int32?) : Int32?
      total = 0
      @fragments.each do |fragment|
        value = yield fragment
        return unless value
        total += value
      end
      total
    end

    private def joined(& : Fragment -> String?) : String?
      parts = @fragments.map { |fragment| yield fragment }.to_a
      return if parts.any?(Nil)
      parts.compact.join
    end
  end

  # A database sequence (or model) matched by the query, with its HSPs.
  #
  # `bitscore` and `evalue` are the hit's own when the layout gives them
  # (HMMER's full-sequence values, a BLAST text summary line), and otherwise
  # the best HSP's. A hit can have no HSP: HMMER `--tblout` and the BLAST
  # text summary list hits without alignments.
  class Hit
    getter id : String
    getter description : String?
    getter accession : String?
    getter seq_len : Int64?
    getter hsps : Slice(HSP)
    getter attributes : Attributes

    @bitscore : Float64?
    @evalue : Float64?

    def initialize(*, @id : String, hsps : Enumerable(HSP) = [] of HSP, @description : String? = nil,
                   @accession : String? = nil, @seq_len : Int64? = nil, bitscore : Float64? = nil,
                   evalue : Float64? = nil, @attributes : Attributes = Attributes.new)
      @hsps = Bio.read_only(hsps)
      @bitscore = bitscore
      @evalue = evalue
    end

    def bitscore : Float64?
      @bitscore || @hsps.first?.try(&.bitscore)
    end

    def evalue : Float64?
      @evalue || @hsps.first?.try(&.evalue)
    end

    # The first HSP, which every layout lists best first.
    def best_hsp : HSP?
      @hsps.first?
    end

    # Every fragment of every HSP.
    def fragments : Array(Fragment)
      @hsps.flat_map(&.fragments.to_a)
    end

    def each_hsp(& : HSP ->) : Nil
      @hsps.each { |hsp| yield hsp }
    end
  end

  # The results of one query: its hits, in the layout's order (best first),
  # and what the report says about the search.
  #
  # ```
  # result = Bio::SearchIO.parse(File.read("hits.tsv")).first
  # result.id                                        # => "q1"
  # result.hits.first.hsps.first.query_span.to_range # => 10...70
  # ```
  class QueryResult
    include Enumerable(Hit)

    getter format : Format
    getter id : String?
    getter description : String?
    getter accession : String?
    getter seq_len : Int64?
    # The program as the report names it (`"blastn"`, `"hmmsearch"`).
    getter program : String?
    getter version : String?
    # The searched database or model file.
    getter db : String?
    getter hits : Slice(Hit)
    # Search settings the report states, by name (`"matrix"`, `"expect"`,
    # `"gap_open"`; HMMER's header lines; FASTA's `pg_*` and `mp_*` lines).
    getter parameters : Attributes
    # Database and score statistics (`"db_num"`, `"kappa"`, `"lambda"`, ...).
    getter statistics : Attributes
    # Anything else the layout documents (`"reference"`, `"converged"`).
    getter attributes : Attributes
    # The round of an iterative search (PSI-BLAST), from 1.
    getter iteration : Int32
    # A note from the program, such as `"No hits found"`.
    getter message : String?

    def initialize(*, @format : Format, hits : Enumerable(Hit) = [] of Hit, @id : String? = nil,
                   @description : String? = nil, @accession : String? = nil, @seq_len : Int64? = nil,
                   @program : String? = nil, @version : String? = nil, @db : String? = nil,
                   @parameters : Attributes = Attributes.new, @statistics : Attributes = Attributes.new,
                   @attributes : Attributes = Attributes.new, @iteration : Int32 = 1, @message : String? = nil)
      @hits = Bio.read_only(hits)
    end

    def each(& : Hit ->) : Nil
      @hits.each { |hit| yield hit }
    end

    def size : Int32
      @hits.size
    end

    def empty? : Bool
      @hits.empty?
    end

    # The hit whose `id` is *id*, or `nil`.
    def []?(id : String) : Hit?
      @hits.find { |hit| hit.id == id }
    end

    # The hit whose `id` is *id*. Raises `KeyError` if there is none.
    def [](id : String) : Hit
      self[id]? || raise KeyError.new("No hit #{id.inspect} for query #{@id.inspect}")
    end

    def [](index : Int) : Hit
      @hits[index]
    end

    # Every HSP of every hit, in hit order.
    def hsps : Array(HSP)
      @hits.flat_map(&.hsps.to_a)
    end

    # Every fragment of every HSP.
    def fragments : Array(Fragment)
      @hits.flat_map(&.fragments)
    end

    # The hits with an E-value of at most *evalue*.
    def hits_below(evalue : Float64) : Array(Hit)
      @hits.select { |hit| (value = hit.evalue) && value <= evalue }
    end
  end
end
