require "./errors"
require "./coordinates"
require "./read_only"
require "./io/report_text"

module Bio
  # BLAT alignments in PSL format (`psl` and `pslx`, with or without the
  # `psLayout version 3` header).
  #
  # ```
  # report = Bio::Blat::Report.new(File.read("hits.psl"))
  # report.hits.each do |hit|
  #   puts "#{hit.query.name}\t#{hit.target.name}\t#{hit.target_span.to_range}\t#{hit.percent_identity}"
  # end
  # ```
  #
  # ## Coordinates
  #
  # PSL coordinates are zero-based and half-open. `SeqDesc#start` and
  # `#end` (`qStart`/`qEnd`, `tStart`/`tEnd`) are on the forward strand, as
  # written; `Hit#query_span` and `#target_span` give them as `Bio::Span`s
  # with the strand of the alignment. Block starts (`qStarts`, `tStarts`)
  # are written on the strand the block aligns to: for a `-` strand they
  # count from the end of the reverse complement. `Block#query_start` and
  # `#target_start` keep them as written, and `Block#query_span` and
  # `#target_span` convert them to forward-strand `Bio::Span`s.
  #
  # The strand is one character (`+` or `-`, the query's; the target is
  # `+`) or, for translated searches, two (query then target). Block sizes
  # count residues of the protein side; a nucleotide side translated from
  # them spans three times as many bases. The parser finds each side's unit
  # from the PSL itself: a side's span is its block sizes times 1 or 3 plus
  # its inserted bases, or the hit raises `Bio::ParseError`.
  #
  # ## Differences from BioRuby
  #
  # * Every column is checked: a row without 21 (`psl`) or 23 (`pslx`)
  #   tab-separated columns, a bad number or strand, block lists of the wrong
  #   length, or blocks outside their sequence raise `Bio::ParseError`
  #   (format `PSL`).
  # * Spans are zero-based `Bio::Span`s; BioRuby's `SegmentPair` one-based
  #   `query_from`/`hit_to` values (and its `-`-strand reversal) become
  #   `Block#query_span`/`#target_span` with a strand.
  # * `score` and `percent_identity` follow UCSC's `pslScore` and
  #   `pslCalcMilliBad` (BioRuby's `percent_identity` and `score`).
  module Blat
    # The query or target side of a hit.
    class SeqDesc
      # Number and total size of the gaps inserted on this side.
      getter gap_count : Int32
      getter gap_bases : Int64
      getter name : String
      getter size : Int64
      # Zero-based start and end of the aligned region on the forward strand.
      getter start : Int64
      getter end : Int64
      # Block starts as written (on this side's alignment strand).
      getter starts : Array(Int64)
      # `pslx` block sequences, `nil` in `psl`.
      getter seqs : Array(String)?

      # :nodoc:
      def initialize(@gap_count, @gap_bases, @name, @size, @start, @end, @starts, @seqs)
      end
    end

    # One ungapped block.
    class Block
      # Block size in the residues of the protein side (bases for DNA/DNA).
      getter size : Int64
      # Block starts as written.
      getter query_start : Int64
      getter target_start : Int64
      getter query_span : Bio::Span
      getter target_span : Bio::Span
      # `pslx` block sequences, `nil` in `psl`.
      getter qseq : String?
      getter tseq : String?

      # :nodoc:
      def initialize(@size, @query_start, @target_start, @query_span, @target_span, @qseq, @tseq)
      end
    end

    # One PSL row.
    class Hit
      getter matches : Int64
      getter mismatches : Int64
      getter rep_matches : Int64
      getter n_count : Int64
      # `+`, `-`, or two characters (query, target) for translated searches.
      getter strand : String
      getter query : SeqDesc
      getter target : SeqDesc
      getter block_sizes : Array(Int64)
      getter blocks : Slice(Block)
      # Bases per block residue on the query and target side: 1 or 3.
      getter query_unit : Int32
      getter target_unit : Int32

      # :nodoc:
      def initialize(@matches, @mismatches, @rep_matches, @n_count, @strand, @query, @target, @block_sizes,
                     blocks : Array(Block), @query_unit, @target_unit)
        @blocks = Bio.read_only(blocks)
      end

      def block_count : Int32
        @blocks.size
      end

      def query_strand : Bio::Strand
        @strand[0] == '-' ? Bio::Strand::Reverse : Bio::Strand::Forward
      end

      def target_strand : Bio::Strand
        @strand[1]? == '-' ? Bio::Strand::Reverse : Bio::Strand::Forward
      end

      # The aligned query region, forward coordinates, with `query_strand`.
      def query_span : Bio::Span
        Bio::Span.new(@query.start, @query.end, strand: query_strand)
      end

      # The aligned target region, forward coordinates, with `target_strand`.
      def target_span : Bio::Span
        Bio::Span.new(@target.start, @target.end, strand: target_strand)
      end

      # UCSC's `pslScore`: `sizeMul * (matches + repMatches / 2) - sizeMul *
      # misMatches - qNumInsert - tNumInsert`, with `sizeMul` 3 when `protein?`.
      def score : Int64
        size_mul = protein? ? 3_i64 : 1_i64
        size_mul * (@matches + (@rep_matches >> 1)) - size_mul * @mismatches - @query.gap_count - @target.gap_count
      end

      # UCSC's `pslCalcMilliBad`: mismatches and inserts per thousand
      # aligned residues, with a penalty for the difference of the aligned
      # sizes. With *mrna* (the default, as BLAT's web output), target
      # inserts and a target longer than the query are not counted.
      def milli_bad(mrna : Bool = true) : Int64
        size_mul = protein? ? 3_i64 : 1_i64
        q_ali = size_mul * (@query.end - @query.start)
        t_ali = @target.end - @target.start
        return 0_i64 if Math.min(q_ali, t_ali) <= 0
        diff = q_ali - t_ali
        diff = mrna ? 0_i64 : -diff if diff < 0
        inserts = @query.gap_count.to_i64
        inserts += @target.gap_count unless mrna
        total = size_mul * (@matches + @rep_matches + @mismatches)
        return 0_i64 if total == 0
        (1000_i64 * (@mismatches * size_mul + inserts + (3 * Math.log(1.0 + diff)).round.to_i64)) // total
      end

      # `100 - milli_bad * 0.1`, as BLAT's web output and BioRuby print it.
      def percent_identity(mrna : Bool = true) : Float64
        100.0 - milli_bad(mrna) * 0.1
      end

      # Returns `true` if the target spans three bases per block residue, as
      # UCSC's `pslIsProtein` decides.
      def protein? : Bool
        @target_unit == 3
      end
    end

    # A PSL file: its optional header and every row, in order.
    #
    # ```
    # report = Bio::Blat::Report.new(File.read("hits.psl"))
    # report.psl_version  # => "3"
    # report.queries.keys # => query names, in order of appearance
    # ```
    class Report
      # The `psLayout version`, or `nil` without a header.
      getter psl_version : String?
      # The column titles of the header, joined from its two title lines,
      # or `nil` without a header.
      getter columns : Array(String)?
      getter hits : Slice(Hit)

      def initialize(input : String | IO)
        text = ReportText.read(input, "PSL")
        text.skip_blank
        if (line = text.peek) && !line[0]?.try(&.ascii_number?)
          read_header(text)
        end
        hits = [] of Hit
        while line = text.gets
          next if line.blank?
          hits << Report.parse_hit(text, line)
        end
        @hits = Bio.read_only(hits)
      end

      # Reads the file at *path*.
      def self.open(path : Path | String) : self
        File.open(path, "rb") { |file| new(file) }
      end

      # The hits grouped by query name, in order of first appearance.
      def queries : Hash(String, Array(Hit))
        groups = {} of String => Array(Hit)
        @hits.each { |hit| (groups[hit.query.name] ||= [] of Hit) << hit }
        groups
      end

      def each_hit(& : Hit ->) : Nil
        @hits.each { |hit| yield hit }
      end

      private def read_header(text : ReportText) : Nil
        line = text.gets || return
        match = line.match(/\ApsLayout version (\S+)/) || raise text.error("Expected a psLayout header or a PSL row")
        @psl_version = match[1]
        titles = [] of Array(String)
        loop do
          line = text.gets || raise text.error("PSL header without its dashed line", text.size - 1)
          break if line.matches?(/\A-+\s*\z/)
          titles << line.split('\t').map(&.strip) unless line.blank?
        end
        width = titles.max_of?(&.size) || 0
        @columns = (0...width).map do |index|
          titles.compact_map(&.[index]?.presence).reduce("") do |name, part|
            name.ends_with?('-') ? name.rchop + part : (name.empty? ? part : "#{name} #{part}")
          end
        end
      end

      # :nodoc:
      def self.parse_hit(text : ReportText, line : String) : Hit
        fields = line.split('\t')
        fields.pop if fields.size.in?(22, 24) && fields.last.empty?
        unless fields.size.in?(21, 23)
          raise text.error("PSL row has #{fields.size} columns, not 21 (psl) or 23 (pslx)")
        end
        num = ->(index : Int32, what : String) do
          value = fields[index].strip
          raise text.error("Invalid #{what} #{value.inspect}") unless value.matches?(/\A\d+\z/)
          value.to_i64? || raise text.error("Invalid #{what} #{value.inspect}")
        end
        list = ->(index : Int32, what : String) do
          fields[index].rchop(',').split(',').map do |value|
            raise text.error("Invalid #{what} #{value.inspect}") unless value.matches?(/\A\d+\z/)
            value.to_i64
          end
        end
        strand = fields[8]
        unless strand.in?("+", "-", "++", "+-", "-+", "--")
          raise text.error("Invalid strand #{strand.inspect}")
        end
        count = num.call(17, "block count").to_i
        sizes = list.call(18, "block size")
        q_starts = list.call(19, "query start")
        t_starts = list.call(20, "target start")
        unless sizes.size == count && q_starts.size == count && t_starts.size == count
          raise text.error("blockCount is #{count}, but the block lists have #{sizes.size}, #{q_starts.size}, and #{t_starts.size} entries")
        end
        q_seqs = t_seqs = nil
        if fields.size == 23
          q_seqs = fields[21].rchop(',').split(',')
          t_seqs = fields[22].rchop(',').split(',')
          unless q_seqs.size == count && t_seqs.size == count
            raise text.error("pslx sequence lists do not have #{count} entries")
          end
        end
        q_size, q_start, q_end = num.call(10, "query size"), num.call(11, "query start"), num.call(12, "query end")
        t_size, t_start, t_end = num.call(14, "target size"), num.call(15, "target start"), num.call(16, "target end")
        raise text.error("Query region #{q_start}-#{q_end} outside 0-#{q_size}") unless 0 <= q_start <= q_end <= q_size
        raise text.error("Target region #{t_start}-#{t_end} outside 0-#{t_size}") unless 0 <= t_start <= t_end <= t_size
        q_gap_bases, t_gap_bases = num.call(5, "query gap bases"), num.call(7, "target gap bases")
        total = sizes.sum
        q_unit = unit(text, q_end - q_start - q_gap_bases, total, "query")
        t_unit = unit(text, t_end - t_start - t_gap_bases, total, "target")
        query = SeqDesc.new(num.call(4, "query gap count").to_i, q_gap_bases, fields[9], q_size, q_start, q_end,
          q_starts, q_seqs)
        target = SeqDesc.new(num.call(6, "target gap count").to_i, t_gap_bases, fields[13], t_size, t_start, t_end,
          t_starts, t_seqs)
        q_reverse = strand[0] == '-'
        t_reverse = strand[1]? == '-'
        blocks = (0...count).map do |index|
          size = sizes[index]
          q_span = block_span(text, q_starts[index], size * q_unit, q_size, q_reverse, q_start, q_end, "query")
          t_span = block_span(text, t_starts[index], size * t_unit, t_size, t_reverse, t_start, t_end, "target")
          Block.new(size, q_starts[index], t_starts[index], q_span, t_span, q_seqs.try(&.[index]), t_seqs.try(&.[index]))
        end
        Hit.new(num.call(0, "match count"), num.call(1, "mismatch count"), num.call(2, "repeat match count"),
          num.call(3, "N count"), strand, query, target, sizes, blocks, q_unit, t_unit)
      end

      private def self.unit(text : ReportText, span : Int64, total : Int64, side : String) : Int32
        return 1 if span == total
        return 3 if span == 3 * total
        raise text.error("The #{side} span less its inserts (#{span}) is neither the block sizes' sum (#{total}) nor three times it")
      end

      private def self.block_span(text : ReportText, start : Int64, length : Int64, size : Int64, reverse : Bool,
                                  region_start : Int64, region_end : Int64, side : String) : Bio::Span
        stop = start + length
        raise text.error("#{side.capitalize} block #{start}-#{stop} outside 0-#{size}") if stop > size
        forward_start, forward_stop = reverse ? {size - stop, size - start} : {start, stop}
        unless region_start <= forward_start && forward_stop <= region_end
          raise text.error("#{side.capitalize} block #{forward_start}-#{forward_stop} outside the aligned region #{region_start}-#{region_end}")
        end
        Bio::Span.new(forward_start, forward_stop, strand: reverse ? Bio::Strand::Reverse : Bio::Strand::Forward)
      end
    end
  end
end
