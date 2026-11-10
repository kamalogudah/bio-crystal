require "./errors"
require "./coordinates"
require "./read_only"
require "./io/report_text"

module Bio
  # NCBI Spidey mRNA-to-genome alignment reports (default `-p 0` and
  # `-p 1` output). Spidey is no longer distributed by NCBI; this is a
  # parser for saved reports.
  #
  # ```
  # report = Bio::Spidey::Report.parse(File.read("spidey.txt")).first
  # hit = report.hits.first
  # {hit.strand, hit.number_of_exons, hit.percent_identity} # => {"plus", 2, 98.0}
  # exon = hit.exons.first
  # {exon.genomic.from, exon.genomic.to, exon.mrna.from, exon.mrna.to} # => {101, 140, 1, 40}
  # ```
  #
  # The mRNA is the query and the genomic sequence the target, as in
  # BioRuby. See `Report` for the layout read.
  module Spidey
    # The `Genomic:` or `mRNA:` line: identifier, definition, and length.
    class SeqDesc
      getter entry_id : String
      getter definition : String
      getter len : Int64

      def initialize(@entry_id, @definition, @len)
      end

      # Parses `Genomic: id definition, 600 bp`. Returns `nil` if it does
      # not parse.
      def self.parse(line : String) : SeqDesc?
        match = line.match(/\A(?:Genomic|mRNA):\s*(\S+)\s*(.*?),\s*(\d+)\s*bp\s*\z/) || return
        new(match[1], "#{match[1]} #{match[2]}".strip, match[3].to_i64)
      end
    end

    # A genomic or mRNA interval and its aligned text. `from` and `to` are
    # one-based and inclusive, as Spidey writes them; on the minus strand
    # genomic `from > to`. They are `nil` for the open end of an intron
    # flank.
    record Segment, from : Int64?, to : Int64?, seq : String do
      # The interval as a forward-strand `Bio::Span`, `Strand::Reverse` when
      # `from > to`; `nil` with an open end.
      def span : Bio::Span?
        from, to = @from, @to
        return unless from && to
        from > to ? Bio::Span.from_one_based(to, from, strand: Bio::Strand::Reverse) : Bio::Span.from_one_based(from, to)
      end
    end

    # An exon, or the intron bases Spidey prints on either side of one.
    class SegmentPair
      enum Kind
        Exon
        Intron
      end

      getter kind : Kind
      getter genomic : Segment
      getter mrna : Segment
      # The match line (`|` for identities), empty without an alignment.
      getter midline : String
      # The translation line under the mRNA, empty without one.
      getter aaseqline : String
      # Exon statistics from the summary; `nil` for introns.
      getter percent_identity : Float64?
      getter mismatches : Int32?
      getter gaps : Int32?
      # Whether the exon's donor and acceptor splice sites are consensus
      # sites (`splice site (d  a): 1  0`).
      getter splice_donor : Bool?
      getter splice_acceptor : Bool?

      def initialize(@kind, @genomic, @mrna, @midline = "", @aaseqline = "", @percent_identity = nil,
                     @mismatches = nil, @gaps = nil, @splice_donor = nil, @splice_acceptor = nil)
      end

      def exon? : Bool
        @kind.exon?
      end

      def query_from : Int64?
        @mrna.from
      end

      def query_to : Int64?
        @mrna.to
      end

      def hit_from : Int64?
        @genomic.from
      end

      def hit_to : Int64?
        @genomic.to
      end

      def qseq : String
        @mrna.seq
      end

      def hseq : String
        @genomic.seq
      end

      def align_len : Int32
        @midline.size
      end
    end

    # The alignment of the mRNA with the genomic sequence.
    class Hit
      getter genomic : SeqDesc
      getter mrna : SeqDesc
      # `"plus"` or `"minus"`, or `nil` if the report gives no strand.
      getter strand : String?
      getter number_of_exons : Int32?
      getter number_of_splice_sites : Int32?
      # `overall percent identity`.
      getter percent_identity : Float64?
      getter mrna_coverage : Float64?
      # `"neither"`, `"left"`, `"right"`, or `"both"`, as written.
      getter missing_mrna_ends : String?
      getter exons : Slice(SegmentPair)
      getter introns : Slice(SegmentPair)
      getter segmentpairs : Slice(SegmentPair)

      def initialize(@genomic, @mrna, @strand, @complement : Bool, @number_of_exons, @number_of_splice_sites,
                     @percent_identity, @mrna_coverage, @missing_mrna_ends, segmentpairs : Array(SegmentPair))
        @segmentpairs = Bio.read_only(segmentpairs)
        @exons = Bio.read_only(segmentpairs.select(&.exon?))
        @introns = Bio.read_only(segmentpairs.reject(&.exon?))
      end

      # Returns `true` if the strand line says `Reverse complement`.
      def complement? : Bool
        @complement
      end

      def query_id : String
        @mrna.entry_id
      end

      def query_def : String
        @mrna.definition
      end

      def query_len : Int64
        @mrna.len
      end

      def target_id : String
        @genomic.entry_id
      end

      def target_def : String
        @genomic.definition
      end

      def target_len : Int64
        @genomic.len
      end

      def hsps : Slice(SegmentPair)
        @exons
      end

      def each(& : SegmentPair ->) : Nil
        @exons.each { |exon| yield exon }
      end
    end

    # One Spidey run: the `--SPIDEY version` line, the summary, and the
    # alignment of each exon.
    #
    # The summary is the first paragraph: `Genomic:` and `mRNA:` lines,
    # `Strand:`, `Number of exons:`, one line per exon (`Exon 1: 101-140
    # (gen)  1-40 (mRNA)  id 100.0%  mismatches 0  gaps 0  splice site (d
    # a): 1  0`, with `Exon 1(-):` on the minus strand), `Number of splice
    # sites:`, `mRNA coverage:`, `overall percent identity:`, and `Missing
    # mRNA ends:`; or `No alignment found.`. Then, for each exon, a `Exon
    # N:` (or `Genomic:`) heading and blocks of four rows: genomic,
    # matches, mRNA, and translation. Where the mRNA row is blank at either
    # end of an exon's rows, the genomic bases there are intron flanks; they
    # become `Intron` segment pairs next to the exon.
    #
    # Raises `Bio::ParseError` (format `Spidey`) for a report without the
    # `Genomic:` and `mRNA:` lines, a malformed exon line, a number of exon
    # lines other than `Number of exons:`, or more exon alignments than
    # exons.
    class Report
      # The version line, as `"--SPIDEY version 1.40--"`, or `nil`.
      getter version : String?
      # The alignment of every trial, including a failed one.
      getter all_hits : Slice(Hit)
      # The hit, or none when Spidey found no alignment.
      getter hits : Slice(Hit)

      private EXON = /\AExon\s*(\d+)(\(-\))?:\s*(\d+)-(\d+)\s*\(gen\)\s+(\d+)-(\d+)\s*\(mRNA\)\s+id\s*([\d.]+)\s*%\s+mismatches\s+(\d+)\s+gaps\s+(\d+)\s+splice site\s*\(d +a\)\s*:\s*(\d+)\s+(\d+)\s*\z/

      def initialize(text : ReportText, start : Int32, finish : Int32)
        lines = text.lines[start...finish]
        index = 0
        if lines[0]?.try(&.starts_with?("--SPIDEY"))
          @version = lines[0].strip
          index = 1
        end
        while index < lines.size && lines[index].blank?
          index += 1
        end
        summary_start = index
        while index < lines.size && !lines[index].blank?
          index += 1
        end
        summary = lines[summary_start...index]
        at = start + summary_start
        genomic = summary.find(&.starts_with?("Genomic:")).try { |line| SeqDesc.parse(line) } ||
                  raise text.error("Spidey report without a Genomic: line", at)
        mrna = summary.find(&.starts_with?("mRNA:")).try { |line| SeqDesc.parse(line) } ||
               raise text.error("Spidey report without an mRNA: line", at)
        field = ->(name : String) { summary.find(&.starts_with?("#{name}:")).try(&.partition(':')[2].strip) }
        strand = field.call("Strand")
        complement = false
        if strand && (match = strand.match(/\A(.*?)\s*Reverse\s+complement\s*\z/))
          strand = match[1]
          complement = true
        end
        exon_lines = [] of {Int32, Regex::MatchData}
        summary.each_with_index do |line, offset|
          next unless line.starts_with?("Exon")
          match = line.match(EXON) || raise text.error("Invalid exon line #{line.inspect}", at + offset)
          exon_lines << {at + offset, match}
        end
        count = field.call("Number of exons").try { |value| text.int(value, "exon count", at) }
        if count && count != exon_lines.size
          raise text.error("Number of exons is #{count}, but #{exon_lines.size} exon lines follow", at)
        end
        percent = ->(name : String) { field.call(name).try { |value| text.float(value.rchop('%').strip, name, at) } }
        aligns = read_alignments(text, lines, index, start)
        if aligns.size > exon_lines.size
          raise text.error("#{aligns.size} exon alignments for #{exon_lines.size} exons", start + index)
        end
        hit = Hit.new(genomic, mrna, strand, complement, count,
          field.call("Number of splice sites").try { |value| text.int(value, "splice site count", at) },
          percent.call("overall percent identity"), percent.call("mRNA coverage"),
          field.call("Missing mRNA ends"), segment_pairs(exon_lines, aligns, strand))
        @all_hits = Bio.read_only([hit])
        failed = summary.last?.try(&.strip) == "No alignment found." || exon_lines.empty?
        @hits = Bio.read_only(failed ? [] of Hit : [hit])
      end

      # Parses every run in *input*; runs start at `--SPIDEY` lines.
      def self.parse(input : String | IO) : Array(Report)
        text = ReportText.read(input, "Spidey")
        starts = (0...text.size).select { |index| text.lines[index].starts_with?("--SPIDEY") }
        first = text.find(0) { |line| !line.blank? }
        raise ParseError.new("Empty Spidey report", format: "Spidey") unless first
        starts.unshift(first) unless starts.first? == first
        starts.map_with_index { |start, index| new(text, start, starts[index + 1]? || text.size) }
      end

      # Reads the report at *path*.
      def self.open(path : Path | String) : Array(Report)
        File.open(path, "rb") { |file| parse(file) }
      end

      # The first trial's hit (Spidey aligns one genomic sequence).
      def hit : Hit
        @all_hits.first
      end

      def mrna : SeqDesc
        hit.mrna
      end

      def query_id : String
        hit.query_id
      end

      def query_def : String
        hit.query_def
      end

      def query_len : Int64
        hit.query_len
      end

      def num_hits : Int32
        @hits.size
      end

      def each_hit(& : Hit ->) : Nil
        @hits.each { |hit| yield hit }
      end

      # One exon's rows joined: `{genomic, midline, mrna, translation}`.
      private alias Rows = {String, String, String, String}

      # The aligned rows after the summary, one entry per `Exon N:` or
      # `Genomic:` heading.
      private def read_alignments(text : ReportText, lines : Array(String), index : Int32, start : Int32) : Array(Rows)
        result = [] of Rows
        current = nil.as(Array(String::Builder)?)
        while index < lines.size
          line = lines[index]
          if line.blank?
            index += 1
          elsif line.matches?(/\A(?:Genomic|Exon\s*\d+[^:]*):/)
            result << finish(current) if current
            current = Array.new(4) { String::Builder.new }
            index += 1
          else
            block = [] of String
            while index < lines.size && !lines[index].blank?
              block << lines[index]
              index += 1
            end
            rows = current || raise text.error("Alignment rows before an exon heading", start + index - block.size)
            raise text.error("Alignment block of #{block.size} rows; expected 3 or 4", start + index - block.size) unless 3 <= block.size <= 4
            width = block[0].size
            4.times { |row| rows[row] << (block[row]? || "").ljust(width)[0, width] }
          end
        end
        result << finish(current) if current
        result
      end

      private def finish(rows : Array(String::Builder)) : Rows
        {rows[0].to_s, rows[1].to_s, rows[2].to_s, rows[3].to_s}
      end

      private def segment_pairs(exon_lines : Array({Int32, Regex::MatchData}), aligns : Array(Rows),
                                strand : String?) : Array(SegmentPair)
        step = strand == "minus" ? -1_i64 : 1_i64
        pairs = [] of SegmentPair
        exon_lines.each_with_index do |(_, match), number|
          genomic, mid, mrna, aa = aligns[number]? || {"", "", "", ""}
          left = mrna.size - mrna.lstrip.size
          right = mrna.size - mrna.rstrip.size
          right = 0 if left == mrna.size
          body = ->(row : String) { row[left, Math.max(row.size - left - right, 0)]? || "" }
          g_from, g_to = match[3].to_i64, match[4].to_i64
          exon = SegmentPair.new(SegmentPair::Kind::Exon, Segment.new(g_from, g_to, body.call(genomic)),
            Segment.new(match[5].to_i64, match[6].to_i64, body.call(mrna)), body.call(mid), body.call(aa),
            match[7].to_f, match[8].to_i, match[9].to_i, match[10] == "1", match[11] == "1")
          if left > 0
            pairs << SegmentPair.new(SegmentPair::Kind::Intron, Segment.new(nil, g_from - step, genomic[0, left]),
              Segment.new(nil, nil, mrna[0, left]), mid[0, left], aa[0, left]? || "")
          end
          pairs << exon
          if right > 0
            pairs << SegmentPair.new(SegmentPair::Kind::Intron, Segment.new(g_to + step, nil, genomic[-right..]),
              Segment.new(nil, nil, mrna[-right..]), mid[-right..]? || "", aa[-right..]? || "")
          end
        end
        pairs
      end
    end
  end
end
