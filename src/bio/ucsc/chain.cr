require "../errors"
require "../coordinates"

module Bio::UCSC
  # A UCSC chain block. Target/query spans use forward, zero-based
  # half-open coordinates; strand records the chain orientation.
  struct ChainBlock
    getter target_span : Bio::Span
    getter query_span : Bio::Span
    getter score : Int64
    getter id : String
    getter raw : Array(String)

    def initialize(@target_span, @query_span, @score, @id, @raw)
    end
  end

  class ChainReader
    include Iterator(ChainBlock)

    def initialize(@io : IO)
      @line_number = 0_i64
      @lines = [] of String
    end

    def next : ChainBlock | Iterator::Stop
      header = nil.as(Array(String)?)
      while line = @io.gets
        @line_number += 1
        s = line.strip
        next if s.empty?
        if s.starts_with?("chain ")
          return build(header.not_nil!, @lines) if header
          header = s.split(/\s+/)
          @lines = [] of String
        elsif header
          @lines << s
          return build(header.not_nil!, @lines) if s.split(/\s+/).size == 1
        else
          raise ParseError.new("Expected chain header", format: "UCSC chain", line_number: @line_number)
        end
      end
      header ? build(header, @lines) : stop
    end

    private def build(h : Array(String), rows : Array(String)) : ChainBlock
      raise ParseError.new("Malformed chain header", format: "UCSC chain", line_number: @line_number) unless h.size == 13 && rows.size > 0
      begin
        score = h[1].to_i64
        tsize, tstart, tend = h[3].to_i64, h[5].to_i64, h[6].to_i64
        qsize, qstart, qend = h[8].to_i64, h[10].to_i64, h[11].to_i64
        ts = h[4] == "+" ? Bio::Strand::Forward : Bio::Strand::Reverse
        qs = h[9] == "+" ? Bio::Strand::Forward : Bio::Strand::Reverse
        raise ArgumentError.new("invalid strand") unless %w[+ -].includes?(h[4]) && %w[+ -].includes?(h[9])
        raise ArgumentError.new("invalid chain bounds") unless tstart <= tend <= tsize && qstart <= qend <= qsize
        first = rows[0].split(/\s+/)
        raise ArgumentError.new("missing first block size") unless first.size >= 1
        size = first[0].to_i64
        target = forward_span(tstart, size, tsize, ts)
        query = forward_span(qstart, size, qsize, qs)
        ChainBlock.new(Bio::Span.new(target[0], target[1], strand: ts), Bio::Span.new(query[0], query[1], strand: qs), score, h[12], ["chain " + h[1..].join(' ')] + rows)
      rescue ex : ArgumentError
        raise ParseError.new("Invalid chain record: #{ex.message}", format: "UCSC chain", line_number: @line_number)
      end
    end

    private def forward_span(start : Int64, size : Int64, source_size : Int64, strand : Bio::Strand) : {Int64, Int64}
      strand.reverse? ? {source_size - start - size, source_size - start} : {start, start + size}
    end
  end

  class ChainWriter
    def initialize(@io : IO); end

    def write(block : ChainBlock) : Nil
      block.raw.each { |line| @io << line << '\n' }
    end
  end
end
