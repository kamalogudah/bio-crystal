require "./errors"
require "./coordinates"

module Bio
  # Multiple Alignment Format text blocks. bigMaf is a binary indexed
  # container and is intentionally handled by external UCSC tooling.
  module MAF
    struct Sequence
      getter source : String
      getter span : Bio::Span
      getter source_size : Int64
      getter text : String

      def initialize(@source, @span, @source_size, @text)
      end

      def self.parse(line : String, line_number : Int64) : Sequence
        f = line.split(/\s+/)
        raise ParseError.new("Malformed MAF sequence row", format: "MAF", line_number: line_number) unless f.size == 7 && f[0] == "s"
        begin
          start, size, source_size = f[2].to_i64, f[3].to_i64, f[5].to_i64
          strand = f[4] == "+" ? Bio::Strand::Forward : f[4] == "-" ? Bio::Strand::Reverse : raise ArgumentError.new("invalid strand")
          raise ArgumentError.new("coordinates outside source") if start < 0 || size < 0 || source_size < start + size
          forward_start = strand.reverse? ? source_size - start - size : start
          Sequence.new(f[1], Bio::Span.new(forward_start, forward_start + size, strand: strand), source_size, f[6])
        rescue ex : ArgumentError
          raise ParseError.new("Invalid MAF sequence row: #{ex.message}", format: "MAF", line_number: line_number)
        end
      end
    end

    struct Block
      getter lines : Array(String)
      getter sequences : Array(Sequence)

      def initialize(@lines, @sequences)
      end

      def write(io : IO) : Nil
        @lines.each { |line| io << line << '\n' }
        io << '\n'
      end
    end

    class Reader
      include Iterator(Block)

      def initialize(@io : IO)
        @line_number = 0_i64
        @pending = [] of String
        @header_seen = false
      end

      def next : Block | Iterator::Stop
        lines = [] of String
        while line = @io.gets
          @line_number += 1
          s = line.chomp
          if !@header_seen
            next if s.empty?
            raise ParseError.new("Expected ##maf version=1", format: "MAF", line_number: @line_number) unless s.starts_with?("##maf version=1")
            @header_seen = true
            next
          end
          next if s.empty? && lines.empty?
          if s.empty? && !lines.empty?
            return build_block(lines)
          end
          lines << s
        end
        return stop if lines.empty?
        build_block(lines)
      end

      private def build_block(lines : Array(String)) : Block
        sequences = [] of Sequence
        lines.each_with_index do |line, index|
          sequences << Sequence.parse(line, @line_number - lines.size + index + 1) if line.starts_with?("s ")
        end
        raise ParseError.new("MAF block has no sequence rows", format: "MAF") if sequences.empty?
        Block.new(lines, sequences)
      end
    end

    class Writer
      def initialize(@io : IO, *, @header : String = "##maf version=1\n")
        @io << @header unless @header.empty?
      end

      def write(block : Block) : Nil
        block.write(@io)
      end
    end
  end
end
