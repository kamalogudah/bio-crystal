require "./errors"
require "./coordinates"

module Bio
  # BED3 through BED12 text records. Coordinates are zero-based half-open.
  module BED
    struct Record
      getter chrom : String
      getter span : Bio::Span
      getter name : String?
      getter score : String?
      getter strand : Bio::Strand?
      getter thick_start : Int64?
      getter thick_end : Int64?
      getter item_rgb : String?
      getter block_sizes : Array(Int64)
      getter block_starts : Array(Int64)
      getter extra : Array(String)

      def initialize(@chrom, @span, @name = nil, @score = nil, @strand = nil,
                     @thick_start = nil, @thick_end = nil, @item_rgb = nil,
                     @block_sizes = [] of Int64, @block_starts = [] of Int64,
                     @extra = [] of String)
      end

      def self.parse(line : String, *, line_number : Int64 = 1_i64) : Record
        fields = line.chomp.split('\t')
        unless 3 <= fields.size <= 12
          raise ParseError.new("BED record must have 3 to 12 fields", format: "BED", line_number: line_number)
        end
        begin
          start = fields[1].to_i64
          stop = fields[2].to_i64
          strand = fields.size >= 6 ? Bio::Strand.from_symbol(fields[5][0]) : nil
          sizes = fields.size >= 11 ? int_list(fields[10]) : [] of Int64
          starts = fields.size >= 12 ? int_list(fields[11]) : [] of Int64
          if fields.size >= 12 && (sizes.size != starts.size || sizes.any? { |size| size <= 0 })
            raise ArgumentError.new("block arrays differ in length or contain an empty block")
          end
          Record.new(fields[0], Bio::Span.new(start, stop, strand: strand || Bio::Strand::Forward),
            fields[3]?, fields[4]?, strand,
            fields.size >= 7 ? fields[6].to_i64 : nil,
            fields.size >= 8 ? fields[7].to_i64 : nil,
            fields[8]?, sizes, starts)
        rescue ex : ArgumentError
          raise ParseError.new("Invalid BED record: #{ex.message}", format: "BED", line_number: line_number)
        end
      end

      private def self.int_list(value : String) : Array(Int64)
        value.rstrip(',').split(',').reject(&.empty?).map(&.to_i64)
      end

      def write(io : IO) : Nil
        fields = [@chrom, @span.start.to_s, @span.stop.to_s]
        fields << (@name || ".") if @name
        fields << (@score || "0") if @score
        fields << (@strand.try(&.symbol.to_s) || ".") if @strand
        fields << @thick_start.to_s if @thick_start
        fields << @thick_end.to_s if @thick_end
        fields << (@item_rgb || "0") if @item_rgb
        fields << @block_sizes.size.to_s if !@block_sizes.empty?
        fields << @block_sizes.join(',') + ',' if !@block_sizes.empty?
        fields << @block_starts.join(',') + ',' if !@block_starts.empty?
        fields.concat(@extra)
        io << fields.join('\t')
      end
    end

    class Reader
      include Iterator(Record)

      def initialize(@io : IO)
        @line_number = 0_i64
      end

      def next : Record | Iterator::Stop
        while line = @io.gets
          @line_number += 1
          next if line.strip.empty? || line.starts_with?("track ") || line.starts_with?("browser ") || line.starts_with?('#')
          return Record.parse(line, line_number: @line_number)
        end
        stop
      end
    end

    class Writer
      def initialize(@io : IO); end

      def write(record : Record) : Nil
        record.write(@io)
        @io << '\n'
      end
    end
  end
end
