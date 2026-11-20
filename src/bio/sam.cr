require "./errors"
require "./coordinates"

module Bio
  # SAM records with streaming input and lossless field round trips. SAM POS
  # is converted from one-based coordinates to a zero-based half-open span.
  module SAM
    struct Record
      getter fields : Array(String)

      def initialize(@fields : Array(String))
        raise ArgumentError.new("SAM records need at least 11 fields") if @fields.size < 11
      end

      def qname : String
        @fields[0]
      end

      def flag : UInt16
        @fields[1].to_u16
      end

      def rname : String
        @fields[2]
      end

      def pos : Int64
        @fields[3].to_i64
      end

      def mapq : UInt8
        @fields[4].to_u8
      end

      def cigar : String
        @fields[5]
      end

      def sequence : String?
        @fields[9] == "*" ? nil : @fields[9]
      end

      def unmapped? : Bool
        (flag & 0x4_u16) != 0 || pos == 0
      end

      def reference_span : Bio::Span?
        return nil if unmapped?
        length = 0_i64
        cigar.scan(/(\d+)([MIDNSHP=X])/) do |match|
          length += match[1].to_i64 if "MDN=X".includes?(match[2])
        end
        Bio::Span.from_one_based(pos, pos + length - 1)
      end

      def to_s(io : IO) : Nil
        io << @fields.join('\t')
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
          next if line.starts_with?('@') || line.strip.empty?
          fields = line.chomp.split('\t')
          unless fields.size >= 11 && fields[1]?.try(&.to_u16?) && fields[3]?.try(&.to_i64?) && fields[4]?.try(&.to_u8?)
            raise ParseError.new("Malformed SAM alignment row", format: "SAM", line_number: @line_number)
          end
          if fields[5] != "*" && fields[5].scan(/\d+[MIDNSHP=X]/).join != fields[5]
            raise ParseError.new("Malformed CIGAR", format: "SAM", line_number: @line_number, entry_id: fields[0])
          end
          return Record.new(fields)
        end
        stop
      end
    end

    class Writer
      def initialize(@io : IO)
      end

      def write(record : Record) : Nil
        record.to_s(@io)
        @io << '\n'
      end
    end
  end
end
