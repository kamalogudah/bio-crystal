require "../errors"
require "../io/report_text"

module Bio
  class Alignment
    # The NEXUS DATA/CHARACTERS matrix subset. Dimensions are checked; other
    # blocks and commands are retained as unsupported syntax and ignored.
    class NexusFormat
      getter alignment : Alignment
      getter datatype : String?

      def initialize(input : String | IO)
        text = ReportText.read(input, "NEXUS")
        unless text.lines.any? { |line| line.strip.upcase == "#NEXUS" }
          raise ParseError.new("Expected #NEXUS header", format: "NEXUS")
        end
        matrix = false
        ntax = nil.as(Int32?)
        nchar = nil.as(Int32?)
        @datatype = nil.as(String?)
        names = [] of String
        seqs = [] of String
        text.lines.each_with_index do |line, index|
          s = line.split("[")[0].strip
          next if s.empty? || s.starts_with?("#NEXUS")
          if !matrix
            if s.upcase.starts_with?("DIMENSIONS")
              ntax = s.match(/(?i)NTAX\s*=\s*(\d+)/).try(&.[1].to_i?)
              nchar = s.match(/(?i)NCHAR\s*=\s*(\d+)/).try(&.[1].to_i?)
            elsif s.upcase.starts_with?("FORMAT")
              @datatype = s.match(/(?i)DATATYPE\s*=\s*([A-Z]+)/).try(&.[1].upcase)
            elsif s.upcase == "MATRIX"
              matrix = true
            end
            next
          end
          break if s == ";"
          fields = s.split(/\s+/, 2)
          raise ParseError.new("Malformed matrix row", format: "NEXUS", line_number: index + 1) unless fields.size == 2
          name = fields[0].strip("\"'")
          if (row = names.index(name))
            seqs[row] += fields[1].gsub(/\s+/, "")
          else
            names << name
            seqs << fields[1].gsub(/\s+/, "")
          end
        end
        raise ParseError.new("Missing MATRIX", format: "NEXUS") unless matrix
        raise ParseError.new("Missing MATRIX terminator", format: "NEXUS") unless text.lines.any? { |line| matrix && line.strip == ";" }
        raise ParseError.new("NTAX does not match matrix", format: "NEXUS") if ntax && ntax != names.size
        raise ParseError.new("NCHAR does not match matrix", format: "NEXUS") if nchar && seqs.any? { |seq| seq.size != nchar }
        @alignment = Alignment.new(names.zip(seqs).map { |name, seq| {name, seq} })
      end

      def write(io : IO) : Nil
        io << "#NEXUS\nBEGIN DATA;\n  DIMENSIONS NTAX=" << @alignment.size << " NCHAR=" << @alignment.length << ";\n"
        io << "  FORMAT DATATYPE=" << (@datatype || "STANDARD") << " GAP=- MISSING=?;\n  MATRIX\n"
        @alignment.each { |row| io << ' ' << row.name << ' ' << row.seq << '\n' }
        io << "  ;\nEND;\n"
      end

      def to_s : String
        String.build { |io| write(io) }
      end
    end
  end
end
