require "../errors"
require "../io/report_text"
require "./format"

module Bio
  class Alignment
    # Stockholm 1.0 multiple alignment. Interleaved sequence fragments are
    # joined by identifier; GF, GS, GC and GR annotations are retained.
    class StockholmFormat
      getter alignment : Alignment
      getter gf : Array({String, String})
      getter gs : Array({String, String, String})
      getter gc : Array({String, String})
      getter gr : Array({String, String, String})

      def initialize(input : String | IO)
        rows = [] of {String, String}
        fragments = Hash(String, String).new
        @gf = [] of {String, String}
        @gs = [] of {String, String, String}
        @gc = [] of {String, String}
        @gr = [] of {String, String, String}
        text = ReportText.read(input, "Stockholm")
        started = false
        ended = false
        text.lines.each_with_index do |line, index|
          line_no = index + 1
          s = line.strip
          next if s.empty?
          if !started
            raise ParseError.new("Expected # STOCKHOLM 1.0", format: "Stockholm", line_number: line_no) unless s == "# STOCKHOLM 1.0"
            started = true
            next
          end
          if s == "//"
            ended = true
            next
          end
          raise ParseError.new("Content after //", format: "Stockholm", line_number: line_no) if ended
          if s.starts_with?("#=GF ")
            fields = s[5..].split(/\s+/, 2)
            @gf << {fields[0], fields[1]? || ""} if fields.size > 0
          elsif s.starts_with?("#=GS ")
            fields = s[5..].split(/\s+/, 3)
            @gs << {fields[0], fields[1], fields[2]? || ""} if fields.size >= 2
          elsif s.starts_with?("#=GC ")
            fields = s[5..].split(/\s+/, 2)
            @gc << {fields[0], fields[1]? || ""} if fields.size > 0
          elsif s.starts_with?("#=GR ")
            fields = s[5..].split(/\s+/, 3)
            @gr << {fields[0], fields[1], fields[2]? || ""} if fields.size >= 2
          elsif s.starts_with?('#')
            next
          end
          next if s.starts_with?("#=")
          fields = s.split(/\s+/, 2)
          raise ParseError.new("Expected sequence identifier and fragment", format: "Stockholm", line_number: line_no) unless fields.size == 2
          id, part = fields
          Alignment.check_residues(part)
          unless fragments.has_key?(id)
            rows << {id, ""}
            fragments[id] = ""
          end
          fragments[id] += part
        end
        raise ParseError.new("Missing // terminator", format: "Stockholm") unless ended
        raise ParseError.new("No sequence rows", format: "Stockholm") if rows.empty?
        @alignment = Alignment.new(rows.map { |id, _| {id, fragments[id]} })
      end

      def self.open(path : Path | String) : self
        File.open(path, "rb") { |io| new(io) }
      end

      def write(io : IO) : Nil
        io << "# STOCKHOLM 1.0\n"
        @gf.each { |key, value| io << "#=GF " << key << ' ' << value << '\n' }
        @gs.each { |name, key, value| io << "#=GS " << name << ' ' << key << ' ' << value << '\n' }
        @alignment.each { |row| io << row.name << ' ' << row.seq << '\n' }
        @gc.each { |key, value| io << "#=GC " << key << ' ' << value << '\n' }
        @gr.each { |name, key, value| io << "#=GR " << name << ' ' << key << ' ' << value << '\n' }
        io << "//\n"
      end

      def to_s : String
        String.build { |io| write(io) }
      end
    end
  end
end
