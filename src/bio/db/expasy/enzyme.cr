require "../../errors"

module Bio::ExPASy
  # One entry of the ExPASy ENZYME nomenclature database (`enzyme.dat` or
  # `https://enzyme.expasy.org/EC/<id>.txt`).
  #
  # ```
  # entry = Bio::ExPASy::Enzyme.parse(File.read("enzyme_1.1.1.27.txt"))
  # entry.id                 # => "1.1.1.27"
  # entry.description        # => "L-lactate dehydrogenase."
  # entry.catalytic_activity # => ["(S)-lactate + NAD(+) = pyruvate + NADH + H(+)."]
  # entry.swissprot_refs.first # => SwissProtRef(accession: ..., entry_name: ...)
  # ```
  #
  # Entries use EMBL-style two-letter line codes (`ID`, `DE`, `AN`, `CA`, `CF`,
  # `CC`, `PR`, `DR`) and terminate at `//`.
  class Enzyme
    FORMAT_NAME = "ExPASy ENZYME"

    # A Swiss-Prot cross-reference from a `DR` line.
    record SwissProtRef, accession : String, entry_name : String

    getter id : String
    getter description : String
    getter alternative_names : Array(String)
    getter catalytic_activity : Array(String)
    getter cofactors : Array(String)
    getter comments : Array(String)
    getter prosite_refs : Array(String)
    getter swissprot_refs : Array(SwissProtRef)

    def initialize(@id : String, @description : String, @alternative_names : Array(String) = [] of String,
                   @catalytic_activity : Array(String) = [] of String,
                   @cofactors : Array(String) = [] of String,
                   @comments : Array(String) = [] of String,
                   @prosite_refs : Array(String) = [] of String,
                   @swissprot_refs : Array(SwissProtRef) = [] of SwissProtRef)
    end

    def entry_id : String
      @id
    end

    def transferred? : Bool
      @description.starts_with?("Transferred entry:")
    end

    def deleted? : Bool
      @description.starts_with?("Deleted entry")
    end

    # Target EC numbers when `#transferred?` is true.
    def transferred_to : Array(String)
      return [] of String unless transferred?
      @description.scan(/\d+\.\d+\.\d+\.\d+/).map(&.[0])
    end

    # Parses one ENZYME entry from *text*. Raises `Bio::ParseError` if the
    # entry is missing an `ID` line or has malformed fields.
    def self.parse(text : String, *, line_number : Int64 = 1_i64) : self
      id : String? = nil
      de_lines = [] of String
      an_lines = [] of String
      ca_lines = [] of String
      cf_lines = [] of String
      cc_lines = [] of String
      pr_lines = [] of String
      dr_lines = [] of String

      text.each_line.with_index(line_number) do |raw_line, lineno|
        line = raw_line.chomp('\r')
        next if line.blank?
        break if line.rstrip == "//"
        next if line.starts_with?("CC   ----") || line.starts_with?("CC   Copyright") || line.starts_with?("CC   Distributed")

        unless line.size >= 5 && line[2, 3] == "   "
          raise ParseError.new("Malformed ENZYME line: #{line.inspect}", format: FORMAT_NAME, line_number: lineno, entry_id: id)
        end
        code = line[0, 2]
        value = line[5..].rstrip

        case code
        when "ID"
          raise ParseError.new("Duplicate ID line in ENZYME entry", format: FORMAT_NAME, line_number: lineno, entry_id: id) if id
          id = value.strip
        when "DE" then de_lines << value
        when "AN" then an_lines << value
        when "CA" then ca_lines << value
        when "CF" then cf_lines << value
        when "CC" then cc_lines << value
        when "PR" then pr_lines << value
        when "DR" then dr_lines << value
        else
          raise ParseError.new("Unknown ENZYME line code #{code.inspect}", format: FORMAT_NAME, line_number: lineno, entry_id: id)
        end
      end

      ec_id = id || raise ParseError.new("Missing ID line in ENZYME entry", format: FORMAT_NAME, line_number: line_number)
      unless ec_id.matches?(/\A\d+\.\d+\.\d+\.(?:\d+|n\d+|-)\z/)
        raise ParseError.new("Invalid EC number #{ec_id.inspect}", format: FORMAT_NAME, line_number: line_number, entry_id: ec_id)
      end

      description = de_lines.join(' ')
      alt_names = join_sentences(an_lines)
      catalytic = parse_numbered_or_joined(ca_lines)
      cofactors = join_sentences(cf_lines)
      comments = parse_comments(cc_lines)
      prosite = parse_prosite_refs(pr_lines)
      swissprot = parse_dr(dr_lines, ec_id, line_number)

      new(ec_id, description, alt_names, catalytic, cofactors, comments, prosite, swissprot)
    end

    # Parses all entries in *text* (such as `enzyme.dat`), skipping any
    # `CC`-only copyright header block.
    def self.parse_all(text : String) : Array(self)
      Reader.new(IO::Memory.new(text)).to_a
    end

    private def self.join_sentences(lines : Array(String)) : Array(String)
      return [] of String if lines.empty?
      items = [] of String
      current = String::Builder.new
      lines.each do |line|
        current << ' ' unless current.empty?
        current << line
        if line.ends_with?('.')
          items << current.to_s
          current = String::Builder.new
        end
      end
      items << current.to_s unless current.empty?
      items
    end

    private def self.parse_numbered_or_joined(lines : Array(String)) : Array(String)
      return [] of String if lines.empty?
      if lines.any?(&.matches?(/\A\(\d+\)\s+/))
        items = [] of String
        current = String::Builder.new
        lines.each do |line|
          if line.matches?(/\A\(\d+\)\s+/) && !current.empty?
            items << current.to_s
            current = String::Builder.new
          elsif !current.empty?
            current << ' '
          end
          current << line
        end
        items << current.to_s unless current.empty?
        items
      else
        join_sentences(lines)
      end
    end

    private def self.parse_comments(lines : Array(String)) : Array(String)
      return [] of String if lines.empty?
      blocks = [] of String
      current = String::Builder.new
      lines.each do |line|
        if line.starts_with?("-!- ")
          blocks << current.to_s unless current.empty?
          current = String::Builder.new
          current << line[4..].strip
        else
          current << ' ' unless current.empty?
          current << line.strip
        end
      end
      blocks << current.to_s unless current.empty?
      blocks
    end

    private def self.parse_prosite_refs(lines : Array(String)) : Array(String)
      refs = [] of String
      lines.each do |line|
        line.scan(/PROSITE;\s*([A-Za-z0-9_]+);/) do |match|
          refs << match[1]
        end
      end
      refs
    end

    private def self.parse_dr(lines : Array(String), entry_id : String, line_number : Int64) : Array(SwissProtRef)
      refs = [] of SwissProtRef
      lines.each do |line|
        line.split(';').each do |part|
          chunk = part.strip
          next if chunk.empty?
          acc, sep, name = chunk.partition(',')
          if sep.empty? || acc.strip.empty? || name.strip.empty?
            raise ParseError.new("Malformed ENZYME DR reference: #{chunk.inspect}", format: FORMAT_NAME,
              line_number: line_number, entry_id: entry_id)
          end
          refs << SwissProtRef.new(acc.strip, name.strip)
        end
      end
      refs
    end

    # Streams ENZYME entries from an `IO` (such as `enzyme.dat`), skipping
    # leading `CC`-only header blocks.
    class Reader
      include Iterator(Enzyme)

      @line_number = 0_i64

      def initialize(@io : IO)
      end

      def self.open(path : Path | String, & : self -> T) : T forall T
        File.open(path) { |file| yield new(file) }
      end

      def next : Enzyme | Iterator::Stop
        loop do
          buffer = String::Builder.new
          start_line : Int64? = nil
          has_id = false
          saw_any = false

          while line = @io.gets(chomp: false)
            @line_number += 1
            stripped = line.rstrip
            if stripped == "//"
              break if saw_any
              next
            end
            next if stripped.empty? && !saw_any
            start_line ||= @line_number
            saw_any = true
            has_id = true if line.starts_with?("ID   ")
            buffer << line
          end

          return stop unless saw_any
          # Skip CC-only header blocks in enzyme.dat.
          next unless has_id || buffer.to_s.each_line.any? { |l| !l.starts_with?("CC") && !l.blank? }
          return Enzyme.parse(buffer.to_s, line_number: start_line || 1_i64)
        end
      end
    end
  end
end
