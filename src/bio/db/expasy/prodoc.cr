require "../../errors"

module Bio::ExPASy
  # One documentation entry of PROSITE (`prosite.doc` / `PDOCxxxxx.txt`).
  #
  # ```
  # doc = Bio::ExPASy::Prodoc.parse(File.read("prodoc_demo.doc"))
  # doc.accession    # => "PDOC99001"
  # doc.prosite_refs # => [PrositeRef(accession: "PS99001", name: "DEMO_SITE"), ...]
  # doc.references   # => [Reference(number: 1, ...), ...]
  # ```
  class Prodoc
    FORMAT_NAME = "ExPASy PRODOC"

    record PrositeRef, accession : String, name : String
    record Reference, number : Int32, authors : String, title : String?, citation : String,
      pubmed : String? = nil, doi : String? = nil

    getter accession : String
    getter prosite_refs : Array(PrositeRef)
    getter text : String
    getter references : Array(Reference)

    def initialize(@accession : String, @prosite_refs : Array(PrositeRef), @text : String,
                   @references : Array(Reference) = [] of Reference)
    end

    def entry_id : String
      @accession
    end

    # Parses a single PRODOC block (`{PDOC...} ... {BEGIN} ... {END}`).
    def self.parse(text : String, *, line_number : Int64 = 1_i64) : self
      accession : String? = nil
      prosite_refs = [] of PrositeRef
      in_body = false
      ended = false
      body_lines = [] of String

      text.each_line.with_index(line_number) do |raw_line, lineno|
        line = raw_line.chomp('\r')
        stripped = line.strip
        unless in_body
          next if stripped.empty?
          if match = stripped.match(/\A\{(PDOC\d+)\}\z/)
            raise ParseError.new("Duplicate PDOC accession header", format: FORMAT_NAME, line_number: lineno, entry_id: accession) if accession
            accession = match[1]
          elsif match = stripped.match(/\A\{(PS\d+);\s*([^}]+)\}\z/)
            prosite_refs << PrositeRef.new(match[1], match[2].strip)
          elsif stripped == "{BEGIN}"
            in_body = true
          elsif stripped.starts_with?('{') && stripped.ends_with?('}')
            # Other brace-delimited header tags (e.g. PRU rules).
            next
          else
            raise ParseError.new("Unexpected line before {BEGIN}: #{line.inspect}", format: FORMAT_NAME, line_number: lineno, entry_id: accession)
          end
        else
          if stripped == "{END}"
            ended = true
            break
          end
          body_lines << line
        end
      end

      acc = accession || raise ParseError.new("Missing {PDOC...} accession in PRODOC entry", format: FORMAT_NAME, line_number: line_number)
      raise ParseError.new("Missing {BEGIN} marker in PRODOC entry", format: FORMAT_NAME, line_number: line_number, entry_id: acc) unless in_body
      raise ParseError.new("Missing {END} marker in PRODOC entry", format: FORMAT_NAME, line_number: line_number, entry_id: acc) unless ended

      full_text = body_lines.join('\n')
      references = parse_references(body_lines)
      new(acc, prosite_refs, full_text, references)
    end

    # Parses all PRODOC entries from *text*.
    def self.parse_all(text : String) : Array(self)
      Reader.new(IO::Memory.new(text)).to_a
    end

    private def self.parse_references(lines : Array(String)) : Array(Reference)
      refs = [] of Reference
      blocks = [] of {Int32, Array(String)}
      current_num : Int32? = nil
      current_lines = [] of String

      lines.each do |line|
        if match = line.match(/\A\[\s*(\d+)\]\s*(.*)\z/)
          if num = current_num
            blocks << {num, current_lines}
          end
          current_num = match[1].to_i
          current_lines = [match[2].strip]
        elsif current_num
          if line.strip.empty?
            blocks << {current_num, current_lines}
            current_num = nil
            current_lines = [] of String
          elsif line.starts_with?("     ") || line.starts_with?("\t")
            current_lines << line.strip
          else
            blocks << {current_num, current_lines}
            current_num = nil
            current_lines = [] of String
          end
        end
      end
      if num = current_num
        blocks << {num, current_lines}
      end

      blocks.each do |num, ref_lines|
        joined = ref_lines.join(' ')
        pubmed = joined.match(/PubMed=(\d+)/).try(&.[1])
        doi = joined.match(/DOI=([^\s;]+)/).try(&.[1])

        authors = ref_lines[0]? || ""
        title : String? = nil
        citation_parts = [] of String

        if quote_match = joined.match(/"([^"]+)"/)
          title = quote_match[1]
          before = joined[0...quote_match.begin(0)].strip
          after = joined[quote_match.end(0)..].strip
          authors = before unless before.empty?
          citation_parts << after unless after.empty?
        elsif ref_lines.size > 1
          citation_parts.concat(ref_lines[1..])
        end

        refs << Reference.new(num, authors, title, citation_parts.join(' ').strip, pubmed, doi)
      end
      refs
    end

    # Streams PRODOC entries from an `IO` (such as `prosite.doc`).
    class Reader
      include Iterator(Prodoc)

      @line_number = 0_i64

      def initialize(@io : IO)
      end

      def self.open(path : Path | String, & : self -> T) : T forall T
        File.open(path) { |file| yield new(file) }
      end

      def next : Prodoc | Iterator::Stop
        buffer = String::Builder.new
        start_line : Int64? = nil
        saw_any = false

        while line = @io.gets(chomp: false)
          @line_number += 1
          stripped = line.strip
          next if stripped.empty? && !saw_any
          start_line ||= @line_number
          saw_any = true
          buffer << line
          break if stripped == "{END}"
        end

        return stop unless saw_any
        Prodoc.parse(buffer.to_s, line_number: start_line || 1_i64)
      end
    end
  end
end
