require "../../errors"

module Bio::ExPASy
  # One cell line entry from the ExPASy Cellosaurus database (`cellosaurus.txt`
  # or `https://api.cellosaurus.org/cell-line/<AC>?format=txt`).
  #
  # ```
  # entry = Bio::ExPASy::Cellosaurus.parse(File.read("cellosaurus_CVCL_0001.txt"))
  # entry.id         # => "HEL"
  # entry.accession  # => "CVCL_0001"
  # entry.category   # => "Cancer cell line"
  # entry.sex        # => "Male"
  # entry.species.first # => Species(taxid: "9606", name: "Homo sapiens (Human)")
  # ```
  class Cellosaurus
    FORMAT_NAME = "ExPASy Cellosaurus"

    record XRef, database : String, identifier : String
    record ReferenceId, database : String, identifier : String
    record Disease, vocabulary : String, identifier : String, name : String
    record Species, taxid : String, name : String
    record RelatedCellLine, accession : String, name : String
    record Comment, topic : String, text : String
    record StrProfile, marker : String, value : String
    record DateInfo, created : String?, last_updated : String?, version : Int32?

    getter id : String
    getter accession : String
    getter secondary_accessions : Array(String)
    getter synonyms : Array(String)
    getter cross_references : Array(XRef)
    getter references : Array(ReferenceId)
    getter web_pages : Array(String)
    getter comments : Array(Comment)
    getter str_profiles : Array(StrProfile)
    getter diseases : Array(Disease)
    getter species : Array(Species)
    getter hierarchy : Array(RelatedCellLine)
    getter children : Array(RelatedCellLine)
    getter same_origin : Array(RelatedCellLine)
    getter sex : String?
    getter age : String?
    getter category : String?
    getter date_info : DateInfo?

    def initialize(@id : String, @accession : String,
                   @secondary_accessions : Array(String) = [] of String,
                   @synonyms : Array(String) = [] of String,
                   @cross_references : Array(XRef) = [] of XRef,
                   @references : Array(ReferenceId) = [] of ReferenceId,
                   @web_pages : Array(String) = [] of String,
                   @comments : Array(Comment) = [] of Comment,
                   @str_profiles : Array(StrProfile) = [] of StrProfile,
                   @diseases : Array(Disease) = [] of Disease,
                   @species : Array(Species) = [] of Species,
                   @hierarchy : Array(RelatedCellLine) = [] of RelatedCellLine,
                   @children : Array(RelatedCellLine) = [] of RelatedCellLine,
                   @same_origin : Array(RelatedCellLine) = [] of RelatedCellLine,
                   @sex : String? = nil, @age : String? = nil, @category : String? = nil,
                   @date_info : DateInfo? = nil)
    end

    def entry_id : String
      @accession
    end

    # Parses one Cellosaurus cell line entry from *text* (stopping at the
    # entry's `//` terminator; trailing bibliographic reference blocks from
    # the Cellosaurus API are ignored).
    def self.parse(text : String, *, line_number : Int64 = 1_i64) : self
      id : String? = nil
      ac : String? = nil
      as_list = [] of String
      synonyms = [] of String
      xrefs = [] of XRef
      refs = [] of ReferenceId
      web_pages = [] of String
      comments = [] of Comment
      str_profiles = [] of StrProfile
      diseases = [] of Disease
      species = [] of Species
      hierarchy = [] of RelatedCellLine
      children = [] of RelatedCellLine
      same_origin = [] of RelatedCellLine
      sex : String? = nil
      age : String? = nil
      category : String? = nil
      date_info : DateInfo? = nil

      text.each_line.with_index(line_number) do |raw_line, lineno|
        line = raw_line.chomp('\r')
        next if line.blank?
        break if line.rstrip == "//"

        unless line.size >= 5 && line[2, 3] == "   "
          raise ParseError.new("Malformed Cellosaurus line: #{line.inspect}", format: FORMAT_NAME,
            line_number: lineno, entry_id: ac || id)
        end
        code = line[0, 2]
        value = line[5..].strip

        case code
        when "ID"
          raise ParseError.new("Duplicate ID line in Cellosaurus entry", format: FORMAT_NAME, line_number: lineno, entry_id: id) if id
          id = value
        when "AC"
          raise ParseError.new("Duplicate AC line in Cellosaurus entry", format: FORMAT_NAME, line_number: lineno, entry_id: ac) if ac
          unless value.matches?(/\ACVCL_[A-Za-z0-9]+\z/)
            raise ParseError.new("Invalid Cellosaurus accession #{value.inspect}", format: FORMAT_NAME, line_number: lineno, entry_id: id)
          end
          ac = value
        when "AS"
          value.split(';').each { |tok| s = tok.strip; as_list << s unless s.empty? }
        when "SY"
          value.split(';').each { |tok| s = tok.strip; synonyms << s unless s.empty? }
        when "DR"
          db, sep, ident = value.partition(';')
          if sep.empty? || db.strip.empty? || ident.strip.empty?
            raise ParseError.new("Malformed Cellosaurus DR line: #{value.inspect}", format: FORMAT_NAME, line_number: lineno, entry_id: ac)
          end
          xrefs << XRef.new(db.strip, ident.strip)
        when "RX"
          value.split(';').each do |tok|
            item = tok.strip
            next if item.empty?
            db, sep, ident = item.partition('=')
            if sep.empty? || db.strip.empty? || ident.strip.empty?
              raise ParseError.new("Malformed Cellosaurus RX line: #{value.inspect}", format: FORMAT_NAME, line_number: lineno, entry_id: ac)
            end
            refs << ReferenceId.new(db.strip, ident.strip)
          end
        when "WW"
          web_pages << value
        when "CC"
          topic, sep, body = value.partition(':')
          if sep.empty?
            comments << Comment.new("", value)
          else
            comments << Comment.new(topic.strip, body.strip)
          end
        when "ST"
          marker, sep, val = value.partition(':')
          if sep.empty?
            str_profiles << StrProfile.new("", value)
          else
            str_profiles << StrProfile.new(marker.strip, val.strip)
          end
        when "DI"
          parts = value.split(';', 3).map(&.strip)
          unless parts.size == 3 && !parts[0].empty? && !parts[1].empty?
            raise ParseError.new("Malformed Cellosaurus DI line: #{value.inspect}", format: FORMAT_NAME, line_number: lineno, entry_id: ac)
          end
          diseases << Disease.new(parts[0], parts[1], parts[2])
        when "OX"
          if match = value.match(/\ANCBI_TaxID=([^;]+);\s*!\s*(.+)\z/)
            species << Species.new(match[1].strip, match[2].strip)
          elsif match = value.match(/\ANCBI_TaxID=([^;]+);?/)
            species << Species.new(match[1].strip, "")
          else
            raise ParseError.new("Malformed Cellosaurus OX line: #{value.inspect}", format: FORMAT_NAME, line_number: lineno, entry_id: ac)
          end
        when "HI"
          hierarchy << parse_related(value, lineno, ac)
        when "CH"
          children << parse_related(value, lineno, ac)
        when "OI"
          same_origin << parse_related(value, lineno, ac)
        when "SX"
          sex = value
        when "AG"
          age = value
        when "CA"
          category = value
        when "DT"
          date_info = parse_dt(value)
        else
          # Ignore unknown future line codes only if they are standard 2-letter uppercase?
          # Raise in strict mode to catch malformed files cleanly.
          raise ParseError.new("Unknown Cellosaurus line code #{code.inspect}", format: FORMAT_NAME, line_number: lineno, entry_id: ac || id)
        end
      end

      entry_name = id || raise ParseError.new("Missing ID line in Cellosaurus entry", format: FORMAT_NAME, line_number: line_number)
      accession = ac || raise ParseError.new("Missing AC line in Cellosaurus entry", format: FORMAT_NAME, line_number: line_number, entry_id: entry_name)

      new(entry_name, accession, as_list, synonyms, xrefs, refs, web_pages, comments, str_profiles,
        diseases, species, hierarchy, children, same_origin, sex, age, category, date_info)
    end

    # Parses all cell line entries in *text* (such as `cellosaurus.txt`),
    # skipping any file header preamble and trailing API bibliography blocks.
    def self.parse_all(text : String) : Array(self)
      Reader.new(IO::Memory.new(text)).to_a
    end

    private def self.parse_related(value : String, lineno : Int64, ac : String?) : RelatedCellLine
      if match = value.match(/\A(CVCL_[A-Za-z0-9]+)\s*!\s*(.+)\z/)
        RelatedCellLine.new(match[1], match[2].strip)
      else
        raise ParseError.new("Malformed Cellosaurus related cell line: #{value.inspect}", format: FORMAT_NAME,
          line_number: lineno, entry_id: ac)
      end
    end

    private def self.parse_dt(value : String) : DateInfo
      created = value.match(/Created:\s*([^;]+)/).try(&.[1].strip)
      updated = value.match(/Last updated:\s*([^;]+)/).try(&.[1].strip)
      version = value.match(/Version:\s*(\d+)/).try(&.[1].to_i?)
      DateInfo.new(created, updated, version)
    end

    # Streams Cellosaurus cell line entries from an `IO`.
    class Reader
      include Iterator(Cellosaurus)

      @line_number = 0_i64
      @in_preamble = true

      def initialize(@io : IO)
      end

      def self.open(path : Path | String, & : self -> T) : T forall T
        File.open(path) { |file| yield new(file) }
      end

      def next : Cellosaurus | Iterator::Stop
        loop do
          buffer = String::Builder.new
          start_line : Int64? = nil
          has_id = false
          saw_any = false

          while line = @io.gets(chomp: false)
            @line_number += 1
            stripped = line.rstrip

            if @in_preamble
              if stripped.starts_with?("____")
                @in_preamble = false
                next
              elsif line.starts_with?("ID   ")
                @in_preamble = false
              else
                next
              end
            end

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
          # Skip API trailing bibliographic blocks (RX/RA/RT/RL without ID).
          next unless has_id
          return Cellosaurus.parse(buffer.to_s, line_number: start_line || 1_i64)
        end
      end
    end
  end
end
