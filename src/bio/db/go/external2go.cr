require "../../errors"

module Bio::GO
  # A GO mapping file such as `ec2go`, `interpro2go`, or `wikipedia2go`:
  # `!` header lines, then one mapping per line, `DB:ID > GO:term name ;
  # GO:id`.
  #
  # ```
  # e2g = Bio::GO::External2go.parse(File.read("ec2go"))
  # e2g.first       # => Bio::GO::External2go::Mapping(@db="EC", @db_id="1.1.1.1", ...)
  # e2g.go_ids.size # => 4502
  # e2g.date        # => "2024/01/01"
  # ```
  #
  # A line that is not a header or a mapping raises `Bio::ParseError`
  # (format `external2go`) with its line number.
  #
  # ## Differences from BioRuby
  #
  # BioRuby's `External2go` is an `Array` of hashes with a mutable header;
  # here it is an immutable list of `Mapping` records with `#date` and
  # `#description`. `to_s` gives BioRuby's `to_str`. An invalid line raises
  # `Bio::ParseError` instead of `RuntimeError`.
  class External2go
    record Mapping, db : String, db_id : String, go_term : String, go_id : String do
      def to_s(io : IO) : Nil
        io << db << ':' << db_id << " > GO:" << go_term << " ; " << go_id
      end
    end

    include Indexable(Mapping)

    # The `!date:` header, or `""`.
    getter date : String
    # The other header lines without their `!`, in order.
    getter description : Array(String)
    getter mappings : Array(Mapping)

    def initialize(@mappings = [] of Mapping, *, @date : String = "", @description = [] of String)
    end

    # Parses a whole mapping file.
    def self.parse(input : String | IO) : External2go
      date = ""
      description = [] of String
      mappings = [] of Mapping
      input.each_line.with_index(1) do |line, number|
        line = line.rchop('\r')
        if match = line.match(/\A!date: (.+)/)
          date = match[1]
        elsif line.starts_with?('!')
          description << line[1..]
        elsif match = line.match(/\A(.+?):(.+) > GO:(.+) ; (GO:\d{7})/)
          mappings << Mapping.new(match[1], match[2], match[3], match[4])
        elsif !line.empty?
          raise ParseError.new("Expected \"DB:ID > GO:term ; GO:id\": #{line.inspect}", format: "external2go",
            line_number: number.to_i64)
        end
      end
      new(mappings, date: date, description: description)
    end

    # The same as `.parse` (BioRuby's name).
    def self.parser(input : String | IO) : External2go
      parse(input)
    end

    def size : Int32
      @mappings.size
    end

    def unsafe_fetch(index : Int) : Mapping
      @mappings.unsafe_fetch(index)
    end

    # The databases, once each.
    def dbs : Array(String)
      @mappings.map(&.db).uniq!
    end

    def db_ids : Array(String)
      @mappings.map(&.db_id).uniq!
    end

    def go_terms : Array(String)
      @mappings.map(&.go_term).uniq!
    end

    def go_ids : Array(String)
      @mappings.map(&.go_id).uniq!
    end

    # The file: the date header, the other headers, and the mappings.
    def to_s(io : IO) : Nil
      io << "!date: " << @date
      @description.each { |line| io << "\n!" << line }
      @mappings.each { |mapping| io << '\n' << mapping }
    end
  end
end
