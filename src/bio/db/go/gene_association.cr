require "../../errors"

module Bio::GO
  # One annotation line of a GO Annotation File (GAF 1.0, 2.0, 2.1, or 2.2):
  # a gene product, the GO term it is annotated with, and the evidence.
  #
  # ```
  # Bio::GO::GeneAssociation::Reader.open("sgd.gaf") do |reader|
  #   reader.each { |ga| puts "#{ga.db_object_symbol}\t#{ga.go_id}\t#{ga.evidence}" }
  #   reader.version # => "2.2"
  # end
  #
  # ga = Bio::GO::GeneAssociation.new("SGD\tS000000001\tAAC1\t\tGO:0005743\t...")
  # ga.goid       # => "0005743"
  # ga.goid(true) # => "GO:0005743"
  # ```
  #
  # A line has 15 tab-separated columns, or 17 from GAF 2.0 on (annotation
  # extension and gene product form ID). Pipe-separated columns (references,
  # with/from, synonyms) are arrays; empty columns are `""` or empty arrays.
  # A line with another number of columns, or whose GO ID does not start
  # with `GO:`, raises `Bio::ParseError` (format `GAF`) with its line number
  # and object ID.
  #
  # ## Differences from BioRuby
  #
  # `#to_s` (BioRuby's `to_str`) keeps columns 16 and 17 when either is
  # set. GAF 2.x columns and `#qualifiers` are new. Malformed lines raise.
  class GeneAssociation
    # Name used for `Bio::ParseError#format`.
    FORMAT_NAME = "GAF"

    getter db : String
    getter db_object_id : String
    getter db_object_symbol : String
    # Column 4 as written: `""`, `"NOT"`, or (GAF 2.2) relations such as
    # `"NOT|enables"`.
    getter qualifier : String
    getter go_id : String
    # References such as `"PMID:2167435"`.
    getter db_reference : Array(String)
    # The evidence code, such as `"IDA"`.
    getter evidence : String
    getter with : Array(String)
    # `"P"`, `"F"`, or `"C"`.
    getter aspect : String
    getter db_object_name : String
    getter db_object_synonym : Array(String)
    getter db_object_type : String
    # Column 13 as written: `"taxon:4932"`, or two taxa for interactions.
    getter taxon : String
    # `YYYYMMDD`.
    getter date : String
    getter assigned_by : String
    # Column 16 (GAF 2.0 on), or `nil`.
    getter annotation_extension : String?
    # Column 17 (GAF 2.0 on), or `nil`.
    getter gene_product_form_id : String?

    # The same as `#db_object_id`.
    def entry_id : String
      @db_object_id
    end

    # Parses one annotation line. *line_number* is its position in a file,
    # for errors.
    def initialize(line : String, *, line_number : Int64? = nil)
      columns = line.chomp.rchop('\r').split('\t')
      while columns.size > 17 && columns.last.empty?
        columns.pop
      end
      unless 15 <= columns.size <= 17
        raise ParseError.new("Expected 15 or 17 tab-separated columns, found #{columns.size}",
          format: FORMAT_NAME, line_number: line_number, entry_id: columns[1]?.presence)
      end
      @db, @db_object_id, @db_object_symbol, @qualifier, @go_id = columns[0], columns[1], columns[2], columns[3], columns[4]
      unless @go_id.starts_with?("GO:")
        raise ParseError.new("Column 5 is not a GO ID: #{@go_id.inspect}", format: FORMAT_NAME,
          line_number: line_number, entry_id: @db_object_id)
      end
      @db_reference = pipe_list(columns[5])
      @evidence = columns[6]
      @with = pipe_list(columns[7])
      @aspect = columns[8]
      @db_object_name = columns[9]
      @db_object_synonym = pipe_list(columns[10])
      @db_object_type = columns[11]
      @taxon = columns[12]
      @date = columns[13]
      @assigned_by = columns[14]
      @annotation_extension = columns[15]?.presence
      @gene_product_form_id = columns[16]?.presence
    end

    # Every annotation line of *text*, skipping `!` lines.
    def self.parser(text : String) : Array(GeneAssociation)
      Reader.new(IO::Memory.new(text)).to_a
    end

    # Yields every annotation line of *text*, skipping `!` lines.
    def self.parser(text : String, & : GeneAssociation ->) : Nil
      Reader.new(IO::Memory.new(text)).each { |entry| yield entry }
    end

    # The GO ID without `GO:`, or with it if *prefixed*.
    def goid(prefixed : Bool = false) : String
      prefixed ? @go_id : @go_id.lchop("GO:")
    end

    # `#qualifier` split at `|`.
    def qualifiers : Array(String)
      pipe_list(@qualifier)
    end

    # Whether the qualifier negates the annotation.
    def not? : Bool
      qualifiers.includes?("NOT")
    end

    # The line, without a line break.
    def to_s(io : IO) : Nil
      columns = [@db, @db_object_id, @db_object_symbol, @qualifier, @go_id, @db_reference.join('|'),
                 @evidence, @with.join('|'), @aspect, @db_object_name, @db_object_synonym.join('|'),
                 @db_object_type, @taxon, @date, @assigned_by]
      if @annotation_extension || @gene_product_form_id
        columns << (@annotation_extension || "") << (@gene_product_form_id || "")
      end
      columns.join(io, '\t')
    end

    private def pipe_list(text : String) : Array(String)
      text.split('|', remove_empty: true)
    end

    # Reads a GAF file one annotation at a time.
    class Reader
      include Iterator(GeneAssociation)

      # The `!gaf-version:` header, once read.
      getter version : String?

      @line_number = 0_i64

      def initialize(@io : IO)
      end

      # Opens the file at *path*, yields a reader over it, and closes it.
      def self.open(path : Path | String, & : self -> T) : T forall T
        File.open(path) { |file| yield new(file) }
      end

      def next : GeneAssociation | Iterator::Stop
        while line = @io.gets(chomp: true)
          @line_number += 1
          next if line.blank?
          if line.starts_with?('!')
            if match = line.match(/\A!\s*gaf-version:\s*(\S+)/)
              @version = match[1]
            end
            next
          end
          return GeneAssociation.new(line, line_number: @line_number)
        end
        stop
      end
    end
  end
end
