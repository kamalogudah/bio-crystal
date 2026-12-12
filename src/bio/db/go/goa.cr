require "../../errors"
require "./gene_association"

module Bio
  # UniProt-GOA Gene Ontology Annotation file parsers supporting GAF
  # (1.0/2.0/2.1/2.2), GPA / GPAD (1.1 and 2.0), and GPI (1.2 and 2.0).
  #
  # ```
  # # GAF (delegates to Bio::GO::GeneAssociation with header metadata and filters)
  # gaf = Bio::GOA::GAF.parse_all(File.read("goa_human_sample.gaf"))
  #
  # # GPA / GPAD (1.1 and 2.0)
  # gpa = Bio::GOA::GPA.parse_all(File.read("goa_human_sample.gpa"))
  # gpa.first.eco_evidence_code # => "ECO:0000353"
  # gpa.first.annotation_properties["go_evidence"] # => ["IPI"]
  #
  # # GPI (1.2 and 2.0)
  # gpi = Bio::GOA::GPI.parse_all(File.read("goa_human_sample.gpi"))
  # gpi.first.db_object_symbol # => "TMA7B"
  # gpi.first.db_xrefs         # => ["HGNC:53893"]
  # ```
  module GOA
    enum Format
      GAF
      GPA
      GPI
    end

    # Detects whether *text* is GAF, GPA/GPAD, or GPI from its `!*-version:`
    # header line (or falls back to inspecting the first data row's column count).
    def self.detect_format(text : String) : Format?
      text.each_line do |raw_line|
        line = raw_line.chomp('\r')
        next if line.blank?
        if line.starts_with?('!')
          return Format::GAF if line.matches?(/\A!\s*gaf-version:/i)
          return Format::GPA if line.matches?(/\A!\s*gpa-version:/i)
          return Format::GPI if line.matches?(/\A!\s*gpi-version:/i)
          next
        end
        cols = line.split('\t')
        return Format::GAF if 15 <= cols.size <= 17
        return Format::GPA if cols.size == 12 && (cols[3]?.try(&.starts_with?("GO:")) || cols[4]?.try(&.starts_with?("GO:")))
        return Format::GPI if cols.size.in?(10, 12)
        return nil
      end
      nil
    end

    # Parses key=value pipe-separated properties (used in GPA col 12 and GPI
    # col 10/12).
    def self.parse_properties(text : String) : Hash(String, Array(String))
      props = {} of String => Array(String)
      return props if text.empty?
      text.split('|', remove_empty: true).each do |pair|
        key, sep, val = pair.partition('=')
        next if sep.empty? || key.empty?
        (props[key] ||= [] of String) << val
      end
      props
    end

    def self.format_properties(props : Hash(String, Array(String))) : String
      parts = [] of String
      props.each do |k, values|
        values.each { |v| parts << "#{k}=#{v}" }
      end
      parts.join('|')
    end

    # GAF 1.0–2.2 helpers over `Bio::GO::GeneAssociation`.
    module GAF
      alias Annotation = Bio::GO::GeneAssociation
      alias Reader = Bio::GO::GeneAssociation::Reader

      def self.parse_all(text : String) : Array(Annotation)
        Annotation.parser(text)
      end

      # Filters GAF annotations by common GOA criteria.
      def self.filter(annotations : Enumerable(Annotation), *, db : String? = nil,
                      evidence : Enumerable(String)? = nil, aspect : String? = nil,
                      taxon : String? = nil, go_id : String? = nil,
                      exclude_not : Bool = false) : Array(Annotation)
        ev_set = evidence.try(&.to_set)
        annotations.select do |ann|
          next false if db && ann.db != db
          next false if ev_set && !ev_set.includes?(ann.evidence)
          next false if aspect && ann.aspect != aspect
          next false if taxon && !ann.taxon.split('|').includes?(taxon)
          next false if go_id && ann.go_id != go_id
          next false if exclude_not && ann.not?
          true
        end.to_a
      end
    end

    # Gene Product Association Data (GPAD / GPA) format, supporting both
    # version 1.1 and version 2.0.
    class GPA
      FORMAT_NAME = "GOA GPA"

      getter db : String
      getter db_object_id : String
      getter qualifiers : Array(String)
      getter go_id : String
      getter db_references : Array(String)
      getter eco_evidence_code : String
      getter with_or_from : Array(String)
      getter interacting_taxon_id : String?
      getter date : String
      getter assigned_by : String
      getter annotation_extension : String?
      getter annotation_properties : Hash(String, Array(String))
      getter version : String

      def initialize(@db : String, @db_object_id : String, @qualifiers : Array(String),
                     @go_id : String, @db_references : Array(String), @eco_evidence_code : String,
                     @with_or_from : Array(String), @interacting_taxon_id : String?,
                     @date : String, @assigned_by : String, @annotation_extension : String?,
                     @annotation_properties : Hash(String, Array(String)), @version : String = "1.1")
      end

      def entry_id : String
        @db_object_id
      end

      def not? : Bool
        @qualifiers.includes?("NOT")
      end

      # Convenience helper reading `go_evidence=...` from `#annotation_properties`.
      def go_evidence : String?
        @annotation_properties["go_evidence"]?.try(&.first?)
      end

      # Parses a single GPA 1.1 or GPAD 2.0 tab-separated data line.
      def self.parse_line(line : String, *, version : String = "1.1", line_number : Int64? = nil) : self
        cols = line.chomp.rchop('\r').split('\t')
        unless cols.size == 12
          raise ParseError.new("Expected 12 tab-separated columns in GPA line, found #{cols.size}",
            format: FORMAT_NAME, line_number: line_number, entry_id: cols[1]?.presence)
        end

        if version.starts_with?("2.")
          parse_v2(cols, version, line_number)
        else
          parse_v1(cols, version, line_number)
        end
      end

      private def self.parse_v1(cols : Array(String), version : String, line_number : Int64?) : self
        db = cols[0]
        obj_id = cols[1]
        if db.empty? || obj_id.empty?
          raise ParseError.new("GPA row missing DB or DB_Object_ID", format: FORMAT_NAME, line_number: line_number)
        end
        quals = cols[2].split('|', remove_empty: true)
        go_id = cols[3]
        unless go_id.starts_with?("GO:")
          raise ParseError.new("Column 4 is not a GO ID: #{go_id.inspect}", format: FORMAT_NAME, line_number: line_number, entry_id: obj_id)
        end
        refs = cols[4].split('|', remove_empty: true)
        eco = cols[5]
        unless eco.starts_with?("ECO:")
          raise ParseError.new("Column 6 is not an ECO evidence code: #{eco.inspect}", format: FORMAT_NAME, line_number: line_number, entry_id: obj_id)
        end
        with_from = cols[6].split('|', remove_empty: true)
        taxon = cols[7].presence
        date = cols[8]
        assigned_by = cols[9]
        ext = cols[10].presence
        props = GOA.parse_properties(cols[11])
        new(db, obj_id, quals, go_id, refs, eco, with_from, taxon, date, assigned_by, ext, props, version)
      end

      private def self.parse_v2(cols : Array(String), version : String, line_number : Int64?) : self
        full_id = cols[0]
        db, sep, obj_id = full_id.partition(':')
        if sep.empty? || db.empty? || obj_id.empty?
          raise ParseError.new("GPAD 2.0 column 1 must be DB:ID, found #{full_id.inspect}", format: FORMAT_NAME, line_number: line_number)
        end
        quals = [] of String
        quals << cols[1] unless cols[1].empty?
        quals << cols[2] unless cols[2].empty?
        go_id = cols[3]
        unless go_id.starts_with?("GO:")
          raise ParseError.new("Column 4 is not a GO ID: #{go_id.inspect}", format: FORMAT_NAME, line_number: line_number, entry_id: obj_id)
        end
        refs = cols[4].split('|', remove_empty: true)
        eco = cols[5]
        unless eco.starts_with?("ECO:")
          raise ParseError.new("Column 6 is not an ECO evidence code: #{eco.inspect}", format: FORMAT_NAME, line_number: line_number, entry_id: obj_id)
        end
        with_from = cols[6].split('|', remove_empty: true)
        taxon = cols[7].presence
        date = cols[8]
        assigned_by = cols[9]
        ext = cols[10].presence
        props = GOA.parse_properties(cols[11])
        new(db, obj_id, quals, go_id, refs, eco, with_from, taxon, date, assigned_by, ext, props, version)
      end

      def to_s(io : IO) : Nil
        if @version.starts_with?("2.")
          neg = not? ? "NOT" : ""
          rel = @qualifiers.reject(&.==("NOT")).join('|')
          cols = ["#{@db}:#{@db_object_id}", neg, rel, @go_id, @db_references.join('|'),
                  @eco_evidence_code, @with_or_from.join('|'), @interacting_taxon_id || "",
                  @date, @assigned_by, @annotation_extension || "", GOA.format_properties(@annotation_properties)]
          cols.join(io, '\t')
        else
          cols = [@db, @db_object_id, @qualifiers.join('|'), @go_id, @db_references.join('|'),
                  @eco_evidence_code, @with_or_from.join('|'), @interacting_taxon_id || "",
                  @date, @assigned_by, @annotation_extension || "", GOA.format_properties(@annotation_properties)]
          cols.join(io, '\t')
        end
      end

      def self.parse_all(text : String) : Array(self)
        Reader.new(IO::Memory.new(text)).to_a
      end

      # Streams `GPA` annotations from an `IO`, reading `!gpa-version:` headers.
      class Reader
        include Iterator(GPA)

        getter version : String = "1.1"
        getter generated : String? = nil
        getter go_version : String? = nil

        @line_number = 0_i64

        def initialize(@io : IO)
        end

        def self.open(path : Path | String, & : self -> T) : T forall T
          File.open(path) { |file| yield new(file) }
        end

        def next : GPA | Iterator::Stop
          while line = @io.gets(chomp: true)
            @line_number += 1
            next if line.blank?
            if line.starts_with?('!')
              if match = line.match(/\A!\s*gpa-version:\s*(\S+)/i)
                @version = match[1]
              elsif match = line.match(/\A!\s*(?:Generated|date-generated):\s*(.+)/i)
                @generated = match[1].strip
              elsif match = line.match(/\A!\s*GO-version:\s*(.+)/i)
                @go_version = match[1].strip
              end
              next
            end
            return GPA.parse_line(line, version: @version, line_number: @line_number)
          end
          stop
        end
      end
    end

    # Gene Product Information (GPI) format, supporting both version 1.2 (10
    # columns) and version 2.0 (12 columns).
    class GPI
      FORMAT_NAME = "GOA GPI"

      getter db : String
      getter db_object_id : String
      getter db_object_symbol : String
      getter db_object_name : String?
      getter db_object_synonyms : Array(String)
      getter db_object_type : String
      getter taxon : String
      getter parent_object_id : String?
      getter encoded_by : Array(String)
      getter protein_complex_members : Array(String)
      getter db_xrefs : Array(String)
      getter properties : Hash(String, Array(String))
      getter version : String

      def initialize(@db : String, @db_object_id : String, @db_object_symbol : String,
                     @db_object_name : String?, @db_object_synonyms : Array(String),
                     @db_object_type : String, @taxon : String,
                     @parent_object_id : String? = nil,
                     @db_xrefs : Array(String) = [] of String,
                     @properties : Hash(String, Array(String)) = {} of String => Array(String),
                     @encoded_by : Array(String) = [] of String,
                     @protein_complex_members : Array(String) = [] of String,
                     @version : String = "1.2")
      end

      def entry_id : String
        @db_object_id
      end

      def db_subset : String?
        @properties["db_subset"]?.try(&.first?)
      end

      # Parses a single GPI 1.2 (10 columns) or GPI 2.0 (12 columns) line.
      def self.parse_line(line : String, *, version : String = "1.2", line_number : Int64? = nil) : self
        cols = line.chomp.rchop('\r').split('\t')
        if version.starts_with?("2.")
          unless cols.size == 12
            raise ParseError.new("Expected 12 tab-separated columns in GPI 2.0 line, found #{cols.size}",
              format: FORMAT_NAME, line_number: line_number, entry_id: cols[0]?.presence)
          end
          db, sep, obj_id = cols[0].partition(':')
          if sep.empty? || db.empty? || obj_id.empty?
            raise ParseError.new("GPI 2.0 column 1 must be DB:ID, found #{cols[0].inspect}",
              format: FORMAT_NAME, line_number: line_number)
          end
          new(
            db: db,
            db_object_id: obj_id,
            db_object_symbol: cols[1],
            db_object_name: cols[2].presence,
            db_object_synonyms: cols[3].split('|', remove_empty: true),
            db_object_type: cols[4],
            taxon: cols[5],
            encoded_by: cols[6].split('|', remove_empty: true),
            parent_object_id: cols[7].presence,
            protein_complex_members: cols[8].split('|', remove_empty: true),
            db_xrefs: cols[9].split('|', remove_empty: true),
            properties: GOA.parse_properties(cols[11]),
            version: version
          )
        else
          unless cols.size == 10
            raise ParseError.new("Expected 10 tab-separated columns in GPI 1.2 line, found #{cols.size}",
              format: FORMAT_NAME, line_number: line_number, entry_id: cols[1]?.presence)
          end
          db = cols[0]
          obj_id = cols[1]
          if db.empty? || obj_id.empty?
            raise ParseError.new("GPI row missing DB or DB_Object_ID", format: FORMAT_NAME, line_number: line_number)
          end
          new(
            db: db,
            db_object_id: obj_id,
            db_object_symbol: cols[2],
            db_object_name: cols[3].presence,
            db_object_synonyms: cols[4].split('|', remove_empty: true),
            db_object_type: cols[5],
            taxon: cols[6],
            parent_object_id: cols[7].presence,
            db_xrefs: cols[8].split('|', remove_empty: true),
            properties: GOA.parse_properties(cols[9]),
            version: version
          )
        end
      end

      def to_s(io : IO) : Nil
        if @version.starts_with?("2.")
          cols = ["#{@db}:#{@db_object_id}", @db_object_symbol, @db_object_name || "",
                  @db_object_synonyms.join('|'), @db_object_type, @taxon,
                  @encoded_by.join('|'), @parent_object_id || "",
                  @protein_complex_members.join('|'), @db_xrefs.join('|'), "",
                  GOA.format_properties(@properties)]
          cols.join(io, '\t')
        else
          cols = [@db, @db_object_id, @db_object_symbol, @db_object_name || "",
                  @db_object_synonyms.join('|'), @db_object_type, @taxon,
                  @parent_object_id || "", @db_xrefs.join('|'), GOA.format_properties(@properties)]
          cols.join(io, '\t')
        end
      end

      def self.parse_all(text : String) : Array(self)
        Reader.new(IO::Memory.new(text)).to_a
      end

      # Streams `GPI` entity records from an `IO`, reading `!gpi-version:` headers.
      class Reader
        include Iterator(GPI)

        getter version : String = "1.2"
        getter generated : String? = nil

        @line_number = 0_i64

        def initialize(@io : IO)
        end

        def self.open(path : Path | String, & : self -> T) : T forall T
          File.open(path) { |file| yield new(file) }
        end

        def next : GPI | Iterator::Stop
          while line = @io.gets(chomp: true)
            @line_number += 1
            next if line.blank?
            if line.starts_with?('!')
              if match = line.match(/\A!\s*gpi-version:\s*(\S+)/i)
                @version = match[1]
              elsif match = line.match(/\A!\s*(?:Generated|date-generated):\s*(.+)/i)
                @generated = match[1].strip
              end
              next
            end
            return GPI.parse_line(line, version: @version, line_number: @line_number)
          end
          stop
        end
      end
    end
  end
end
