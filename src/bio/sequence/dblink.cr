require "../read_only"

module Bio
  class Sequence
    # A cross-reference from a record to an entry in another database, such
    # as an EMBL or UniProtKB `DR` line or a feature's `/db_xref`.
    #
    # ```
    # link = Bio::Sequence::DBLink.new("EMBL", "Z14088", ["CAA78466.1", "-", "mRNA"])
    # link.database      # => "EMBL"
    # link.id            # => "Z14088"
    # link.secondary_ids # => Slice["CAA78466.1", "-", "mRNA"]
    #
    # Bio::Sequence::DBLink.from_db_xref("taxon:3702").id # => "3702"
    # Bio::Sequence::DBLink.parse_embl_dr_line("DR   EPD; EP07077; HS_HBG1.").secondary_ids
    # # => Slice["HS_HBG1"]
    # ```
    #
    # `database` and `id` are required and never empty. `secondary_ids` is
    # optional: an empty `Slice` when the record gives none. Placeholders such
    # as UniProt's `-` are kept as written.
    #
    # A `DBLink` is immutable; `secondary_ids` is a read-only `Slice`.
    struct DBLink
      # The database name, for example `"EMBL"` or `"PDB"`.
      getter database : String

      # The primary identifier in `database`.
      getter id : String

      # Further identifiers or notes, in the order the record gives them.
      getter secondary_ids : Slice(String)

      # Raises `ArgumentError` if *database* or *id* is empty.
      def initialize(@database : String, @id : String,
                     secondary_ids : Enumerable(String) = Slice(String).empty)
        raise ArgumentError.new("A database link needs a database name") if @database.empty?
        raise ArgumentError.new("A database link to #{@database} needs an identifier") if @id.empty?
        @secondary_ids = Bio.read_only(secondary_ids)
      end

      def_equals_and_hash @database, @id, @secondary_ids

      # Reads an INSDC `/db_xref` value, `database:identifier`. The first `:`
      # separates them, so the identifier may hold more (`"GO:GO:0005737"`
      # is database `GO`, identifier `GO:0005737`).
      #
      # Raises `ArgumentError` if there is no `:` or either side is empty.
      def self.from_db_xref(value : String) : DBLink
        database, colon, id = value.partition(':')
        if colon.empty? || database.empty? || id.empty?
          raise ArgumentError.new("Expected a db_xref of the form database:identifier, got #{value.inspect}")
        end
        new(database, id)
      end

      # Writes the link as an INSDC `/db_xref` value, `database:identifier`.
      #
      # Raises `ArgumentError` if the link has secondary identifiers, which a
      # `/db_xref` cannot hold.
      def to_db_xref : String
        unless @secondary_ids.empty?
          raise ArgumentError.new("A db_xref cannot hold the secondary identifiers of #{@database}:#{@id}")
        end
        "#{@database}:#{@id}"
      end

      # Reads an EMBL `DR` line: `DR   database; primary; secondary.`.
      # Everything after the second `;` is one secondary identifier, as the
      # EMBL user manual defines the line.
      #
      # The `DR` tag and the final `.` are optional, so the text of a line
      # without them can be passed too.
      #
      # Raises `ArgumentError` if the line has no database or primary
      # identifier.
      def self.parse_embl_dr_line(line : String) : DBLink
        from_fields(dr_fields(line, 3), line)
      end

      # Reads a UniProtKB `DR` line: `DR   database; primary; secondary; ....`,
      # where each further `;` starts another secondary identifier.
      #
      # ```
      # link = Bio::Sequence::DBLink.parse_uniprot_dr_line("DR   EMBL; Z14088; CAA78466.1; -; mRNA.")
      # link.secondary_ids # => Slice["CAA78466.1", "-", "mRNA"]
      # ```
      #
      # Raises `ArgumentError` as `.parse_embl_dr_line` does.
      def self.parse_uniprot_dr_line(line : String) : DBLink
        from_fields(dr_fields(line, nil), line)
      end

      private def self.dr_fields(line : String, limit : Int32?) : Array(String)
        text = line.strip
        text = text.lchop("DR").lstrip if text.starts_with?("DR ")
        text = text.rchop('.').rstrip
        fields = limit ? text.split(';', limit) : text.split(';')
        fields.map!(&.strip)
      end

      private def self.from_fields(fields : Array(String), line : String) : DBLink
        if fields.size < 2 || fields[0].empty? || fields[1].empty?
          raise ArgumentError.new("Expected a DR line of the form \"database; identifier\", got #{line.inspect}")
        end
        new(fields[0], fields[1], fields[2..])
      end
    end
  end
end
