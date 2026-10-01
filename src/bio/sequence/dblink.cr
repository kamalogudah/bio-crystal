require "../read_only"

module Bio
  class Sequence
    # A cross-reference from a record to an entry in another database, such
    # as an EMBL or UniProtKB `DR` line.
    #
    # ```
    # link = Bio::Sequence::DBLink.new("EMBL", "Z14088", ["CAA78466.1", "-", "mRNA"])
    # link.database      # => "EMBL"
    # link.id            # => "Z14088"
    # link.secondary_ids # => Slice["CAA78466.1", "-", "mRNA"]
    # ```
    #
    # A `DBLink` is immutable; `secondary_ids` is a read-only `Slice`.
    struct DBLink
      # The database name, for example `"EMBL"` or `"PDB"`.
      getter database : String

      # The primary identifier in `database`.
      getter id : String

      # Further identifiers or notes, in the order the record gives them.
      getter secondary_ids : Slice(String)

      def initialize(@database : String, @id : String,
                     secondary_ids : Enumerable(String) = Slice(String).empty)
        @secondary_ids = Bio.read_only(secondary_ids)
      end

      def_equals_and_hash @database, @id, @secondary_ids
    end
  end
end
