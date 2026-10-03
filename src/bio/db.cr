require "./sequence"

module Bio
  # A parsed entry of a specific database or file format, such as a GenBank or
  # UniProtKB record.
  #
  # An entry keeps whatever its format can express. `#to_biosequence` converts
  # it to the format-neutral `Bio::Sequence`, and every writer consumes that
  # model, so any entry can be written in any format:
  #
  # ```
  # class TabEntry < Bio::DB
  #   def initialize(@line : String)
  #   end
  #
  #   def entry_id : String?
  #     @line.split('\t')[0]
  #   end
  #
  #   def definition : String?
  #     @line.split('\t')[1]
  #   end
  #
  #   def to_biosequence : Bio::Sequence
  #     Bio::Sequence.new(@line.split('\t')[2].upcase, entry_id: entry_id, definition: definition)
  #   end
  # end
  #
  # String.build { |io| Bio::Fasta::Writer.new(io) << TabEntry.new("x1\tdemo\tacgt") }
  # # => ">x1 demo\nACGT\n"
  # ```
  #
  # ## Conversion contract
  #
  # * `to_biosequence` returns a normalized biological record: residues without
  #   line breaks or whitespace, the entry ID, the definition, and (as later
  #   phases add them) features, references, and topology. It omits layout:
  #   line width, column alignment, blank lines, and comments.
  # * The result owns its data. It stays valid and unchanged after the entry
  #   or the parser that produced it moves on.
  # * Each writer documents which `Bio::Sequence` fields it preserves. A round
  #   trip through a format compares those fields, not bytes; byte-exact
  #   output is tested only where a writer promises it.
  #
  # Formats whose records are already sequences, like FASTA, yield
  # `Bio::Sequence` directly; `Bio::Sequence#to_biosequence` returns itself.
  #
  # ## Mapping fields
  #
  # Rather than writing `to_biosequence` by hand, an entry can list which of
  # its methods fill which `Bio::Sequence` fields with
  # `Bio::Sequence::Adapter.def_to_biosequence`, which checks the mapping at
  # compile time:
  #
  # ```
  # class TabEntry < Bio::DB
  #   # initialize, entry_id, and definition as above
  #
  #   def_to_biosequence :entry_id, :definition, seq: @line.split('\t')[2].upcase
  # end
  #
  # TabEntry.new("x1\tdemo\tacgt").output(:fasta) # => ">x1 demo\nACGT\n"
  # ```
  abstract class DB
    include Sequence::Adapter

    # The primary identifier of the entry, or `nil` if it has none.
    abstract def entry_id : String?

    # The entry's free-text description, or `nil` if it has none.
    abstract def definition : String?

    # Converts this entry to the normalized `Bio::Sequence` model.
    abstract def to_biosequence : Bio::Sequence

    # Converts this entry with `#to_biosequence` and returns it in the output
    # format registered under *format*. See `Bio::Sequence::Format`.
    def output(format : String | Symbol = :fasta) : String
      to_biosequence.output(format)
    end

    # Converts this entry with `#to_biosequence` and writes it to *io* in the
    # output format registered under *format*.
    def output(io : IO, format : String | Symbol = :fasta) : Nil
      to_biosequence.output(io, format)
    end
  end
end
