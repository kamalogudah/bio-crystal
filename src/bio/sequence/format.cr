require "../errors"
require "../sequence"

module Bio
  class Sequence
    # Output formats for `Bio::Sequence`, selected by name:
    #
    # ```
    # seq = Bio::Sequence.new("ACGTACGT", entry_id: "s1", definition: "s1 demo")
    # seq.output(:fasta)                              # => ">s1 demo\nACGTACGT\n"
    # seq.output(:raw)                                # => "ACGTACGT"
    # seq.output(Bio::Fasta::Formatter.new(width: 4)) # => ">s1 demo\nACGT\nACGT\n"
    # seq.output(:nexus)                              # raises Bio::UnknownFormatError
    # Bio::Sequence::Format.names                     # => ["raw", "fasta"]
    # ```
    #
    # Each format is a `Formatter`, registered under a name when its file is
    # required: requiring `bio/sequence/format` registers `"raw"`, and
    # requiring `bio/db/fasta` registers `"fasta"`. Names are matched without
    # regard to case, so `:fasta`, `"fasta"`, and `"FASTA"` are the same
    # format. A name that is not registered raises `Bio::UnknownFormatError`,
    # which lists the registered names.
    #
    # A registered formatter uses that format's defaults. To change an option,
    # such as the FASTA line width, pass a formatter built with it to
    # `Sequence#output(Formatter)`, or use the format's writer directly.
    #
    # ## Differences from BioRuby
    #
    # BioRuby finds a formatter class by capitalizing the format name and
    # looking up a constant, passes options as a `Hash`, and lets a formatter
    # call any record method through `method_missing`. Here formats are
    # registered explicitly, options are typed arguments of each formatter's
    # constructor, and formatters read the record through its public getters.
    # BioRuby chooses between nucleotide-only and protein-only formatters by
    # guessing the molecule type; here every registered format applies to
    # every record, and a formatter raises `ArgumentError` for a record it
    # cannot write. `output_fasta(header, width)` is not ported: use
    # `Bio::Sequence#to_fasta(width)` or a `Bio::Fasta::Formatter`.
    module Format
      # Writes one record in an output format.
      #
      # Subclasses take their options in the constructor and must not keep
      # state between records, so one instance can be registered and shared.
      abstract class Formatter
        # Writes *record* to *io*. Raises `ArgumentError`, before writing
        # anything, if the format cannot hold the record.
        abstract def write(record : Sequence, io : IO) : Nil

        # Returns *record* formatted as a `String`.
        def format(record : Sequence) : String
          String.build { |io| write(record, io) }
        end
      end

      # The residues alone, with no header and no trailing newline, as in
      # BioRuby's `:raw` format.
      class Raw < Formatter
        def write(record : Sequence, io : IO) : Nil
          io << record.seq
        end
      end

      @@formatters = {} of String => Formatter

      # Registers *formatter* under *name*, replacing any formatter already
      # registered under that name. Format files call this when required.
      #
      # Raises `ArgumentError` if *name* is empty.
      def self.register(name : String | Symbol, formatter : Formatter) : Nil
        key = normalize(name)
        raise ArgumentError.new("Output format name must not be empty") if key.empty?
        @@formatters[key] = formatter
      end

      # Returns the formatter registered under *name*.
      #
      # Raises `Bio::UnknownFormatError` if no formatter is registered under
      # *name*.
      def self.[](name : String | Symbol) : Formatter
        self[name]? || raise UnknownFormatError.new(name.to_s, names)
      end

      # Returns the formatter registered under *name*, or `nil`.
      def self.[]?(name : String | Symbol) : Formatter?
        @@formatters[normalize(name)]?
      end

      # Returns `true` if a formatter is registered under *name*.
      def self.registered?(name : String | Symbol) : Bool
        @@formatters.has_key?(normalize(name))
      end

      # Names of the registered formats, lower-cased, in registration order.
      def self.names : Array(String)
        @@formatters.keys
      end

      private def self.normalize(name : String | Symbol) : String
        name.to_s.downcase
      end
    end

    # Returns this record in the output format registered under *format*.
    # See `Bio::Sequence::Format`.
    #
    # Raises `Bio::UnknownFormatError` if *format* is not registered, and
    # `ArgumentError` if the format cannot hold this record.
    def output(format : String | Symbol = :fasta) : String
      Format[format].format(self)
    end

    # Writes this record to *io* in the output format registered under
    # *format*. Raises as `#output(format)` does, before writing anything.
    def output(io : IO, format : String | Symbol = :fasta) : Nil
      Format[format].write(self, io)
    end

    # Returns this record formatted by *formatter*.
    def output(formatter : Format::Formatter) : String
      formatter.format(self)
    end

    # Writes this record to *io* with *formatter*.
    def output(io : IO, formatter : Format::Formatter) : Nil
      formatter.write(self, io)
    end

    # Names of the formats `#output` accepts. See `Format.names`.
    def list_output_formats : Array(String)
      Format.names
    end
  end
end

Bio::Sequence::Format.register("raw", Bio::Sequence::Format::Raw.new)
