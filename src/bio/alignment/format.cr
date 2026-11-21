require "../errors"
require "../alignment"

module Bio
  class Alignment
    # Output formats for `Bio::Alignment`, selected by name:
    #
    # ```
    # require "bio-crystal/bio/alignment/fasta"
    #
    # aln = Bio::Alignment.new({"a" => "AC-G", "b" => "ACTG"})
    # aln.output(:fasta)                                       # => ">a\nAC-G\n>b\nACTG\n"
    # aln.output(Bio::Alignment::FastaFormatter.new(width: 2)) # => ">a\nAC\n-G\n>b\nAC\nTG\n"
    # aln.output(:clustal)                                     # raises Bio::UnknownFormatError unless bio/alignment/clustal is required
    # ```
    #
    # Each format registers itself when its file is required, so a program
    # loads only the writers it uses:
    #
    # | Name | Formatter | Require |
    # | --- | --- | --- |
    # | `clustal` | `ClustalFormatter` | `bio-crystal/bio/alignment/clustal` |
    # | `fasta` | `FastaFormatter` | `bio-crystal/bio/alignment/fasta` |
    # | `phylip` (interleaved), `phylipnon` (sequential) | `PhylipFormatter` | `bio-crystal/bio/alignment/phylip` |
    # | `msf` | `MsfFormatter` | `bio-crystal/bio/alignment/msf` |
    # | `molphy` | `MolphyFormatter` | `bio-crystal/bio/alignment/molphy` |
    #
    # Names are matched without regard to case. A name that is not registered
    # raises `Bio::UnknownFormatError`, which lists the registered names.
    # A registered formatter uses the format's defaults; to change an option,
    # pass a formatter built with it to `Alignment#output(Formatter)`.
    #
    # ## Names
    #
    # Except in FASTA, every writer cleans row names the same way, with
    # options of the same names (see `Names.clean`): line breaks and NUL
    # become spaces; with `replace_space`, whitespace becomes `_`; with
    # `escape` (the default), `:;,()` become `_`; with `split` (the
    # default), only the first word is kept; and with `avoid_same_name` (the
    # default), names that would collide once cut to the format's width are
    # changed (see `Names.avoid_same_name`). Names longer than the format's
    # name field are cut.
    #
    # ## Differences from BioRuby
    #
    # BioRuby picks a writer with `output(format, options_hash)` and
    # `output_clustal(options)`, ... Here formats are registered, options are
    # typed constructor arguments of each formatter, and `case:` takes a
    # `LetterCase`. Writers other than FASTA raise `ArgumentError` for an
    # alignment with no rows or no columns, which those formats cannot
    # hold; BioRuby writes a header alone.
    module Format
      # Writes one alignment in an output format.
      #
      # Subclasses take their options in the constructor and keep no state
      # between alignments, so one instance can be registered and shared.
      abstract class Formatter
        # Writes *alignment* to *io*. Raises `ArgumentError`, before writing
        # anything, if the format cannot hold it.
        abstract def write(alignment : Alignment, io : IO) : Nil

        # Returns *alignment* formatted as a `String`.
        def format(alignment : Alignment) : String
          String.build { |io| write(alignment, io) }
        end
      end

      # A writer that cleans row names and converts gaps and letter case,
      # with the options every writer except FASTA shares. See
      # `Bio::Alignment::Names`.
      abstract class NamedFormatter < Formatter
        # Turn whitespace in names into `_`.
        getter? replace_space : Bool

        # Turn `:;,()` in names into `_`.
        getter? escape : Bool

        # Keep only the first word of each name.
        getter? split : Bool

        # Change names that would collide once cut to the format's width.
        getter? avoid_same_name : Bool

        # The symbol every gap is written as.
        getter gap_char : Char

        # The case residues are written in, or `nil` to keep them as they are.
        getter letter_case : LetterCase?

        # Raises `ArgumentError` if *gap_char* is not printable ASCII.
        def initialize(*, @replace_space : Bool, @escape : Bool, @split : Bool,
                       @avoid_same_name : Bool, @gap_char : Char, @letter_case : LetterCase?)
          unless Alignment.printable?(@gap_char)
            raise ArgumentError.new("gap_char must be printable ASCII, not #{@gap_char.inspect}")
          end
        end

        # Returns the names of *alignment* cleaned by these options.
        protected def clean_names(alignment : Alignment, width : Int32) : Array(String)
          names = Names.clean(alignment.names, replace_space: @replace_space, escape: @escape, split: @split)
          @avoid_same_name ? Names.avoid_same_name(names, width) : names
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
      # Raises `Bio::UnknownFormatError` if none is.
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

    # Letter case a writer converts residues to.
    enum LetterCase
      Upper
      Lower
    end

    # Returns this alignment in the output format registered under *format*.
    # See `Bio::Alignment::Format`.
    #
    # Raises `Bio::UnknownFormatError` if *format* is not registered, and
    # `ArgumentError` if the format cannot hold this alignment.
    def output(format : String | Symbol) : String
      Format[format].format(self)
    end

    # Writes this alignment to *io* in the format registered under *format*.
    # Raises as `#output(format)` does, before writing anything.
    def output(io : IO, format : String | Symbol) : Nil
      Format[format].write(self, io)
    end

    # Returns this alignment formatted by *formatter*.
    def output(formatter : Format::Formatter) : String
      formatter.format(self)
    end

    # Writes this alignment to *io* with *formatter*.
    def output(io : IO, formatter : Format::Formatter) : Nil
      formatter.write(self, io)
    end

    # Names of the formats `#output` accepts. See `Format.names`.
    def list_output_formats : Array(String)
      Format.names
    end

    # :nodoc:
    #
    # The rows as a writer prints them: gaps turned into *gap_char*, padded
    # to the alignment length with it, and converted to *letter_case*.
    def formatted_sequences(gap_char : Char, letter_case : LetterCase?) : Array(String)
      gap = gap_char.ord.to_u8
      map do |row|
        String.new(@length) do |buffer|
          row.seq.each_byte.with_index do |byte, position|
            byte = gap if @gaps.includes?(byte)
            byte = byte.unsafe_chr.upcase.ord.to_u8 if letter_case.try(&.upper?)
            byte = byte.unsafe_chr.downcase.ord.to_u8 if letter_case.try(&.lower?)
            buffer[position] = byte
          end
          (row.size...@length).each { |position| buffer[position] = gap }
          {@length, @length}
        end
      end
    end

    # :nodoc:
    def check_writable(format : String) : Nil
      raise ArgumentError.new("#{format} cannot hold an alignment without rows") if empty?
      raise ArgumentError.new("#{format} cannot hold an alignment without columns") if @length == 0
    end
  end
end

require "./names"
