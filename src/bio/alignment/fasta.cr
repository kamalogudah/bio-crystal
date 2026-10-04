require "./format"

module Bio
  class Alignment
    # Writes each row of an alignment as a FASTA record, as BioRuby's
    # `output_fasta` does. Registered as `fasta`.
    #
    # ```
    # aln = Bio::Alignment.new({"human" => "MKV-LA", "mouse" => "MKVQ"})
    # aln.output(:fasta) # => ">human\nMKV-LA\n>mouse\nMKVQ\n"
    # ```
    #
    # Rows are written as they are: rows shorter than the alignment are not
    # padded (call `Alignment#normalize` first for an aligned FASTA file), and
    # gaps are not converted unless *gap_char* is given, when every gap symbol
    # is written as it. Strict FASTA readers, `Bio::Fasta::Reader` among them,
    # accept only letters, `*`, `-`, and `.` in sequences, so pass
    # `gap_char: '-'` for rows holding other gap symbols such as `?` or `~`.
    # An empty row is a header line alone. Names keep
    # their spaces; line breaks and NUL become spaces. With
    # *avoid_same_name*, names that collide within 30 characters are changed
    # (see `Names.avoid_same_name`).
    #
    # BioRuby writes one line per row for a *width* of 0; here that is
    # *width* `nil`, and 0 raises.
    class FastaFormatter < Format::Formatter
      # Residues per line, or `nil` for one line per row.
      getter width : Int32?

      # Change names that would collide within 30 characters.
      getter? avoid_same_name : Bool

      # The symbol every gap is written as, or `nil` to keep gaps as they are.
      getter gap_char : Char?

      # Raises `ArgumentError` if *width* is not positive or *gap_char* is not
      # printable ASCII.
      def initialize(*, @width : Int32? = 70, @avoid_same_name : Bool = false, @gap_char : Char? = nil)
        if (value = @width) && value <= 0
          raise ArgumentError.new("width must be positive or nil, not #{value}")
        end
        if (char = @gap_char) && !Alignment.printable?(char)
          raise ArgumentError.new("gap_char must be printable ASCII, not #{char.inspect}")
        end
      end

      def write(alignment : Alignment, io : IO) : Nil
        names = @avoid_same_name ? Names.avoid_same_name(alignment.names, 30) : alignment.names.map { |name| Names.single_line(name) }
        alignment.each_with_index do |row, index|
          io << '>' << names[index] << '\n'
          seq = (gap = @gap_char) ? row.seq.gsub { |char| alignment.gap?(char) ? gap : char } : row.seq
          width = @width || Math.max(seq.bytesize, 1)
          0.step(to: seq.bytesize - 1, by: width) do |start|
            io << seq.byte_slice(start, width) << '\n'
          end
        end
      end
    end
  end
end

Bio::Alignment::Format.register("fasta", Bio::Alignment::FastaFormatter.new)
