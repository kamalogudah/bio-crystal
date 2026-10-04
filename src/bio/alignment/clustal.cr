require "./format"

module Bio
  class Alignment
    # Writes an alignment in ClustalW's `.aln` format, as BioRuby's
    # `output_clustal` does. Registered as `clustal`.
    #
    # ```
    # aln = Bio::Alignment.new({"human" => "MKV-LA", "mouse" => "MKVQLS"})
    # puts aln.output(:clustal)
    # # CLUSTAL   (0.00) multiple sequence alignment
    # #
    # #
    # # human           MKV-LA
    # # mouse           MKVQLS
    # #                 *** *:
    # ```
    #
    # Each block holds 60 columns after names of up to 10 characters, or 50
    # columns after names cut to 30 characters when any name is longer, with
    # six spaces between them. Every gap is written as *gap_char*, rows
    # shorter than the alignment are padded with it, and the last line of
    # each block is the conservation line (`Alignment#match_line`), chosen
    # by *type* when it is given. With *seqnos*, each line ends with the
    # number of residues of its row so far.
    #
    # Names are cleaned as `Bio::Alignment::Format` describes, colliding
    # within 30 characters. Raises `ArgumentError` for an alignment without
    # rows or columns, or a *match_line* that is not one printable ASCII
    # character or space per column.
    class ClustalFormatter < Format::NamedFormatter
      # Header written as the first line, as BioRuby writes it.
      HEADER = "CLUSTAL   (0.00) multiple sequence alignment"

      # The alphabet the conservation line is computed for, or `nil` to use
      # the alignment's (see `Alignment#match_line`).
      getter type : Alphabet?

      # A conservation line to write instead of computing one.
      getter match_line : String?

      # End each line with the residue count of its row so far.
      getter? seqnos : Bool

      def initialize(*, replace_space : Bool = false, escape : Bool = true, split : Bool = true,
                     avoid_same_name : Bool = true, gap_char : Char = '-', letter_case : LetterCase? = nil,
                     @type : Alphabet? = nil, @match_line : String? = nil, @seqnos : Bool = false)
        super(replace_space: replace_space, escape: escape, split: split, avoid_same_name: avoid_same_name,
          gap_char: gap_char, letter_case: letter_case)
      end

      def write(alignment : Alignment, io : IO) : Nil
        alignment.check_writable("ClustalW")
        marks = @match_line || alignment.match_line(type: @type)
        unless marks.bytesize == alignment.length && marks.each_byte.all? { |byte| 0x20 <= byte <= 0x7e }
          raise ArgumentError.new("Match line must have one printable ASCII character or space per column")
        end
        names = clean_names(alignment, 30)
        wide = names.any? { |name| name.size > 10 }
        name_width = wide ? 30 : 10
        width = wide ? 50 : 60
        sequences = alignment.formatted_sequences(@gap_char, @letter_case)
        counts = Array.new(sequences.size, 0)

        io << HEADER << "\n\n"
        0.step(to: alignment.length - 1, by: width) do |start|
          io << '\n'
          sequences.each_with_index do |seq, index|
            chunk = seq.byte_slice(start, width)
            io << names[index].ljust(name_width)[0, name_width] << "      " << chunk
            if @seqnos
              residues = chunk.bytesize - chunk.count(@gap_char)
              counts[index] += residues
              io << ' ' << counts[index] if residues > 0
            end
            io << '\n'
          end
          io << " " * name_width << "      " << marks.byte_slice(start, width) << '\n'
        end
      end
    end
  end
end

Bio::Alignment::Format.register("clustal", Bio::Alignment::ClustalFormatter.new)
