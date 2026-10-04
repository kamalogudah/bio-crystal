require "./format"

module Bio
  class Alignment
    # Writes an alignment in PHYLIP format, interleaved as BioRuby's
    # `output_phylip` does (registered as `phylip`) or sequential as its
    # `output_phylipnon` does (registered as `phylipnon`).
    #
    # ```
    # aln = Bio::Alignment.new({"human" => "ACGTACGTACGT", "mouse" => "ACGTTCGTAC"})
    # puts aln.output(:phylip)
    # #  2 12
    # # human      ACGTACGTAC GT
    # # mouse      ACGTTCGTAC --
    # ```
    #
    # The first line gives the number of rows and columns. Each row starts
    # with its name in a 10-character field, padded or cut, and its residues
    # follow in groups of 10, each after a space, *width* residues per line;
    # continuation lines start with 10 spaces. Interleaved, the first lines of
    # every row come first, then a blank line and the second lines, and so
    # on; sequential, each row is written whole before the next. Every gap is
    # written as *gap_char* and rows shorter than the alignment are padded
    # with it.
    #
    # Names are cleaned as `Bio::Alignment::Format` describes, colliding
    # within 10 characters. Raises `ArgumentError` for an alignment without
    # rows or columns.
    class PhylipFormatter < Format::NamedFormatter
      # Width of the name field.
      NAME_WIDTH = 10

      # Residues per line, a multiple of 10.
      getter width : Int32

      # Write the rows interleaved rather than one after another.
      getter? interleaved : Bool

      # *width* is rounded down to a multiple of 10. Raises `ArgumentError`
      # if it is less than 10.
      def initialize(*, @interleaved : Bool = true, width : Int32 = 60, replace_space : Bool = false,
                     escape : Bool = true, split : Bool = true, avoid_same_name : Bool = true,
                     gap_char : Char = '-', letter_case : LetterCase? = nil)
        raise ArgumentError.new("width must be at least 10, not #{width}") if width < 10
        @width = width // 10 * 10
        super(replace_space: replace_space, escape: escape, split: split, avoid_same_name: avoid_same_name,
          gap_char: gap_char, letter_case: letter_case)
      end

      def write(alignment : Alignment, io : IO) : Nil
        alignment.check_writable("PHYLIP")
        names = clean_names(alignment, NAME_WIDTH)
        lines = alignment.formatted_sequences(@gap_char, @letter_case).map_with_index do |seq, index|
          head = names[index].ljust(NAME_WIDTH)[0, NAME_WIDTH]
          Array.new((seq.bytesize + @width - 1) // @width) do |line|
            String.build do |line_io|
              line_io << (line == 0 ? head : " " * NAME_WIDTH)
              chunk = seq.byte_slice(line * @width, @width)
              0.step(to: chunk.bytesize - 1, by: 10) { |start| line_io << ' ' << chunk.byte_slice(start, 10) }
              line_io << '\n'
            end
          end
        end

        io << ' ' << alignment.size << ' ' << alignment.length << '\n'
        if @interleaved
          lines.first.size.times do |line|
            io << '\n' if line > 0
            lines.each { |row| io << row[line] }
          end
        else
          lines.each { |row| row.each { |line| io << line } }
        end
      end
    end
  end
end

Bio::Alignment::Format.register("phylip", Bio::Alignment::PhylipFormatter.new)
Bio::Alignment::Format.register("phylipnon", Bio::Alignment::PhylipFormatter.new(interleaved: false))
