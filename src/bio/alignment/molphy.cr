require "./format"

module Bio
  class Alignment
    # Writes an alignment in the sequential format read by MOLPHY, as
    # BioRuby's `output_molphy` does. Registered as `molphy`.
    #
    # ```
    # aln = Bio::Alignment.new({"human" => "ACGTACGT", "mouse" => "ACGTTC"})
    # aln.output(Bio::Alignment::MolphyFormatter.new(width: 4))
    # # => "2 8\nhuman\nACGT\nACGT\nmouse\nACGT\nTC--\n"
    # ```
    #
    # The first line gives the number of rows and columns; then each row's
    # name has a line of its own, followed by its residues, *width* per line.
    # Every gap is written as *gap_char* and rows shorter than the alignment
    # are padded with it.
    #
    # Names are cleaned as `Bio::Alignment::Format` describes, colliding
    # within 30 characters, and are not cut. Raises `ArgumentError` for an
    # alignment without rows or columns.
    class MolphyFormatter < Format::NamedFormatter
      # Residues per line.
      getter width : Int32

      # Raises `ArgumentError` if *width* is not positive.
      def initialize(*, @width : Int32 = 60, replace_space : Bool = false, escape : Bool = true,
                     split : Bool = true, avoid_same_name : Bool = true, gap_char : Char = '-',
                     letter_case : LetterCase? = nil)
        raise ArgumentError.new("width must be positive, not #{@width}") if @width <= 0
        super(replace_space: replace_space, escape: escape, split: split, avoid_same_name: avoid_same_name,
          gap_char: gap_char, letter_case: letter_case)
      end

      def write(alignment : Alignment, io : IO) : Nil
        alignment.check_writable("MOLPHY")
        names = clean_names(alignment, 30)
        sequences = alignment.formatted_sequences(@gap_char, @letter_case)
        io << alignment.size << ' ' << alignment.length << '\n'
        sequences.each_with_index do |seq, index|
          io << names[index] << '\n'
          0.step(to: seq.bytesize - 1, by: @width) { |start| io << seq.byte_slice(start, @width) << '\n' }
        end
      end
    end
  end
end

Bio::Alignment::Format.register("molphy", Bio::Alignment::MolphyFormatter.new)
