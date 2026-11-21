require "./format"

module Bio
  class Alignment
    # Writes an alignment in GCG's MSF format, as BioRuby's `output_msf`
    # does. Registered as `msf`.
    #
    # ```
    # aln = Bio::Alignment.new({"human" => "MKV-LA", "mouse" => "-KVQL"})
    # msf = Bio::Alignment::MsfFormatter.new(entry_id: "demo.msf", time: Time.utc(2026, 10, 4, 12, 30))
    # puts aln.output(msf)
    # # !!AA_MULTIPLE_ALIGNMENT 1.0
    # #
    # #
    # #  demo.msf  MSF: 6  Type: P  October 04, 2026 12:30  Check: 3433 ..
    # #
    # #  Name: human  Len: 6  Check: 1439  Weight: 1.00
    # #  Name: mouse  Len: 6  Check: 1994  Weight: 1.00
    # #
    # # //
    # #
    # #        1    6
    # # human  MKV.LA
    # # mouse  ~KVQL~
    # ```
    #
    # Gaps are written as *gap_char* (`.`), except the gaps at either end of
    # a row and the padding of rows shorter than the alignment, which are
    # *padding_char* (`~`). Residues are upper case unless *letter_case* is
    # `Lower`. Each block holds 50 columns under a line numbering its first
    # and last column. The header gives *entry_id*, the type (`N` for
    # nucleotides, `P` for proteins), the date of *time* (now, if `nil`), and
    # GCG checksums.
    #
    # The type is *type*, or else the alignment's `alphabet`, or else
    # `Alignment#guess_alphabet`; BioRuby's own guess reads almost every
    # alignment as protein. Names are cleaned as `Bio::Alignment::Format`
    # describes, but with *replace_space* on by default, and colliding names
    # are changed before the other cleaning, as in BioRuby. Names are cut to
    # 31 characters. Raises `ArgumentError` for an alignment without rows or
    # columns.
    class MsfFormatter < Format::NamedFormatter
      # Columns per block.
      WIDTH = 50

      # Longest name written.
      MAX_NAME_WIDTH = 31

      # The symbol for leading and trailing gaps.
      getter padding_char : Char

      # The alphabet written as the type, or `nil` to use the alignment's.
      getter type : Alphabet?

      # The file name written in the header.
      getter entry_id : String

      # The time written in the header, or `nil` for the time of writing.
      getter time : Time?

      # Raises `ArgumentError` if *gap_char* or *padding_char* is not
      # printable ASCII, or *entry_id* holds a line break.
      def initialize(*, replace_space : Bool = true, escape : Bool = true, split : Bool = true,
                     avoid_same_name : Bool = true, gap_char : Char = '.', @padding_char : Char = '~',
                     letter_case : LetterCase = LetterCase::Upper, @type : Alphabet? = nil,
                     @entry_id : String = "alignment.msf", @time : Time? = nil)
        unless Alignment.printable?(@padding_char)
          raise ArgumentError.new("padding_char must be printable ASCII, not #{@padding_char.inspect}")
        end
        raise ArgumentError.new("entry_id must be one line") if @entry_id.includes?('\n') || @entry_id.includes?('\r')
        super(replace_space: replace_space, escape: escape, split: split, avoid_same_name: avoid_same_name,
          gap_char: gap_char, letter_case: letter_case)
      end

      # Returns the GCG checksum of *residues*, as BioRuby's
      # `Bio::GCG::Seq.calc_checksum` computes it: the sum of each upper-case
      # letter, `.`, or `~` times its position (cycling from 1 to 57),
      # modulo 10000. Other characters are skipped.
      def self.checksum(residues : String) : Int32
        sum = 0
        position = 0
        residues.upcase.each_byte do |byte|
          next unless byte.unsafe_chr.ascii_uppercase? || byte === '.' || byte === '~'
          position += 1
          sum += position * byte
          position = 0 if position >= 57
        end
        sum % 10000
      end

      def write(alignment : Alignment, io : IO) : Nil
        alignment.check_writable("MSF")
        names = alignment.names
        names = Names.avoid_same_name(names, 30) if @avoid_same_name
        names = Names.clean(names, replace_space: @replace_space, escape: @escape, split: @split)
        length = alignment.length
        sequences = alignment.formatted_sequences(@gap_char, @letter_case).map { |seq| pad_ends(seq, length) }
        sums = sequences.map { |seq| MsfFormatter.checksum(seq) }
        type = (@type || alignment.alphabet || alignment.guess_alphabet).nucleotide? ? 'N' : 'P'
        name_width = Math.min(MAX_NAME_WIDTH, names.max_of(&.size))
        date = (@time || Time.local).to_s("%B %d, %Y %H:%M")

        io << "!!" << (type == 'N' ? "NA" : "AA") << "_MULTIPLE_ALIGNMENT 1.0\n\n\n"
        io << ' ' << @entry_id << "  MSF: " << length << "  Type: " << type << "  " << date
        io << "  Check: " << sums.sum % 10000 << " ..\n\n"
        names.each_with_index do |name, index|
          io << " Name: " << name.ljust(name_width)[0, name_width] << "  Len: " << length
          io << "  Check: " << sums[index] << "  Weight: 1.00\n"
        end
        io << "\n//\n"
        0.step(to: length - 1, by: WIDTH) do |start|
          first = start + 1
          last = Math.min(start + WIDTH, length)
          io << '\n' << " " * name_width << "  " << first
          if first != last
            io << " " * Math.max(last - first + 1 - first.to_s.size - last.to_s.size, 1) << last
          end
          io << '\n'
          sequences.each_with_index do |seq, index|
            io << names[index].rjust(name_width)[0, name_width] << "  " << seq.byte_slice(start, WIDTH) << '\n'
          end
        end
        io << '\n'
      end

      # Turns the gaps at the start of *seq* into padding and the gaps at its
      # end, padding included, into padding too.
      private def pad_ends(seq : String, length : Int32) : String
        gap = @gap_char.ord.to_u8
        bytes = seq.to_slice
        lead = bytes.index { |byte| byte != gap } || bytes.size
        trail = bytes.size - (bytes.rindex { |byte| byte != gap } || -1) - 1
        trail = 0 if lead == bytes.size
        String.build(length) do |padded|
          lead.times { padded << @padding_char }
          padded.write(bytes[lead, bytes.size - lead - trail])
          (length - bytes.size + trail).times { padded << @padding_char }
        end
      end
    end
  end
end

Bio::Alignment::Format.register("msf", Bio::Alignment::MsfFormatter.new)
