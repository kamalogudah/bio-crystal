require "./errors"
require "./sequence"
require "./alignment"
require "./io/report_text"

module Bio
  # GCG Wisconsin Package files: MSF multiple alignments (`Msf`) and
  # single-sequence files (`Seq`).
  #
  # ## Differences from BioRuby
  #
  # * Parsing is strict: a missing header, a name line or block row that
  #   does not parse, a row of a sequence the header does not name, or a
  #   sequence whose length differs from its `Len:` raises
  #   `Bio::ParseError`. Checksums are not enforced while reading (programs
  #   disagree on them); `validate_checksum` checks them as BioRuby does.
  # * `Msf#alignment` is a `Bio::Alignment` with the rows as written (`.`
  #   and `~` gaps kept); `Msf#seq_type` sets its alphabet.
  # * `Seq#seq` is a `String`; `naseq` and `aaseq` raise `ArgumentError`
  #   for the other type instead of `RuntimeError`.
  module GCG
    # The GCG checksum of *residues*: each upper-cased letter, `.`, or `~`
    # times its position (counting 1 to 57, then again from 1), summed,
    # modulo 10000; other symbols are skipped. BioRuby's
    # `Bio::GCG::Seq.calc_checksum`.
    def self.checksum(residues : String) : Int32
      sum = 0
      position = 0
      residues.upcase.each_byte do |byte|
        next unless 'A'.ord <= byte <= 'Z'.ord || byte == '.'.ord || byte == '~'.ord
        position += 1
        sum += position * byte
        position = 0 if position >= 57
      end
      sum % 10000
    end

    # A GCG MSF multiple alignment. BioRuby's `Bio::GCG::Msf`.
    #
    # ```
    # msf = Bio::GCG::Msf.new(File.read("pileup-aa.msf"))
    # {msf.entry_id, msf.length, msf.seq_type, msf.checksum} # => {"pileup_24.msf", 282, "P", 5701}
    # msf.alignment.names.first                              # => "xx_3183087"
    # msf.validate_checksum                                  # => true
    # ```
    #
    # The file has an optional `!!AA_MULTIPLE_ALIGNMENT` or
    # `!!NA_MULTIPLE_ALIGNMENT` heading, free description lines, the MSF
    # line (`name MSF: length Type: P|N date Check: n ..`), one `Name:` line
    # per sequence, `//`, then blocks of rows (a name and residues in groups
    # of ten), each optionally under a line of column numbers.
    class Msf
      # One `Name:` line.
      record SeqInfo, name : String, length : Int32, checksum : Int32, weight : Float64

      # The `!!` heading line, or `nil`.
      getter heading : String?
      # The lines between the heading and the MSF line, with their line
      # breaks, as BioRuby keeps them.
      getter description : String
      # The name on the MSF line (usually the file name).
      getter entry_id : String
      # The alignment length from the MSF line.
      getter length : Int32
      # `"P"` or `"N"`.
      getter seq_type : String
      # The date as written.
      getter date : String
      # The overall checksum from the MSF line.
      getter checksum : Int32
      getter seq_infos : Array(SeqInfo)
      getter alignment : Alignment

      def initialize(input : String | IO)
        text = ReportText.read(input, "GCG MSF")
        text.skip_blank
        first = text.peek || raise ParseError.new("Empty MSF file", format: "GCG MSF")
        if first.starts_with?("!!")
          text.gets
          @heading = first.strip
        end
        description = [] of String
        msf_line = loop do
          line = text.gets || raise text.error("MSF file without its 'MSF: ... ..' line", text.size - 1)
          break line if line.includes?("MSF:") && line.rstrip.ends_with?("..")
          description << line
        end
        @description = description.empty? ? "" : description.join('\n') + '\n'
        match = msf_line.match(/\A\s*(\S*)\s+MSF:\s*(\d+)\s+Type:\s*(\S)\s+(.*?)\s*Check:\s*(\d+)\s+\.\.\s*\z/) ||
                raise text.error("Invalid MSF line #{msf_line.strip.inspect}")
        @entry_id = match[1]
        @length = match[2].to_i
        @seq_type = match[3]
        @date = match[4]
        @checksum = match[5].to_i
        unless @seq_type.in?("P", "N")
          raise text.error("Unknown MSF type #{@seq_type.inspect}; expected P or N")
        end
        @seq_infos = [] of SeqInfo
        loop do
          line = text.gets || raise text.error("MSF file without its // separator", text.size - 1)
          break if line.strip == "//"
          next if line.blank?
          info = line.match(/\A\s*Name:\s*(\S+)\s+(?:oo\s+)?Len:\s*(\d+)\s+Check:\s*(\d+)\s+Weight:\s*(\S+)/) ||
                 raise text.error("Invalid Name line #{line.strip.inspect}")
          @seq_infos << SeqInfo.new(info[1], info[2].to_i, info[3].to_i, text.float(info[4], "weight"))
        end
        raise text.error("MSF file without Name lines") if @seq_infos.empty?
        names = @seq_infos.map(&.name)
        raise text.error("Duplicate Name lines") unless names.uniq.size == names.size
        residues = names.to_h { |name| {name, String::Builder.new} }
        while line = text.gets
          next if line.blank? || line.matches?(/\A\s*\d+(?:\s+\d+)?\s*\z/)
          name, _, rest = line.strip.partition(/\s+/)
          builder = residues[name]? || raise text.error("Row of #{name.inspect}, which no Name line lists")
          rest.each_char { |char| builder << char unless char.whitespace? }
        end
        rows = @seq_infos.map do |info|
          seq = residues[info.name].to_s
          unless seq.size == info.length
            raise text.error("#{info.name} has #{seq.size} columns, not its Len: #{info.length}", text.size - 1)
          end
          {info.name, seq}
        end
        alphabet = @seq_type == "N" ? Alignment::Alphabet::Nucleotide : Alignment::Alphabet::Protein
        @alignment = Alignment.new(rows, alphabet: alphabet)
      end

      # Reads the file at *path*.
      def self.open(path : Path | String) : self
        File.open(path, "rb") { |file| new(file) }
      end

      # `CompCheck` in the description, or `nil`.
      def compcheck : Int32?
        @description[/CompCheck:\s*(\d+)/, 1]?.try(&.to_i)
      end

      # `GapWeight` in the description, as written, or `nil`.
      def gap_weight : String?
        @description[/\bGapWeight:\s*(\S+)/, 1]?
      end

      # `GapLengthWeight` in the description, as written, or `nil`.
      def gap_length_weight : String?
        @description[/GapLengthWeight:\s*(\S+)/, 1]?
      end

      # `Symbol comparison table` in the description, or `nil`.
      def symbol_comparison_table : String?
        @description[/Symbol comparison table:\s*(\S+)/, 1]?
      end

      # Returns `true` if every sequence's checksum and the overall checksum
      # (their sum modulo 10000) match the ones written.
      def validate_checksum : Bool
        sums = @alignment.map { |row| GCG.checksum(row.seq) }
        return false unless sums.zip(@seq_infos).all? { |(sum, info)| sum == info.checksum }
        sums.sum % 10000 == @checksum
      end
    end

    # A GCG single-sequence file. BioRuby's `Bio::GCG::Seq`.
    #
    # ```
    # gcg = Bio::GCG::Seq.new(Bio::GCG::Seq.to_gcg(entry_id: "demo", seq: "ACGT", seq_type: "N", date: "x"))
    # {gcg.entry_id, gcg.length, gcg.seq} # => {"demo", 4, "ACGT"}
    # ```
    #
    # An optional `!!NA_SEQUENCE` or `!!AA_SEQUENCE` heading, description
    # lines, the line `name Length: n date Type: N|P Check: n ..`, then the
    # sequence in numbered lines. Residues are letters, `-`, `.`, `~`, and
    # `*`; numbers and spaces are skipped.
    class Seq
      getter heading : String?
      # The description lines, trimmed and joined with line breaks.
      getter definition : String
      getter entry_id : String
      getter length : Int32
      getter date : String
      # `"N"`, `"P"`, or another type letter as written.
      getter seq_type : String
      getter checksum : Int32
      getter seq : String

      def initialize(input : String | IO)
        text = ReportText.read(input, "GCG sequence")
        text.skip_blank
        first = text.peek || raise ParseError.new("Empty GCG sequence file", format: "GCG sequence")
        if first.starts_with?("!!")
          text.gets
          @heading = first.strip
        end
        definition = [] of String
        header = loop do
          line = text.gets || raise text.error("GCG sequence without its 'Length: ... ..' line", text.size - 1)
          break line if line.includes?("Length:") && line.rstrip.ends_with?("..")
          definition << line
        end
        @definition = definition.join('\n').strip
        match = header.match(/\A\s*(.*?)\s+Length:\s*(\d+)\s+(.*?)\s*Type:\s*(\w)\s+Check:\s*(\d+)\s+\.\.\s*\z/) ||
                raise text.error("Invalid GCG sequence line #{header.strip.inspect}")
        @entry_id = match[1]
        @length = match[2].to_i
        @date = match[3]
        @seq_type = match[4]
        @checksum = match[5].to_i
        @seq = String.build do |io|
          while line = text.gets
            line.each_char do |char|
              next if char.whitespace? || char.ascii_number?
              unless char.ascii_letter? || char.in?('-', '.', '~', '*')
                raise text.error("Invalid residue #{char.inspect}")
              end
              io << char
            end
          end
        end
        unless @seq.size == @length
          raise text.error("Sequence has #{@seq.size} residues, not its Length: #{@length}", text.size - 1)
        end
      end

      # Reads the file at *path*.
      def self.open(path : Path | String) : self
        File.open(path, "rb") { |file| new(file) }
      end

      # The sequence as `Bio::Sequence::NA`. Raises `ArgumentError` unless
      # `seq_type` is `N`.
      def naseq : Bio::Sequence::NA
        raise ArgumentError.new("seq_type is #{@seq_type}, not N") unless @seq_type.upcase == "N"
        Bio::Sequence::NA.new(@seq)
      end

      # The sequence as `Bio::Sequence::AA`. Raises `ArgumentError` unless
      # `seq_type` is `P`.
      def aaseq : Bio::Sequence::AA
        raise ArgumentError.new("seq_type is #{@seq_type}, not P") unless @seq_type.upcase == "P"
        Bio::Sequence::AA.new(@seq)
      end

      def to_biosequence : Bio::Sequence
        Bio::Sequence.new(@seq, entry_id: @entry_id, definition: @definition.empty? ? nil : @definition)
      end

      # Returns `true` if the checksum written matches `GCG.checksum(seq)`.
      def validate_checksum : Bool
        GCG.checksum(@seq) == @checksum
      end

      # Writes a GCG sequence file as BioRuby's `Bio::GCG::Seq.to_gcg` does:
      # the heading for *seq_type* (`N` or `P`), *definition*, the header
      # line with *date* (now, as `"November 09, 2026 12:30"`, if `nil`), and
      # the sequence in upper case, 50 residues per line in groups of ten,
      # each line numbered. Raises `ArgumentError` for another type.
      def self.to_gcg(*, entry_id : String, seq : String, seq_type : String = "P", definition : String = "",
                      date : String? = nil) : String
        raise ArgumentError.new("seq_type must be N or P, not #{seq_type.inspect}") unless seq_type.in?("N", "P")
        date ||= Time.local.to_s("%B %d, %Y %H:%M")
        width = seq.size.to_s.size + 1
        String.build do |io|
          io << (seq_type == "N" ? "!!NA_SEQUENCE 1.0" : "!!AA_SEQUENCE 1.0") << '\n'
          io << definition.strip << "\n\n"
          io << entry_id.strip << "  Length: " << seq.size << "  " << date << "  Type: " << seq_type
          io << "  Check: " << GCG.checksum(seq) << "  ..\n"
          seq.upcase.each_char.each_slice(50).with_index do |line, index|
            io << '\n'
            (index * 50 + 1).to_s.rjust(io, width)
            io << ' '
            line.each_slice(10) do |group|
              group.each { |char| io << char }
              io << ' ' if group.size == 10
            end
            io << '\n'
          end
          io << '\n'
        end
      end
    end
  end
end
