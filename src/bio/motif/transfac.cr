require "./format"

module Bio::Motif
  # TRANSFAC matrix files (`matrix.dat` entries).
  #
  # ```
  # AC  M00001
  # XX
  # ID  V$MYOD_01
  # XX
  # P0      A      C      G      T
  # 01      1      2      2      0      S
  # 02      2      1      2      0      R
  # XX
  # //
  # ```
  #
  # Entries end at `//`. Each line is a two-letter code and its value. `AC`
  # becomes `PFM#id` and `ID` the name; every other code except `XX`, the
  # matrix table, and the final `//` is kept in `PFM#attributes` under that
  # code (a repeated code, like `BF`, gives several values). The matrix
  # starts at `P0` (or `PO`), whose letters name the columns; each row is
  # its two-digit position, the counts, and optionally the consensus
  # letter, which is read but not checked. Positions must run `01`, `02`, ...
  # without a gap. Counts may be fractional. ACGT columns in any order
  # are put in ACGT order.
  #
  # `.write` writes `AC`, `ID`, the attributes whose key is two upper-case
  # letters (in the order they were read), and the matrix with the
  # consensus letter in IUPAC ACGT codes (as `PFM#degenerate_consensus(0.25)`
  # does) for ACGT matrices. Matrices in other alphabets are written without it.
  #
  # Raises `Bio::ParseError` (format `TRANSFAC`) for an entry with no matrix,
  # a row of the wrong size or number, or a count that is not a number.
  # Specifications of this format are in the TRANSFAC documentation; the
  # reader follows the layout above and has not been tested against files
  # from TRANSFAC itself (it is a licensed database), only against
  # hand-written entries of this layout.
  module TRANSFAC
    FORMAT = "TRANSFAC"

    # Reads every entry of *input* (text or an `IO`) that has a matrix.
    # An entry of another kind in a combined file (no `P0` line) is skipped.
    def self.read(input : String | IO) : Array(PFM)
      report = ReportText.read(input, FORMAT)
      motifs = [] of PFM
      entry = Entry.new
      while line = report.gets
        if line.starts_with?("//")
          entry.build(report).try { |motif| motifs << motif }
          entry = Entry.new
        else
          entry.add(report, line)
        end
      end
      entry.build(report).try { |motif| motifs << motif } unless entry.empty?
      motifs
    end

    # Reads the file at *path*.
    def self.open(path : Path | String) : Array(PFM)
      File.open(path, "rb") { |file| read(file) }
    end

    # Writes *motifs*, each followed by `//`.
    def self.write(motifs : Enumerable(PFM), io : IO) : Nil
      motifs.each do |motif|
        io << "AC  " << motif.id << '\n' << "XX\n" if motif.id
        io << "ID  " << motif.name << '\n' << "XX\n" unless motif.name.empty?
        written = false
        motif.attributes.each do |code, values|
          next unless code.matches?(/\A[A-Z]{2}\z/) && !{"AC", "ID", "XX", "P0", "PO"}.includes?(code)
          values.each { |value| io << code << "  " << value << '\n' }
          written = true
        end
        io << "XX\n" if written
        io << "P0"
        motif.alphabet.each_char { |letter| io << ' ' << letter.to_s.rjust(6) }
        io << '\n'
        consensus = motif.nucleotide? ? motif.degenerate_consensus(0.25) : nil
        motif.counts.each_with_index do |column, position|
          io << (position + 1).to_s.rjust(2, '0')
          column.each { |value| io << ' ' << FormatSupport.number(value).rjust(6) }
          io << ' ' << consensus[position] if consensus
          io << '\n'
        end
        io << "XX\n//\n"
      end
    end

    # *motifs* as a string; see `.write`.
    def self.to_s(motifs : Enumerable(PFM)) : String
      String.build { |io| write(motifs, io) }
    end

    # One entry being read.
    private class Entry
      @id : String? = nil
      @name = ""
      @letters : Array(Char)? = nil
      @rows = [] of Array(Float64)
      @attributes = {} of String => Array(String)
      @matrix_line = -1
      @empty = true

      def empty? : Bool
        @empty
      end

      def add(report : ReportText, line : String) : Nil
        return if line.strip.empty?
        @empty = false
        code = line[0, 2]
        value = line[2..]?.try(&.strip) || ""
        if letters = @letters
          if code.matches?(/\A\d\d\z/)
            position = code.to_i
            raise report.error("Matrix row #{code} should be #{@rows.size + 1}", entry_id: @id) if position != @rows.size + 1
            words = value.split
            raise report.error("Row #{code} has #{words.size} fields, expected the #{letters.size} counts", entry_id: @id) if words.size < letters.size || words.size > letters.size + 1
            @rows << words[0, letters.size].map { |word| FormatSupport.count(report, word) }
            return
          elsif code == "XX" || code.matches?(/\A[A-Z]{2}\z/)
            # the matrix is over; a code line after it is an ordinary field
          else
            raise report.error("Unexpected line in the matrix of #{@id || @name}", entry_id: @id)
          end
        end
        case code
        when "XX" then nil
        when "P0", "PO"
          letters = value.split.map { |word| word.size == 1 ? word[0] : raise report.error("Matrix column #{word.inspect} is not a letter", entry_id: @id) }
          raise report.error("The matrix has no columns", entry_id: @id) if letters.empty?
          @letters = letters
          @matrix_line = report.index - 1
        when "AC" then @id = value
        when "ID" then @name = value
        else
          (@attributes[code] ||= [] of String) << value if code.matches?(/\A[A-Z][A-Z0-9]\z/)
        end
      end

      def build(report : ReportText) : PFM?
        letters = @letters
        return if letters.nil?
        raise report.error("Matrix #{@id || @name} has no rows", @matrix_line, @id) if @rows.empty?
        alphabet, counts = FormatSupport.canonical(letters, @rows)
        FormatSupport.build(report, @matrix_line, FORMAT) { PFM.new(counts, alphabet, name: @name, id: @id, attributes: @attributes) }
      end
    end
  end
end
