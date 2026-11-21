require "./format"

module Bio::Motif
  # JASPAR position frequency matrices, in the two text layouts JASPAR
  # distributes.
  #
  # ```
  # >MA0004.1 Arnt
  # A  [     4     19      0      0      0      0 ]
  # C  [    16      0     20      0      0      0 ]
  # G  [     0      1      0     20      0     20 ]
  # T  [     0      0      0      0     20      0 ]
  # ```
  #
  # The header line is `>`, the matrix identifier, and the rest as the
  # name (a header with only one word has that word as identifier and name).
  # Rows begin with the letter and may omit the brackets. The older
  # headerless "pfm" layout, four rows of numbers in A, C, G, T order, is
  # read too (the matrix has no name; several matrices need `>` headers
  # to be separated). Letters may come in any order; ACGT rows are put in
  # ACGT order, other alphabets (proteins) keep the file's order.
  #
  # `.write` writes the lettered layout. Only the identifier, name, and counts
  # are kept; JASPAR's other fields (collection, species, class) are in the
  # JSON of the REST API, see `Bio::Motif::JasparREST`.
  #
  # Raises `Bio::ParseError` (format `JASPAR`) for rows of different lengths,
  # a letter repeated, a count that is not a number or is negative, or text
  # that is not a matrix.
  module JASPAR
    FORMAT = "JASPAR"

    # Reads every matrix of *input* (text or an `IO`).
    def self.read(input : String | IO) : Array(PFM)
      report = ReportText.read(input, FORMAT)
      motifs = [] of PFM
      header : String? = nil
      header_index = -1
      rows = [] of {Char?, Array(Float64), Int32}
      finish = -> {
        unless rows.empty? && header.nil?
          motifs << build(report, header, header_index, rows)
        end
        rows.clear
        header = nil
      }
      while line = report.gets
        text = line.strip
        next if text.empty?
        if text.starts_with?('>')
          finish.call
          header = text[1..].strip
          header_index = report.index - 1
        else
          rows << parse_row(report, text)
        end
      end
      finish.call
      motifs
    end

    # Reads the file at *path*.
    def self.open(path : Path | String) : Array(PFM)
      File.open(path, "rb") { |file| read(file) }
    end

    # Writes *motifs* in the lettered layout. A motif with no identifier
    # and no name is written as `>motif`.
    def self.write(motifs : Enumerable(PFM), io : IO) : Nil
      motifs.each do |motif|
        id = motif.id
        label = [id, motif.name.presence].compact.uniq.join(' ')
        io << '>' << (label.presence || "motif") << '\n'
        cells = motif.alphabet.chars.map { |letter| motif.row(letter).map { |value| FormatSupport.number(value) } }
        wide = cells.flatten.max_of(&.size)
        motif.alphabet.each_char_with_index do |letter, index|
          io << letter << "  [ " << cells[index].map(&.rjust(wide)).join(' ') << " ]\n"
        end
      end
    end

    # *motifs* as a string; see `.write`.
    def self.to_s(motifs : Enumerable(PFM)) : String
      String.build { |io| write(motifs, io) }
    end

    private def self.parse_row(report : ReportText, text : String) : {Char?, Array(Float64), Int32}
      letter = nil
      body = text
      if (match = text.match(/\A([A-Za-z])\s*(.*)\z/m))
        letter = match[1][0]
        body = match[2]
      end
      body = body.strip.lstrip('[').rstrip(']')
      words = body.split
      raise report.error("A matrix row has no counts") if words.empty?
      values = words.map { |word| FormatSupport.count(report, word) }
      {letter, values, report.index - 1}
    end

    private def self.build(report : ReportText, header : String?, header_index : Int32, rows : Array({Char?, Array(Float64), Int32})) : PFM
      index = rows.empty? ? header_index : rows.first[2]
      raise report.error("Matrix #{header.inspect} has no rows", header_index) if rows.empty?
      id, name = split_header(header)
      lettered = rows.count(&.[0])
      raise report.error("Some rows have letters and some do not", index) unless lettered == 0 || lettered == rows.size
      width = rows.first[1].size
      if (bad = rows.find { |row| row[1].size != width })
        raise report.error("Matrix rows differ in length (#{width} and #{bad[1].size})", bad[2], id)
      end
      letters = lettered == 0 ? "ACGT".chars : rows.compact_map(&.[0])
      raise report.error("A headerless matrix needs four rows, not #{rows.size}", index) if lettered == 0 && rows.size != 4
      raise report.error("A letter is repeated", index, id) if letters.map(&.upcase).uniq.size != letters.size
      by_position = Array.new(width) { |position| rows.map { |row| row[1][position] } }
      alphabet, counts = FormatSupport.canonical(letters, by_position)
      FormatSupport.build(report, index, FORMAT) { PFM.new(counts, alphabet, name: name, id: id) }
    end

    private def self.split_header(header : String?) : {String?, String}
      return {nil, ""} if header.nil? || header.empty?
      id, _, rest = header.partition(/\s+/)
      {id, rest.strip.presence || id}
    end
  end
end
