require "./format"

module Bio::Motif
  # Cluster-Buster motif files: `>name`, then one line per position with
  # the counts of A, C, G, and T, separated by white space.
  #
  # ```
  # >MA0004.1 Arnt
  # 4 16 0 0
  # 19 0 1 0
  # ```
  #
  # Lines starting with `#` and blank lines are skipped. The text after
  # `>` is `PFM#name`. Counts may be fractional. Matrices are ACGT only.
  #
  # Raises `Bio::ParseError` (format `ClusterBuster`) for a row that does not
  # have four numbers, a row before any `>`, a motif with no rows, and
  # a count that is negative or not a number. **Not verified against
  # Cluster-Buster itself:** the layout is the one other libraries read
  # and write, checked here against hand-written files only.
  module ClusterBuster
    FORMAT = "ClusterBuster"

    # Reads every motif of *input* (text or an `IO`).
    def self.read(input : String | IO) : Array(PFM)
      report = ReportText.read(input, FORMAT)
      motifs = [] of PFM
      name : String? = nil
      header = -1
      rows = [] of Array(Float64)
      finish = -> {
        if (label = name)
          raise report.error("Motif #{label.inspect} has no rows", header) if rows.empty?
          rows_now = rows.dup
          motifs << FormatSupport.build(report, header, FORMAT) { PFM.new(rows_now, "ACGT", name: label) }
        end
        rows.clear
      }
      while line = report.gets
        text = line.strip
        next if text.empty? || text.starts_with?('#')
        if text.starts_with?('>')
          finish.call
          name = text[1..].strip
          header = report.index - 1
        else
          raise report.error("A row of counts before any > line") unless name
          words = text.split
          raise report.error("A row has #{words.size} counts, expected 4 (A, C, G, T)") if words.size != 4
          rows << words.map { |word| FormatSupport.count(report, word) }
        end
      end
      finish.call
      motifs
    end

    # Reads the file at *path*.
    def self.open(path : Path | String) : Array(PFM)
      File.open(path, "rb") { |file| read(file) }
    end

    # Writes *motifs*, each followed by a blank line. Raises `ArgumentError`
    # for a motif that is not ACGT.
    def self.write(motifs : Enumerable(PFM), io : IO) : Nil
      motifs.each do |motif|
        raise ArgumentError.new("Cluster-Buster motifs are ACGT, not #{motif.alphabet.inspect}") unless motif.nucleotide?
        io << '>' << (motif.name.presence || motif.id || "motif") << '\n'
        motif.counts.each { |column| io << column.map { |value| FormatSupport.number(value) }.join(' ') << '\n' }
        io << '\n'
      end
    end

    # *motifs* as a string; see `.write`.
    def self.to_s(motifs : Enumerable(PFM)) : String
      String.build { |io| write(motifs, io) }
    end
  end
end
