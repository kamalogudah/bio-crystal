require "./format"
require "../meme/motif"

module Bio::Motif
  # MEME minimal motif format, the file MEME's `meme2meme` and
  # `jaspar2meme` write and MAST, FIMO, and Tomtom read.
  #
  # ```
  # MEME version 4
  #
  # ALPHABET= ACGT
  #
  # strands: + -
  #
  # Background letter frequencies
  # A 0.25 C 0.25 G 0.25 T 0.25
  #
  # MOTIF MA0004.1 Arnt
  # letter-probability matrix: alength= 4 w= 6 nsites= 20 E= 0
  #  0.2 0.8 0.0 0.0
  # ```
  #
  # Reading goes through `Bio::Meme::MotifFile`, so the matrices of a MEME
  # text report (`meme.txt`) are read as well. The probabilities become
  # counts by multiplying with `nsites` when the file gives it, and stay
  # frequencies (columns summing to 1) when not. The motif identifier is
  # `PFM#id`, the alternative name `PFM#name` (the identifier again if
  # there is none), and `E`, `llr`, and `URL` are kept in `PFM#attributes`
  # as `evalue`, `llr`, and `url`. The alphabet is the `ALPHABET=` line,
  # or ACGT for `alength= 4` and the twenty amino acids (`ACDEFGHIKLMNPQRSTVWY`)
  # for `alength= 20`; a custom alphabet block is a `Bio::ParseError`.
  #
  # `.write` writes probabilities with six decimals and `nsites` as the first
  # position's total rounded to a whole number, so a round trip of integer
  # counts is exact to six decimals of probability, not in the counts.
  #
  # Raises `Bio::ParseError` (format `MEME`) for what `Bio::Meme::MotifFile`
  # rejects and for an alphabet that does not fit the matrix.
  module MEME
    FORMAT = "MEME"

    # The protein alphabet MEME writes by default.
    PROTEIN = "ACDEFGHIKLMNPQRSTVWY"

    # Reads every motif of *input* (text or an `IO`).
    def self.read(input : String | IO) : Array(PFM)
      read_file(input).first
    end

    # Reads the motifs and the background frequencies of the file, `nil` for
    # a file that has none. A background with missing letters or a zero
    # frequency raises `Bio::ParseError`.
    def self.read_with_background(input : String | IO) : {Array(PFM), Background?}
      read_file(input)
    end

    # Reads the file at *path*.
    def self.open(path : Path | String) : Array(PFM)
      File.open(path, "rb") { |file| read(file) }
    end

    # Writes *motifs*, all in the alphabet of the first. *background*, if given, is
    # written as the file's background; its letters must be the
    # alphabet's. *strands* is `"+ -"` or `"+"` for nucleotide motifs and
    # not written for others. Raises `ArgumentError` for motifs in different
    # alphabets or no motifs.
    def self.write(motifs : Enumerable(PFM), io : IO, *, background : Background? = nil, strands : String = "+ -") : Nil
      list = motifs.to_a
      raise ArgumentError.new("No motifs to write") if list.empty?
      alphabet = list.first.alphabet
      raise ArgumentError.new("Motifs are in different alphabets") unless list.all? { |motif| motif.alphabet == alphabet }
      if background && background.alphabet.chars.sort != alphabet.chars.sort
        raise ArgumentError.new("Background letters #{background.alphabet.inspect} differ from the alphabet #{alphabet.inspect}")
      end
      io << "MEME version 4\n\nALPHABET= " << alphabet << "\n\n"
      io << "strands: " << strands << "\n\n" if list.first.nucleotide?
      if background
        io << "Background letter frequencies\n"
        io << alphabet.chars.map { |letter| "#{letter} #{"%.6f" % background[letter]}" }.join(' ') << "\n\n"
      end
      list.each do |motif|
        label = (motif.id || motif.name.presence || "motif").gsub(/\s+/, "_")
        io << "MOTIF " << label
        io << ' ' << motif.name.gsub(/\s+/, "_") if !motif.name.empty? && motif.name != motif.id
        io << "\nletter-probability matrix: alength= " << alphabet.size << " w= " << motif.width
        io << " nsites= " << motif.total(0).round.to_i64 << " E= " << (motif.attributes["evalue"]?.try(&.first?) || "0") << '\n'
        motif.width.times do |position|
          io << ' ' << motif.frequencies(position).map { |value| "%.6f" % value }.join("  ") << '\n'
        end
        io << '\n'
      end
    end

    # *motifs* as a string; see `.write`.
    def self.to_s(motifs : Enumerable(PFM), *, background : Background? = nil, strands : String = "+ -") : String
      String.build { |io| write(motifs, io, background: background, strands: strands) }
    end

    # A `Bio::Meme::Motif` as a PFM in *alphabet*.
    def self.from_meme(motif : Bio::Meme::Motif, alphabet : String) : PFM
      scale = motif.nsites.try { |sites| sites > 0 ? sites : nil } || 1.0
      attributes = {} of String => Array(String)
      motif.evalue.try { |value| attributes["evalue"] = [value.to_s] }
      motif.llr.try { |value| attributes["llr"] = [value.to_s] }
      motif.url.try { |value| attributes["url"] = [value] }
      counts = motif.probabilities.map { |row| row.map { |value| value * scale } }
      PFM.new(counts, alphabet, name: motif.alt_id || motif.id, id: motif.id, attributes: attributes)
    end

    private def self.read_file(input : String | IO) : {Array(PFM), Background?}
      file = Bio::Meme::MotifFile.new(input)
      motifs = file.motifs.map do |motif|
        alphabet = file.alphabet || default_alphabet(motif)
        if alphabet.size != (motif.probabilities.first?.try(&.size) || alphabet.size)
          raise ParseError.new("Alphabet #{alphabet.inspect} does not fit the matrix of #{motif.id}", format: FORMAT, entry_id: motif.id)
        end
        begin
          from_meme(motif, alphabet)
        rescue ex : ArgumentError
          raise ParseError.new(ex.message || "Invalid motif", format: FORMAT, entry_id: motif.id)
        end
      end
      background = nil
      unless file.background.empty?
        begin
          background = Background.new(file.background)
        rescue ex : ArgumentError
          raise ParseError.new("Invalid background: #{ex.message}", format: FORMAT)
        end
      end
      {motifs, background}
    end

    private def self.default_alphabet(motif : Bio::Meme::Motif) : String
      case size = motif.probabilities.first?.try(&.size)
      when  4 then "ACGT"
      when 20 then PROTEIN
      else
        raise ParseError.new("Motif #{motif.id} has #{size} letters and the file names no alphabet", format: FORMAT, entry_id: motif.id)
      end
    end
  end
end
