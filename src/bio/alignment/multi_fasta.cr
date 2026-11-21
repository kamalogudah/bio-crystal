require "../errors"
require "../alignment"
require "../alignment/consensus"
require "../io/report_text"

module Bio
  class Alignment
    # An aligned multi-FASTA file, as MAFFT, MUSCLE, and ProbCons write by
    # default. BioRuby's `Bio::Alignment::MultiFastaFormat`.
    #
    # ```
    # mfa = Bio::Alignment::MultiFastaFormat.new(">s1 first\nAC-GT\n>s2\nACAGT\n")
    # mfa.entries            # => [{"s1 first", "AC-GT"}, {"s2", "ACAGT"}]
    # mfa.alignment.names    # => ["s1 first", "s2"]
    # mfa.alignment.alphabet # => Nucleotide
    # ```
    #
    # Each `>` line starts an entry; its text after `>`, trimmed, is the
    # entry's name, which keeps any spaces (writers shorten it to the first
    # word). Residue lines are joined with their whitespace removed. Lines
    # before the first `>` must be blank.
    #
    # The alignment's alphabet is *alphabet* if given, or else
    # `Alignment#guess_alphabet` (BioRuby guesses too, to pick between
    # `naseq` and `aaseq`). Rows may differ in length; `Alignment#aligned?`
    # tells whether they do not.
    #
    # Raises `Bio::ParseError` (format `aligned FASTA`) for text before the
    # first entry, an entry without a name, a residue outside printable
    # ASCII, or input without entries.
    class MultiFastaFormat
      # `{name, residues}` of each entry, in order.
      getter entries : Array({String, String})

      getter alignment : Alignment

      def initialize(input : String | IO, *, alphabet : Alphabet? = nil, format : String = "aligned FASTA")
        text = ReportText.read(input, format)
        @entries = [] of {String, String}
        name = nil
        residues = String::Builder.new
        while line = text.gets
          if line.starts_with?('>')
            @entries << {name, residues.to_s} if name
            name = line[1..].strip
            raise text.error("Entry without a name") if name.empty?
            residues = String::Builder.new
          elsif name
            line.each_char do |char|
              next if char.whitespace?
              raise text.error("Invalid residue #{char.inspect} in #{name}") unless Alignment.printable?(char)
              residues << char
            end
          elsif !line.blank?
            raise text.error("Text before the first '>' entry")
          end
        end
        @entries << {name, residues.to_s} if name
        raise ParseError.new("No FASTA entries", format: format) if @entries.empty?
        raw = Alignment.new(@entries, alphabet: alphabet)
        @alignment = alphabet ? raw : raw.copy_with(alphabet: raw.guess_alphabet)
      end

      # Reads the file at *path*.
      def self.open(path : Path | String, *, alphabet : Alphabet? = nil) : self
        File.open(path, "rb") { |file| new(file, alphabet: alphabet) }
      end

      # The number of entries.
      def size : Int32
        @entries.size
      end
    end
  end
end
