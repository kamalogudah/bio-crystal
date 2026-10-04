require "../data/na"

module Bio
  class Alignment
    # :nodoc:
    #
    # The set of symbols an alignment counts as gaps, as a 128-bit table of
    # ASCII codes. The default holds every printable ASCII symbol that is not
    # a letter, as BioRuby's `GAP_REGEXP` (`/[^a-zA-Z]/`) does.
    struct GapSet
      @low : UInt64
      @high : UInt64

      def initialize(symbols : String)
        @low = 0_u64
        @high = 0_u64
        symbols.each_char do |char|
          if !char.ascii? || char.ascii_letter? || char.ascii_whitespace? || char.ascii_control?
            raise ArgumentError.new("Gap symbols must be printable ASCII and not letters, not #{char.inspect}")
          end
          code = char.ord
          code < 64 ? (@low |= 1_u64 << code) : (@high |= 1_u64 << (code - 64))
        end
      end

      # Every printable ASCII symbol that is not a letter.
      def self.default : GapSet
        new(DEFAULT_SYMBOLS)
      end

      DEFAULT_SYMBOLS = String.build do |io|
        (0x21..0x7e).each { |code| io << code.chr unless code.chr.ascii_letter? }
      end

      def includes?(byte : UInt8) : Bool
        byte < 64 ? @low.bit(byte) == 1 : (byte < 128 && @high.bit(byte - 64) == 1)
      end

      def includes?(char : Char) : Bool
        char.ascii? && includes?(char.ord.to_u8)
      end

      # The symbols, in ASCII order.
      def to_s(io : IO) : Nil
        (0x21..0x7e).each { |code| io << code.chr if includes?(code.to_u8) }
      end
    end

    # One column of an alignment: the residue of each row at one position,
    # in row order, ported from BioRuby's `Bio::Alignment::Site`.
    #
    # ```
    # site = Bio::Alignment::Site.new("aac-")
    # site.has_gap?                                     # => true
    # site.remove_gaps.to_s                             # => "aac"
    # site.consensus_string(0.5)                        # => 'a'
    # site.remove_gaps.consensus_iupac                  # => 'm'
    # Bio::Alignment::Site.new("NEQK").match_line_amino # => ':'
    # ```
    #
    # A row shorter than the alignment reads as the alignment's `gap_char` in
    # the columns past its end. A site is an immutable value: `#remove_gaps`
    # returns a new one.
    #
    # ## Differences from BioRuby
    #
    # BioRuby's `Site` is a mutable `Array` of one-character strings and
    # `remove_gaps!` returns `nil` when nothing was removed. Here a site
    # holds its residues as one `String` and `#remove_gaps` always returns a
    # site; compare its size to see whether anything was removed.
    struct Site
      include Indexable(Char)

      # ClustalW's strongly conserved amino acid groups, as BioRuby lists them.
      STRONG_GROUPS = %w[STA NEQK NHQK NDEQ QHRK MILV MILF HY FYW]

      # ClustalW's weakly conserved amino acid groups, as BioRuby lists them.
      WEAK_GROUPS = %w[CSA ATV SAG STNK STPA SGND SNDEQK NDEQHK NEQHRK FVLIM HFY]

      # The residues, one byte per row, in row order.
      getter residues : String

      @gaps : GapSet

      # Builds a site from *residues*, one per row. *gap_symbols* lists the
      # symbols that count as gaps; `nil` counts every symbol that is not an
      # ASCII letter.
      #
      # Raises `ArgumentError` if *residues* holds a byte outside printable
      # ASCII (`!` to `~`), or *gap_symbols* holds a letter or a byte outside
      # printable ASCII.
      def self.new(residues : String, gap_symbols : String? = nil) : Site
        Alignment.check_residues(residues)
        new(residues, gap_symbols ? GapSet.new(gap_symbols) : GapSet.default)
      end

      # :nodoc:
      def initialize(@residues : String, @gaps : GapSet)
      end

      def_equals_and_hash @residues

      # Number of rows.
      def size : Int32
        @residues.bytesize
      end

      # :nodoc:
      def unsafe_fetch(index : Int) : Char
        @residues.to_unsafe[index].unsafe_chr
      end

      # Returns `true` if *char* counts as a gap here.
      def gap?(char : Char) : Bool
        @gaps.includes?(char)
      end

      # Returns `true` if any row has a gap here.
      def has_gap? : Bool
        @residues.each_byte.any? { |byte| @gaps.includes?(byte) }
      end

      # Returns the site without its gaps.
      def remove_gaps : Site
        return self unless has_gap?
        Site.new(String.build(size) do |io|
          @residues.each_byte { |byte| io.write_byte(byte) unless @gaps.includes?(byte) }
        end, @gaps)
      end

      # Returns the most frequent residue if at least *threshold* of the rows
      # hold it, or `nil` otherwise. A site whose rows all hold one residue
      # returns it whatever the threshold. Residues are compared
      # case-sensitively, and gaps count like residues: remove them first to
      # leave them out. Ties go to the residue found in the earliest row.
      #
      # ```
      # Bio::Alignment::Site.new("aacg").consensus_string(0.5) # => 'a'
      # Bio::Alignment::Site.new("acgt").consensus_string(0.5) # => nil
      # ```
      #
      # Returns `nil` for an empty site. Raises `ArgumentError` unless
      # *threshold* is between 0 and 1.
      def consensus_string(threshold : Float64 = 1.0) : Char?
        Alignment.check_threshold(threshold)
        return if empty?
        counts = StaticArray(Int32, 128).new(0)
        @residues.each_byte { |byte| counts[byte] += 1 }
        # Scanning in row order with a strict comparison gives a tie to the
        # residue that occurs first.
        best = @residues.to_unsafe[0]
        @residues.each_byte { |byte| best = byte if counts[byte] > counts[best] }
        return best.unsafe_chr if counts[best] == size
        best.unsafe_chr if size * threshold <= counts[best]
      end

      # Returns the IUPAC code that covers every residue of the site, in lower
      # case: `'m'` for `a` and `c`, `'v'` for `m` and `g`. `U` reads as `T`.
      # Returns `nil` if the site is empty or holds anything other than
      # nucleotide codes, gaps included.
      #
      # ```
      # Bio::Alignment::Site.new("ac").consensus_iupac # => 'm'
      # Bio::Alignment::Site.new("tu").consensus_iupac # => 't'
      # Bio::Alignment::Site.new("a-").consensus_iupac # => nil
      # ```
      def consensus_iupac : Char?
        return if empty?
        return unless @residues.each_char.all? { |char| NucleicAcid.valid?(char) }
        NucleicAcid.ambiguity_code(@residues)
      end

      # Returns the ClustalW conservation mark of an amino acid site:
      # *match_char* if every row holds the same residue, *strong_match_char*
      # if the residues all fall in one of `STRONG_GROUPS`,
      # *weak_match_char* if they fall in one of `WEAK_GROUPS`, and
      # *mismatch_char* otherwise or if any row has a gap. Case is ignored.
      def match_line_amino(*, match_char : Char = '*', strong_match_char : Char = ':',
                           weak_match_char : Char = '.', mismatch_char : Char = ' ') : Char
        return mismatch_char if has_gap? || empty?
        distinct = distinct_upcase
        return match_char if distinct.size == 1
        return strong_match_char if STRONG_GROUPS.any? { |group| distinct.all? { |char| group.includes?(char) } }
        return weak_match_char if WEAK_GROUPS.any? { |group| distinct.all? { |char| group.includes?(char) } }
        mismatch_char
      end

      # Returns *match_char* if every row holds the same nucleotide, ignoring
      # case, and *mismatch_char* otherwise or if any row has a gap.
      def match_line_nuc(*, match_char : Char = '*', mismatch_char : Char = ' ') : Char
        return mismatch_char if has_gap? || empty?
        distinct_upcase.size == 1 ? match_char : mismatch_char
      end

      # Writes the residues.
      def to_s(io : IO) : Nil
        io << @residues
      end

      def inspect(io : IO) : Nil
        io << "#<Bio::Alignment::Site " << @residues.inspect << '>'
      end

      private def distinct_upcase : Array(Char)
        @residues.upcase.chars.uniq!
      end
    end
  end
end
