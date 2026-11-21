module Bio
  class Alignment
    # How a consensus treats gaps, BioRuby's `:gap_mode`.
    enum GapMode
      # Gaps count like residues (BioRuby's `0`): a column of mostly gaps
      # has a gap as its consensus string, and any gap makes the IUPAC
      # consensus missing.
      Count
      # Any gap in a column makes its consensus `gap_char` (BioRuby's `1`).
      Propagate
      # Gaps are left out (BioRuby's `-1`); a column of only gaps gives
      # `gap_char`.
      Ignore
    end

    # Returns one symbol per column: the result of the block for the column,
    # or *missing_char* where the block returns `nil`, with gaps handled as
    # *gap_mode* says. This is how `#consensus_string` and `#consensus_iupac`
    # are built.
    #
    # ```
    # aln = Bio::Alignment.new(["aa", "ac", "a-"])
    # aln.consensus_each_site(gap_mode: :propagate) { |site| site[0] } # => "a-"
    # ```
    def consensus_each_site(*, gap_mode : GapMode = GapMode::Count, missing_char : Char = @missing_char,
                            & : Site -> Char?) : String
      String.build(@length) do |io|
        each_site do |site|
          io << case gap_mode
          in .count?
            yield(site) || missing_char
          in .propagate?
            site.has_gap? ? @gap_char : (yield(site) || missing_char)
          in .ignore?
            residues = site.remove_gaps
            residues.empty? ? @gap_char : (yield(residues) || missing_char)
          end
        end
      end
    end

    # Returns the consensus: in each column, the residue held by at least
    # *threshold* of the rows (see `Site#consensus_string`), or
    # *missing_char*.
    #
    # ```
    # aln = Bio::Alignment.new(["ata", "aac", "aag", "aat"])
    # aln.consensus_string      # => "a??"
    # aln.consensus_string(0.5) # => "aa?"
    # ```
    #
    # Raises `ArgumentError` unless *threshold* is between 0 and 1.
    def consensus_string(threshold : Float64 = 1.0, *, gap_mode : GapMode = GapMode::Count,
                         missing_char : Char = @missing_char) : String
      Alignment.check_threshold(threshold)
      consensus_each_site(gap_mode: gap_mode, missing_char: missing_char, &.consensus_string(threshold))
    end

    # :ditto:
    def consensus(threshold : Float64 = 1.0, *, gap_mode : GapMode = GapMode::Count,
                  missing_char : Char = @missing_char) : String
      consensus_string(threshold, gap_mode: gap_mode, missing_char: missing_char)
    end

    # Returns the IUPAC consensus of a nucleotide alignment: in each column,
    # the code covering every residue (see `Site#consensus_iupac`), or
    # *missing_char* where a residue is not a nucleotide code.
    #
    # ```
    # aln = Bio::Alignment.new(["a-t", "acc"])
    # aln.consensus_iupac                       # => "a?y"
    # aln.consensus_iupac(gap_mode: :ignore)    # => "acy"
    # aln.consensus_iupac(gap_mode: :propagate) # => "a-y"
    # ```
    def consensus_iupac(*, gap_mode : GapMode = GapMode::Count, missing_char : Char = @missing_char) : String
      consensus_each_site(gap_mode: gap_mode, missing_char: missing_char, &.consensus_iupac)
    end

    # Returns the ClustalW conservation line of an amino acid alignment, one
    # mark per column (see `Site#match_line_amino`).
    def match_line_amino(*, match_char : Char = '*', strong_match_char : Char = ':',
                         weak_match_char : Char = '.', mismatch_char : Char = ' ') : String
      String.build(@length) do |io|
        each_site do |site|
          io << site.match_line_amino(match_char: match_char, strong_match_char: strong_match_char,
            weak_match_char: weak_match_char, mismatch_char: mismatch_char)
        end
      end
    end

    # Returns the conservation line of a nucleotide alignment, one mark per
    # column (see `Site#match_line_nuc`).
    def match_line_nuc(*, match_char : Char = '*', mismatch_char : Char = ' ') : String
      String.build(@length) do |io|
        each_site { |site| io << site.match_line_nuc(match_char: match_char, mismatch_char: mismatch_char) }
      end
    end

    # Returns `#match_line_amino` or `#match_line_nuc`, chosen by *type*, or
    # else by `#alphabet`, or else by `#guess_alphabet`.
    #
    # ```
    # aln = Bio::Alignment.new(["MNSA", "MHTL", "MQNV", "MKKW"])
    # aln.match_line                    # => "*:. "
    # aln.match_line(type: :nucleotide) # => "*   "
    # ```
    def match_line(*, type : Alphabet? = nil, match_char : Char = '*', strong_match_char : Char = ':',
                   weak_match_char : Char = '.', mismatch_char : Char = ' ') : String
      if (type || @alphabet || guess_alphabet).protein?
        match_line_amino(match_char: match_char, strong_match_char: strong_match_char,
          weak_match_char: weak_match_char, mismatch_char: mismatch_char)
      else
        match_line_nuc(match_char: match_char, mismatch_char: mismatch_char)
      end
    end

    # Guesses the alphabet as BioRuby's `match_line` does: `Protein` if any
    # row holds `E`, `F`, `I`, `L`, `P`, or `Q` (letters that are not
    # nucleotide codes), in either case, and `Nucleotide` otherwise.
    def guess_alphabet : Alphabet
      protein = @rows.any? do |row|
        row.seq.each_byte.any? { |byte| PROTEIN_ONLY.includes?(byte.unsafe_chr.upcase) }
      end
      protein ? Alphabet::Protein : Alphabet::Nucleotide
    end

    private PROTEIN_ONLY = {'E', 'F', 'I', 'L', 'P', 'Q'}
  end
end
