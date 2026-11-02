require "./db/rebase"
require "./restriction_enzyme/string_formatting"
require "./restriction_enzyme/single_strand"
require "./restriction_enzyme/double_stranded"
require "./restriction_enzyme/cut_range"
require "./restriction_enzyme/sequence_range"
require "./restriction_enzyme/analysis"

module Bio
  # Restriction enzymes and digests, ported from BioRuby's
  # `Bio::RestrictionEnzyme`.
  #
  # ```
  # rebase = Bio::REBASE.read("emboss_e.511", "emboss_r.511", "emboss_s.511")
  # ecori = Bio::RestrictionEnzyme.new(rebase, "EcoRI")
  # ecori.primary.with_cut_symbols # => "g^aattc"
  #
  # result = Bio::RestrictionEnzyme.cut("ttgaattcaagcttgg", ecori, "a^agctt")
  # fragments = result.as(Bio::RestrictionEnzyme::Fragments)
  # fragments.primary    # => ["aattca", "agcttgg", "ttg"]
  # fragments.complement # => ["aacttaa", "acc", "gttcga"] (3' to 5', in the primary's columns)
  # ```
  #
  # * `DoubleStranded` is an enzyme: its recognition site on both strands
  #   (`SingleStrand`, `SingleStrandComplement`) and its cuts, in enzyme
  #   notation or as indexes into the aligned site.
  # * `Analysis` finds every site in a sequence and returns the `Fragments`.
  # * `SequenceRange`, `CutRange`, and `CalculatedCuts` are the model the
  #   analysis is built on.
  #
  # Enzyme data comes from `Bio::REBASE`, read from local EMBOSS-format
  # files; nothing is bundled or downloaded.
  #
  # ## Differences from BioRuby
  #
  # * `Bio::RestrictionEnzyme` is a module, and `.new` returns a
  #   `DoubleStranded`, as BioRuby's does.
  # * `.rebase` and `.enzyme_name?` used a bundled YAML copy of REBASE; read
  #   your own with `Bio::REBASE.read` and pass it.
  # * The cut symbol is always `^`; `CutSymbol#set_cut_symbol` changed a
  #   global and is not ported.
  # * The `Range` namespace is gone: `SequenceRange`, `CutRange`,
  #   `VerticalCutRange`, `HorizontalCutRange`, `CutRanges`, and
  #   `CalculatedCuts` are directly under `Bio::RestrictionEnzyme`, so they
  #   do not hide Crystal's `Range`.
  # * `SortedNumArray` and `DenseIntArray`, BioRuby's internal sorted integer
  #   lists, are replaced by `Array` and `Set`.
  module RestrictionEnzyme
    # An enzyme from a pattern with cut symbols, or a pattern and cut pairs;
    # see `DoubleStranded.new`.
    def self.new(pattern : String | Sequence::NA, *pairs, name : String? = nil) : DoubleStranded
      DoubleStranded.new(pattern, *pairs, name: name)
    end

    # The enzyme of a REBASE entry.
    def self.new(enzyme : REBASE::Enzyme) : DoubleStranded
      DoubleStranded.new(enzyme)
    end

    # The enzyme named *name* in *rebase*, ignoring case. Raises `KeyError`
    # if there is none.
    def self.new(rebase : REBASE, name : String) : DoubleStranded
      entry = rebase[name]? || begin
        wanted = name.downcase
        found = rebase.enzymes.find(&.downcase.== wanted)
        found && rebase[found]
      end
      raise KeyError.new("No enzyme named #{name.inspect}") unless entry
      DoubleStranded.new(entry)
    end

    # Cuts *sequence* with *enzymes*; see `Analysis.cut`.
    def self.cut(sequence : String | Sequence::NA, *enzymes : DoubleStranded | String, rebase : REBASE? = nil,
                 max_permutations : Int32? = nil, view_ranges : Bool = false) : Fragments | Analysis::Status
      Analysis.cut(sequence, enzymes.to_a, rebase: rebase, max_permutations: max_permutations,
        view_ranges: view_ranges)
    end

    # :ditto:
    def self.cut(sequence : String | Sequence::NA, enzymes : Enumerable(DoubleStranded | String), *,
                 rebase : REBASE? = nil, max_permutations : Int32? = nil,
                 view_ranges : Bool = false) : Fragments | Analysis::Status
      Analysis.cut(sequence, enzymes, rebase: rebase, max_permutations: max_permutations, view_ranges: view_ranges)
    end
  end
end
