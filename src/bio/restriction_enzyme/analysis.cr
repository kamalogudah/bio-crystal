require "../data/na"
require "../db/rebase"
require "../sequence/na"
require "./double_stranded"
require "./sequence_range"

module Bio
  module RestrictionEnzyme
    class DoubleStranded
      # The cuts of this enzyme at a site starting at *offset*: a
      # `SequenceRange` over the aligned site with a `VerticalCutRange` per
      # cut pair.
      def create_action_at(offset : Int32) : SequenceRange
        Analysis.action(aligned_strands.primary.size, index_pairs, offset)
      end
    end

    # Cuts a sequence with restriction enzymes and returns the fragments.
    #
    # ```
    # result = Bio::RestrictionEnzyme::Analysis.cut("cagagag", "ag^ag")
    # result.as(Bio::RestrictionEnzyme::Fragments).primary    # => ["ag", "cag"]
    # result.as(Bio::RestrictionEnzyme::Fragments).complement # => ["gtc", "tc"]
    # ```
    #
    # Each enzyme is a `DoubleStranded`, a pattern with cut symbols
    # (`"g^aattc"`), or an enzyme name looked up in *rebase*. Its recognition
    # site, with the `n` padding that reaches its cuts, is searched for at
    # every position, so overlapping sites are all found. An enzyme whose
    # site is not its own reverse complement is also searched for on the
    # complementary strand, cutting there in mirror image.
    #
    # Sites whose cuts do not reach another site are always cut. Where sites
    # compete (one site's cuts fall inside another's), cutting at one can
    # destroy the other, so `.cut` tries every order of the competing sites
    # and returns the distinct fragments of all of them, as from a partial
    # digest; `.cut_without_permutations` cuts every site.
    #
    # Fragments are in the order of the first ordering that gives them, each
    # in order along the sequence. Each has its primary strand and its
    # complementary strand in the same columns (3' to 5'), with spaces for
    # overhangs.
    #
    # ## Differences from BioRuby
    #
    # * Sites of non-palindromic enzymes on the complementary strand are cut;
    #   BioRuby searches the primary strand only and misses them.
    # * Enzyme names need a `Bio::REBASE` (*rebase*); no enzyme list is
    #   bundled.
    # * `.cut` returns a `Status` where BioRuby returned the symbols
    #   `:sequence_empty`, `:no_cuts_found`, and `:too_many_permutations`;
    #   options are named arguments instead of a hash.
    # * Circular sequences are not supported (nor are they in BioRuby).
    module Analysis
      # Why `.cut` returned no fragments.
      enum Status
        # The sequence is empty.
        SequenceEmpty
        # No enzyme has a site in the sequence.
        NoCutsFound
        # More competing sites than *max_permutations* allows.
        TooManyPermutations
      end

      # Cuts *sequence* with *enzymes*, trying every order of competing sites.
      #
      # Returns a `Status` if the sequence is empty, no enzyme has a site, or
      # there are more than *max_permutations* + 1 competing sites. The
      # orders tried grow as the factorial of the competing sites, so pass
      # *max_permutations* for long sequences with many sites.
      #
      # With *view_ranges*, each fragment has the positions of its strands
      # and fragments are not merged with equal ones from other orders.
      #
      # Raises `ArgumentError` for an enzyme string that is neither a name
      # in *rebase* nor a valid pattern.
      def self.cut(sequence : String | Sequence::NA, enzymes : Enumerable(DoubleStranded | String), *,
                   rebase : REBASE? = nil, max_permutations : Int32? = nil,
                   view_ranges : Bool = false) : Fragments | Status
        seq = Sequence::NA.new(sequence.to_s).seq
        return Status::SequenceEmpty if seq.empty?
        sometimes, always = actions(seq, enzymes, rebase)
        return Status::NoCutsFound if sometimes.empty? && always.empty?
        if max_permutations && sometimes.size > 1 && sometimes.size - 1 > max_permutations
          return Status::TooManyPermutations
        end
        ranges = if sometimes.size > 1
                   permute(sometimes.size).map { |order| ordered(seq.size, always, sometimes, order) }
                 else
                   [whole(seq.size, always + sometimes)]
                 end
        display(seq, ranges, view_ranges)
      end

      # :ditto:
      def self.cut(sequence : String | Sequence::NA, *enzymes : DoubleStranded | String, rebase : REBASE? = nil,
                   max_permutations : Int32? = nil, view_ranges : Bool = false) : Fragments | Status
        cut(sequence, enzymes.to_a, rebase: rebase, max_permutations: max_permutations, view_ranges: view_ranges)
      end

      # Cuts *sequence* at every site of *enzymes*, even where sites compete.
      # Returns no fragments for an empty sequence or no sites.
      def self.cut_without_permutations(sequence : String | Sequence::NA, enzymes : Enumerable(DoubleStranded | String),
                                        *, rebase : REBASE? = nil) : Fragments
        seq = Sequence::NA.new(sequence.to_s).seq
        return Fragments.new if seq.empty?
        sometimes, always = actions(seq, enzymes, rebase)
        all = sometimes + always
        return Fragments.new if all.empty?
        display(seq, [whole(seq.size, all)], false)
      end

      # :ditto:
      def self.cut_without_permutations(sequence : String | Sequence::NA, *enzymes : DoubleStranded | String,
                                        rebase : REBASE? = nil) : Fragments
        cut_without_permutations(sequence, enzymes.to_a, rebase: rebase)
      end

      # Every order of `0...count`, built by inserting each next number at
      # every position, as BioRuby does.
      def self.permute(count : Int32) : Array(Array(Int32))
        permutations = [[0]]
        (1...count).each do |value|
          grown = [] of Array(Int32)
          (value + 1).times do |position|
            permutations.each { |order| grown << order.dup.insert(position, value) }
          end
          permutations = grown
        end
        permutations
      end

      # :nodoc:
      def self.action(site_size : Int32, pairs : Array({Int32, Int32}), offset : Int32) : SequenceRange
        range = SequenceRange.new(offset, offset + site_size - 1, offset, offset + site_size - 1)
        pairs.each do |(primary, complement)|
          if complement >= primary
            range.add_cut_range(offset + primary, nil, nil, offset + complement)
          else
            range.add_cut_range(nil, offset + primary, offset + complement, nil)
          end
        end
        range
      end

      # The enzyme an argument of `.cut` names.
      private def self.enzyme(enzyme : DoubleStranded | String, rebase : REBASE?) : DoubleStranded
        return enzyme if enzyme.is_a?(DoubleStranded)
        if rebase && rebase.enzyme_name?(enzyme)
          RestrictionEnzyme.new(rebase, enzyme)
        else
          DoubleStranded.new(enzyme)
        end
      rescue error : ArgumentError
        hint = rebase ? "" : " (pass rebase: to look up enzyme names)"
        raise ArgumentError.new("#{enzyme.inspect} is not an enzyme name or pattern#{hint}: #{error.message}")
      end

      # The enzyme actions at every site, split into those that compete with
      # another site and those that do not.
      private def self.actions(seq : String, enzymes : Enumerable(DoubleStranded | String),
                               rebase : REBASE?) : {Array(SequenceRange), Array(SequenceRange)}
        all = [] of SequenceRange
        enzymes.each do |argument|
          enzyme = enzyme(argument, rebase)
          site = enzyme.aligned_strands.primary
          size = site.size
          locations(seq, NucleicAcid.to_re(site)).each do |offset|
            all << action(size, enzyme.index_pairs, offset)
          end
          next if enzyme.palindromic?
          # Turning the site around swaps the strands and reverses the
          # columns: a cut after column i becomes a cut after size - 2 - i.
          mirrored = enzyme.index_pairs.map { |(primary, complement)| {size - 2 - complement, size - 2 - primary} }
          reverse_site = Sequence::NA.new(site).reverse_complement.seq
          locations(seq, NucleicAcid.to_re(reverse_site)).each do |offset|
            all << action(size, mirrored, offset)
          end
        end
        competing = Set(Int32).new
        all.each_with_index do |current, i|
          next if current.cut_ranges.empty?
          ((i + 1)...all.size).each do |j|
            other = all[j]
            next if other.cut_ranges.empty?
            # Either action can destroy the other. Already competing sites
            # must still be compared, since they can compete with more sites.
            next unless other.cut_ranges.any? { |cut| destroys?(cut, current) } ||
                        current.cut_ranges.any? { |cut| destroys?(cut, other) }
            competing << i << j
          end
        end
        # In the order the competition was found, which orders the fragments.
        sometimes = competing.map { |i| all[i] }
        always = all.each_with_index.reject { |(_, i)| competing.includes?(i) }.map(&.[0]).to_a
        {sometimes, always}
      end

      # The start of every match of *pattern* in *seq*, overlapping ones
      # included.
      private def self.locations(seq : String, pattern : Regex) : Array(Int32)
        found = [] of Int32
        position = 0
        while match = pattern.match(seq, position)
          found << match.begin
          position = match.begin + 1
        end
        found
      end

      # The sequence cut by every action in *always*, then by the actions in
      # *sometimes* in *order*, skipping each one whose site an earlier cut
      # has destroyed.
      private def self.ordered(size : Int32, always : Array(SequenceRange), sometimes : Array(SequenceRange),
                               order : Array(Int32)) : SequenceRange
        range = whole(size, always)
        previous = [] of CutRange
        order.each do |id|
          action = sometimes[id]
          next if previous.any? { |cut_range| destroys?(cut_range, action) }
          range.add_cut_ranges(action.cut_ranges)
          previous.concat(action.cut_ranges)
        end
        range
      end

      # Returns `true` if *cut_range* cuts inside the site of *action*, but
      # not between its cuts.
      private def self.destroys?(cut_range : CutRange, action : SequenceRange) : Bool
        return false unless cut_range.is_a?(VerticalCutRange)
        span = cut_range.range || return false
        !(action.right <= span.begin || action.left > span.end ||
          (action.left > span.begin && action.right <= span.end))
      end

      private def self.whole(size : Int32, actions : Array(SequenceRange)) : SequenceRange
        range = SequenceRange.new(0, size - 1, 0, size - 1)
        actions.each { |action| range.add_cut_ranges(action.cut_ranges) }
        range
      end

      private def self.display(seq : String, ranges : Array(SequenceRange), view_ranges : Bool) : Fragments
        complement = Sequence::NA.new(seq).forward_complement.seq
        list = [] of Fragment
        ranges.each do |range|
          range.fragments.for_display(seq, complement).each do |fragment|
            list << (view_ranges ? fragment : Fragment.new(fragment.primary, fragment.complement))
          end
        end
        Fragments.new(view_ranges ? list : list.uniq)
      end
    end
  end

  class Sequence
    struct NA
      # Cuts this sequence with *enzymes*; see
      # `Bio::RestrictionEnzyme::Analysis.cut`.
      #
      # ```
      # na = Bio::Sequence::NA.new("cagagagccaggt")
      # na.cut_with_enzymes("ag^ag").as(Bio::RestrictionEnzyme::Fragments).primary # => ["ag", "agccaggt", "cag"]
      # ```
      def cut_with_enzymes(*enzymes : RestrictionEnzyme::DoubleStranded | String, rebase : REBASE? = nil,
                           max_permutations : Int32? = nil,
                           view_ranges : Bool = false) : RestrictionEnzyme::Fragments | RestrictionEnzyme::Analysis::Status
        RestrictionEnzyme::Analysis.cut(self, enzymes.to_a, rebase: rebase, max_permutations: max_permutations,
          view_ranges: view_ranges)
      end

      # Cuts this sequence with one enzyme; see `#cut_with_enzymes`.
      def cut_with_enzyme(enzyme : RestrictionEnzyme::DoubleStranded | String, rebase : REBASE? = nil,
                          max_permutations : Int32? = nil,
                          view_ranges : Bool = false) : RestrictionEnzyme::Fragments | RestrictionEnzyme::Analysis::Status
        cut_with_enzymes(enzyme, rebase: rebase, max_permutations: max_permutations, view_ranges: view_ranges)
      end
    end
  end
end
