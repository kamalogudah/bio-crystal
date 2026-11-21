require "./read_only"
require "./sequence"
require "./alignment/site"

module Bio
  # A multiple sequence alignment: named rows of residues and gaps, read
  # column by column. Ported from the core of BioRuby's `Bio::Alignment`.
  #
  # ```
  # aln = Bio::Alignment.new({
  #   "human" => "ATGC-TAGCA",
  #   "chimp" => "ATGC-TAGCT",
  #   "mouse" => "ATGCATAG",
  # })
  # aln.size                    # => 3 (rows)
  # aln.length                  # => 10 (columns)
  # aln["mouse"].seq            # => "ATGCATAG"
  # aln.site(4).to_s            # => "--A"
  # aln.consensus_string        # => "ATGC?TAG??"
  # aln.consensus_iupac         # => "atgc?tag??"
  # aln.match_line              # => "**** ***  "
  # aln.normalize["mouse"].seq  # => "ATGCATAG--"
  # aln.slice(2, 3).sequences   # => ["GC-", "GC-", "GCA"]
  # aln.remove_all_gaps.lengths # => [9, 9, 8]
  # ```
  #
  # Writers are separate files, so a program that only needs the model does
  # not load them: `require "bio-crystal/bio/alignment/clustal"` (or
  # `fasta`, `phylip`, `msf`, `molphy`) adds the format to
  # `Bio::Alignment::Format` and `#output`. `require "bio-crystal"` loads them
  # all.
  #
  # ## Rows
  #
  # * An alignment is immutable. Every operation returns a new alignment with
  #   the same `alphabet`, `gap_char`, `missing_char`, and gap symbols.
  # * Rows keep the order they were given in. Each row has a `name`, and
  #   names are unique: a row given without a name, or with one already
  #   taken, is named by the next free serial number (`"0"`, `"1"`, ...),
  #   counting from at least its own index, as BioRuby's `store` does.
  # * Rows can be built from `String`s, `Bio::Sequence`s,
  #   `Bio::Sequence::NA`s, and `Bio::Sequence::AA`s. A `Bio::Sequence` is
  #   named by its `definition`, or else its `entry_id`, as in BioRuby; the
  #   name keeps any spaces, and writers shorten it to its first word by
  #   default. Residues are kept as each value holds them, so an `NA` is lower
  #   case and an `AA` upper case.
  # * Residues are printable ASCII bytes (`!` to `~`); anything else, such as
  #   whitespace or a line break, raises `ArgumentError`. Positions count
  #   bytes from 0.
  #
  # ## Lengths
  #
  # * Rows may differ in length; nothing is padded or cut when the alignment
  #   is built. `#length` is the length of the longest row, and `#aligned?`
  #   tells whether all rows have it.
  # * In a column past the end of a shorter row, that row reads as
  #   `gap_char`: in `#site`, consensus, match lines, `#lstrip`/`#rstrip`, and
  #   in every writer except FASTA, which writes rows as they are. `#normalize`
  #   pads every row to `#length` with `gap_char`.
  # * Slicing (`#slice`, `#subseq`, `#each_window`) takes columns of the
  #   alignment; a row shorter than a slice gives the part it has, which may
  #   be empty.
  #
  # ## Gaps
  #
  # * By default every symbol that is not an ASCII letter is a gap, as in
  #   BioRuby: `-` and `.`, but also `?`, `*`, `~`, and digits. Pass
  #   `gap_symbols:` to count only the given symbols, such as `"-."`.
  # * `gap_char` (`-`) is the symbol written where an alignment adds a gap,
  #   and must be one of the gap symbols. `missing_char` (`?`) is written
  #   where a consensus has no answer.
  #
  # ## Differences from BioRuby
  #
  # * BioRuby's alignment classes are a mutable `Hash` (`OriginalAlignment`,
  #   which `Bio::Alignment.new` builds) and `Array` (`SequenceArray`) that
  #   change their sequences in place. Here one immutable class covers both:
  #   build it from a list for serial names or from pairs for chosen names.
  #   The `!` methods return new alignments without `!` and never `nil`, and
  #   the methods that add, remove, or reorder rows (`store`, `<<`, `shift`,
  #   `delete`, `merge`, `purge`, ...) are replaced by building a new
  #   alignment from rows, for example with `#copy_with`.
  # * Names are always `String`s: BioRuby's serial keys are the integers `0`,
  #   `1`, ... and here they are `"0"`, `"1"`, ...
  # * BioRuby's `seqclass` (the Ruby class used for new sequences) is
  #   replaced by `#alphabet`, which records whether the rows are nucleotides
  #   or amino acids when that is known.
  # * Sites and slices outside the alignment raise `IndexError` rather than
  #   reading as gaps or `nil`.
  class Alignment
    # What the rows hold, when known.
    enum Alphabet
      Nucleotide
      Protein
    end

    # One named row of an alignment.
    struct Row
      # The row's name, unique within its alignment.
      getter name : String

      # The residues and gaps.
      getter seq : String

      # Raises `ArgumentError` if *seq* holds a byte outside printable ASCII.
      def initialize(@name : String, @seq : String)
        Alignment.check_residues(@seq)
      end

      # Number of residues and gaps.
      def size : Int32
        @seq.bytesize
      end

      # Returns the row as a `Bio::Sequence` with the name as its `entry_id`.
      def to_biosequence : Sequence
        Sequence.new(@seq, entry_id: @name)
      end

      def inspect(io : IO) : Nil
        io << "#<Bio::Alignment::Row " << @name.inspect << ' ' << @seq.inspect << '>'
      end
    end

    include Indexable(Row)

    # The default `gap_char`.
    GAP_CHAR = '-'

    # The default `missing_char`.
    MISSING_CHAR = '?'

    # The rows, in order.
    getter rows : Slice(Row)

    # Whether the rows are nucleotides or amino acids, or `nil` if unknown.
    # Without an explicit `alphabet:`, an alignment built only from
    # `Bio::Sequence::NA`s is `Nucleotide` and one built only from
    # `Bio::Sequence::AA`s is `Protein`.
    getter alphabet : Alphabet?

    # The symbol written where the alignment adds a gap.
    getter gap_char : Char

    # The symbol written where a consensus has no answer.
    getter missing_char : Char

    # The symbols counted as gaps, or `nil` for the default (every symbol
    # that is not an ASCII letter).
    getter gap_symbols : String?

    # The length of the longest row.
    getter length : Int32

    @gaps : GapSet
    @index : Hash(String, Int32)

    # Builds an alignment from *rows*, in order. Missing and duplicate names
    # are replaced as described in the type docs.
    #
    # Raises `ArgumentError` if *gap_char* is not a gap symbol, if
    # *missing_char* is not printable ASCII, or if *gap_symbols* holds a
    # letter or a byte outside printable ASCII.
    def initialize(rows : Enumerable(Row), *, @alphabet : Alphabet? = nil, @gap_char : Char = GAP_CHAR,
                   @missing_char : Char = MISSING_CHAR, @gap_symbols : String? = nil)
      @gaps = (symbols = @gap_symbols) ? GapSet.new(symbols) : GapSet.default
      raise ArgumentError.new("gap_char #{@gap_char.inspect} is not a gap symbol") unless @gaps.includes?(@gap_char)
      unless Alignment.printable?(@missing_char)
        raise ArgumentError.new("missing_char must be printable ASCII, not #{@missing_char.inspect}")
      end
      @rows = Bio.read_only(Alignment.name_rows(rows.map { |row| {row.name.as(String?), row.seq} }))
      @index = Hash(String, Int32).new(initial_capacity: @rows.size)
      @rows.each_with_index { |row, index| @index[row.name] = index }
      @length = @rows.max_of?(&.size) || 0
    end

    # Builds an alignment from *sequences* (`String`, `Bio::Sequence`,
    # `Bio::Sequence::NA`, or `Bio::Sequence::AA` values), named as described
    # in the type docs.
    #
    # ```
    # Bio::Alignment.new(["ac-g", "actg"]).names                  # => ["0", "1"]
    # Bio::Alignment.new([Bio::Sequence::NA.new("ACG")]).alphabet # => Nucleotide
    # ```
    def self.new(sequences : Enumerable(T), *, alphabet : Alphabet? = nil, gap_char : Char = GAP_CHAR,
                 missing_char : Char = MISSING_CHAR, gap_symbols : String? = nil) : Alignment forall T
      {% unless T.union_types.all? { |type| [String, ::Bio::Sequence, ::Bio::Sequence::NA, ::Bio::Sequence::AA].includes?(type) } %}
        {% raise "Bio::Alignment rows must be String, Bio::Sequence, Bio::Sequence::NA, or Bio::Sequence::AA, not #{T}" %}
      {% end %}
      build(sequences.map { |value| {name_of(value), value} }, alphabet, gap_char, missing_char, gap_symbols)
    end

    # Builds an alignment from `{name, sequence}` pairs, such as a `Hash`, in
    # order. A `nil` name is taken from the value, as for a list.
    #
    # ```
    # Bio::Alignment.new({"a" => "ac-g", "b" => "actg"}).names # => ["a", "b"]
    # ```
    def self.new(pairs : Enumerable({K, V}), *, alphabet : Alphabet? = nil, gap_char : Char = GAP_CHAR,
                 missing_char : Char = MISSING_CHAR, gap_symbols : String? = nil) : Alignment forall K, V
      {% unless V.union_types.all? { |type| [String, ::Bio::Sequence, ::Bio::Sequence::NA, ::Bio::Sequence::AA].includes?(type) } %}
        {% raise "Bio::Alignment rows must be String, Bio::Sequence, Bio::Sequence::NA, or Bio::Sequence::AA, not #{V}" %}
      {% end %}
      {% unless K.union_types.all? { |type| type == String || type == Nil } %}
        {% raise "Bio::Alignment row names must be String or nil, not #{K}" %}
      {% end %}
      build(pairs.map { |(name, value)| {name || name_of(value), value} }, alphabet, gap_char, missing_char, gap_symbols)
    end

    private def self.build(pairs : Array({String?, V}), alphabet, gap_char, missing_char, gap_symbols) : Alignment forall V
      rows = name_rows(pairs.map { |(name, value)| {name, residues_of(value)} })
      new(rows, alphabet: alphabet || alphabet_of(pairs.map(&.[1])), gap_char: gap_char,
        missing_char: missing_char, gap_symbols: gap_symbols)
    end

    # :nodoc:
    #
    # Names rows as BioRuby's `store` does: a row without a name, or with
    # one already taken, gets the next serial number not taken, counting
    # from at least its own index.
    def self.name_rows(pairs : Enumerable({String?, String})) : Array(Row)
      taken = Set(String).new
      serial = 0
      rows = [] of Row
      pairs.each_with_index do |(name, seq), index|
        if name.nil? || taken.includes?(name)
          serial = index if index > serial
          while taken.includes?(serial.to_s)
            serial += 1
          end
          name = serial.to_s
        end
        taken << name
        rows << Row.new(name, seq)
      end
      rows
    end

    private def self.name_of(value : String | Sequence::NA | Sequence::AA) : String?
      nil
    end

    private def self.name_of(value : Sequence) : String?
      value.definition.presence || value.entry_id.presence
    end

    private def self.residues_of(value : String) : String
      value
    end

    private def self.residues_of(value : Sequence | Sequence::NA | Sequence::AA) : String
      value.seq
    end

    private def self.alphabet_of(values : Array) : Alphabet?
      return if values.empty?
      return Alphabet::Nucleotide if values.all?(Sequence::NA)
      Alphabet::Protein if values.all?(Sequence::AA)
    end

    def_equals_and_hash @rows, @alphabet, @gap_char, @missing_char, @gap_symbols

    # Returns a copy with the given rows or settings replaced. Rows are
    # renamed as by `.new`.
    def copy_with(rows : Enumerable(Row) = @rows, *, alphabet : Alphabet? = @alphabet,
                  gap_char : Char = @gap_char, missing_char : Char = @missing_char,
                  gap_symbols : String? = @gap_symbols) : Alignment
      Alignment.new(rows, alphabet: alphabet, gap_char: gap_char, missing_char: missing_char,
        gap_symbols: gap_symbols)
    end

    # Number of rows.
    def size : Int32
      @rows.size
    end

    # :nodoc:
    def unsafe_fetch(index : Int) : Row
      @rows.unsafe_fetch(index)
    end

    # Returns the row named *name*. Raises `KeyError` if there is none.
    def [](name : String) : Row
      self[name]? || raise KeyError.new("No row named #{name.inspect}")
    end

    # Returns the row named *name*, or `nil`.
    def []?(name : String) : Row?
      @index[name]?.try { |index| @rows[index] }
    end

    # Returns `true` if a row is named *name*.
    def has_name?(name : String) : Bool
      @index.has_key?(name)
    end

    # The row names, in order.
    def names : Array(String)
      map(&.name)
    end

    # The residues of each row, in order.
    def sequences : Array(String)
      map(&.seq)
    end

    # The length of each row, in order.
    def lengths : Array(Int32)
      map(&.size)
    end

    # Returns `true` if every row is `#length` long.
    def aligned? : Bool
      @rows.all? { |row| row.size == @length }
    end

    # Returns `true` if *char* counts as a gap in this alignment.
    def gap?(char : Char) : Bool
      @gaps.includes?(char)
    end

    # Returns the column at *position*, counted from 0 (negative positions
    # count from the end). Rows that end before it read as `gap_char`.
    #
    # Raises `IndexError` if *position* is outside the alignment.
    def site(position : Int) : Site
      position += @length if position < 0
      raise IndexError.new("Site #{position} is outside an alignment of #{@length} columns") unless 0 <= position < @length
      site_at(position)
    end

    # Yields each column, from the first.
    def each_site(& : Site ->) : Nil
      @length.times { |position| yield site_at(position) }
    end

    # Yields the columns from *start* to *stop*, both included, *step*
    # columns apart; a negative *step* goes backwards.
    #
    # Raises `ArgumentError` if *step* is 0 and `IndexError` if *start* or
    # *stop* is outside the alignment.
    def each_site_step(start : Int, stop : Int, step : Int = 1, & : Site ->) : Nil
      raise ArgumentError.new("Step must not be 0") if step == 0
      {start, stop}.each do |position|
        raise IndexError.new("Site #{position} is outside an alignment of #{@length} columns") unless 0 <= position < @length
      end
      start.step(to: stop, by: step) { |position| yield site_at(position) }
    end

    # Returns every column, in order.
    def sites : Array(Site)
      Array(Site).new(@length) { |position| site_at(position) }
    end

    # Returns the result of the block for each column, in order.
    def collect_each_site(& : Site -> U) : Array(U) forall U
      Array(U).new(@length) { |position| yield site_at(position) }
    end

    # Returns the rows as `Bio::Sequence`s named by their `entry_id`.
    def to_biosequences : Array(Sequence)
      map(&.to_biosequence)
    end

    def inspect(io : IO) : Nil
      io << "#<Bio::Alignment " << size << " rows, " << @length << " columns>"
    end

    private def site_at(position : Int32) : Site
      gap = @gap_char.ord.to_u8
      residues = String.new(size) do |buffer|
        @rows.each_with_index do |row, index|
          buffer[index] = position < row.size ? row.seq.to_unsafe[position] : gap
        end
        {size, size}
      end
      Site.new(residues, @gaps)
    end

    # :nodoc:
    def self.check_residues(residues : String) : Nil
      residues.each_byte do |byte|
        next if 0x21 <= byte <= 0x7e
        raise ArgumentError.new("Alignment residues must be printable ASCII, not #{byte.unsafe_chr.inspect}")
      end
    end

    # :nodoc:
    def self.printable?(char : Char) : Bool
      0x21 <= char.ord <= 0x7e
    end

    # :nodoc:
    def self.check_threshold(threshold : Float64) : Nil
      return if 0.0 <= threshold <= 1.0
      raise ArgumentError.new("Threshold must be between 0 and 1, not #{threshold}")
    end
  end
end

require "./alignment/edit"
require "./alignment/consensus"
require "./alignment/info"
