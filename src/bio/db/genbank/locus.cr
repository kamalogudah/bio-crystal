module Bio
  class GenBank < NCBIDB
    # The fields of a GenBank or GenPept `LOCUS` line.
    #
    # ```
    # locus = Bio::GenBank::Locus.parse("LOCUS       SCU49845                5028 bp    DNA     linear   PLN 23-MAR-2010")
    # locus.entry_id # => "SCU49845"
    # locus.length   # => 5028
    # locus.natype   # => "DNA"
    # locus.circular # => "linear"
    # locus.division # => "PLN"
    # locus.date     # => "23-MAR-2010"
    # ```
    #
    # The line is read as whitespace-separated words rather than by column,
    # so both the current layout and the one before GenBank release 126.0
    # read the same, as do names longer than the 16 columns the layout gives
    # them. After the name, the length, and its unit (`bp`, `aa`, or `rc`),
    # each of the other fields is optional and they come in this order:
    #
    # | Field | Accepted words |
    # | --- | --- |
    # | strandedness (`#strand`) | `ss-`, `ds-`, or `ms-`, usually joined to the molecule type (`ds-DNA`) |
    # | molecule type (`#natype`) | a word ending in `NA`: `DNA`, `mRNA`, `snoRNA`, ... |
    # | topology (`#circular`) | `linear` or `circular` |
    # | division | three capital letters, such as `PLN` |
    # | date | `dd-MMM-yyyy`, such as `23-MAR-2010` |
    #
    # Each getter is `nil` when its field is absent. The method names are
    # BioRuby's.
    struct Locus
      # Units of `#length`: base pairs, amino acids, and the `rc` of
      # assembly records.
      UNITS = {"bp", "aa", "rc"}

      # Strandedness prefixes of the molecule type.
      STRANDS = {"ss-", "ds-", "ms-"}

      # :nodoc:
      DATE = /\A\d{1,2}-[A-Z]{3}-\d{4}\z/

      # :nodoc:
      DIVISION = /\A[A-Z]{3}\z/

      # The locus name, which GenBank uses as the entry ID.
      getter entry_id : String?

      # The length of the sequence in `#unit`s.
      getter length : Int64?

      # `"bp"`, `"aa"`, or `"rc"`.
      getter unit : String?

      # `"ss-"`, `"ds-"`, or `"ms-"`.
      getter strand : String?

      # The molecule type, for example `"DNA"` or `"mRNA"`.
      getter natype : String?

      # `"linear"` or `"circular"`.
      getter circular : String?

      # The GenBank division, for example `"PLN"`.
      getter division : String?

      # The date as written, for example `"23-MAR-2010"`.
      getter date : String?

      def initialize(@entry_id : String? = nil, @length : Int64? = nil, @unit : String? = nil, *,
                     @strand : String? = nil, @natype : String? = nil, @circular : String? = nil,
                     @division : String? = nil, @date : String? = nil)
      end

      def_equals_and_hash @entry_id, @length, @unit, @strand, @natype, @circular, @division, @date

      # Parses a `LOCUS` line.
      #
      # Raises `ArgumentError` at the first field that does not fit the table
      # above. See `.parse(line, &)` to keep going instead.
      def self.parse(line : String) : Locus
        parse(line) { |message| raise ArgumentError.new(message) }
      end

      # Parses a `LOCUS` line, yielding a message for each field that does
      # not fit the table above and leaving that field out. A missing name,
      # length, or unit leaves that getter `nil`.
      def self.parse(line : String, & : String ->) : Locus
        words = line.split
        unless words.first? == "LOCUS"
          yield "Expected a LOCUS line"
          return new
        end

        name = words[1]?
        length = words[2]?.try(&.to_i64?)
        unit = words[3]?
        if name.nil? || length.nil? || length < 0 || unit.nil? || !UNITS.includes?(unit)
          yield "Expected 'LOCUS name length bp|aa|rc'"
          return new(name, length, unit.try { |word| word if UNITS.includes?(word) })
        end

        optional_fields(words[4..], new(name, length, unit)) { |message| yield message }
      end

      # Reads the optional words after the unit, in table order, into *locus*.
      private def self.optional_fields(words : Array(String), locus : Locus, & : String ->) : Locus
        index = 0
        strand, natype, index = strand_and_type(words, index)
        circular, index = optional(words, index) { |word| word == "linear" || word == "circular" }
        division, index = optional(words, index) { |word| DIVISION.matches?(word) }
        date, index = optional(words, index) { |word| DATE.matches?(word) }
        if natype && !molecule_type?(natype)
          yield "Unexpected molecule type #{natype.inspect} on the LOCUS line"
          natype = nil
        end
        words[index..].each { |extra| yield "Unexpected word #{extra.inspect} on the LOCUS line" }
        new(locus.entry_id, locus.length, locus.unit, strand: strand, natype: natype, circular: circular,
          division: division, date: date)
      end

      # The strandedness prefix and molecule type at *index*: `ds-DNA`,
      # `ss-` alone, or a molecule type alone.
      private def self.strand_and_type(words : Array(String), index : Int32) : {String?, String?, Int32}
        word = words[index]? || return {nil, nil, index}
        if prefix = STRANDS.find { |candidate| word.starts_with?(candidate) }
          natype = word[prefix.size..].presence
          return {prefix, natype, index + 1} if natype
          natype, index = optional(words, index + 1) { |next_word| molecule_type?(next_word) }
          return {prefix, natype, index}
        end
        natype, index = optional(words, index) { |next_word| molecule_type?(next_word) }
        {nil, natype, index}
      end

      # The word at *index* and the next index if the block accepts it,
      # otherwise `nil` and *index*.
      private def self.optional(words : Array(String), index : Int32, & : String -> Bool) : {String?, Int32}
        word = words[index]?
        word && yield(word) ? {word, index + 1} : {nil, index}
      end

      # Returns `true` if *word* can be the molecule type of a `LOCUS` line.
      def self.molecule_type?(word : String) : Bool
        word.size >= 2 && word.ends_with?("NA") && word.each_char.all? { |char| char.ascii_alphanumeric? || char == '-' }
      end

      # The strandedness as `Bio::Sequence::Strandedness`, or `nil`.
      def strandedness : Bio::Sequence::Strandedness?
        case @strand
        when "ss-" then Bio::Sequence::Strandedness::Single
        when "ds-" then Bio::Sequence::Strandedness::Double
        when "ms-" then Bio::Sequence::Strandedness::Mixed
        end
      end

      # `Topology::Circular` for `circular`, otherwise `Topology::Linear`.
      def topology : Topology
        @circular == "circular" ? Topology::Circular : Topology::Linear
      end
    end
  end
end
