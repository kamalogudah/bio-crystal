module Bio
  # The strand of a double-stranded molecule that a `Span` lies on.
  #
  # ```
  # Bio::Strand.from_symbol('-')     # => Bio::Strand::Reverse
  # Bio::Strand::Forward.symbol      # => '+'
  # Bio::Strand::Reverse.opposite    # => Bio::Strand::Forward
  # Bio::Strand::Unstranded.opposite # => Bio::Strand::Unstranded
  # ```
  enum Strand
    # `+` in GFF and BED; an INSDC location outside `complement(...)`.
    Forward
    # `-` in GFF and BED; an INSDC location inside `complement(...)`.
    Reverse
    # `.` in GFF and BED: strand does not apply, as for a protein feature.
    Unstranded
    # `?` in GFF: the feature is stranded but the strand is not known.
    Unknown

    # Parses a GFF/BED strand column character (`+`, `-`, `.`, or `?`).
    #
    # Raises `ArgumentError` for any other character.
    def self.from_symbol(symbol : Char) : Strand
      case symbol
      when '+' then Forward
      when '-' then Reverse
      when '.' then Unstranded
      when '?' then Unknown
      else          raise ArgumentError.new("Invalid strand symbol #{symbol.inspect}")
      end
    end

    # The GFF strand column character for this strand.
    def symbol : Char
      case self
      in Forward    then '+'
      in Reverse    then '-'
      in Unstranded then '.'
      in Unknown    then '?'
      end
    end

    # The other strand. `Unstranded` and `Unknown` are their own opposites.
    def opposite : Strand
      case self
      in Forward             then Reverse
      in Reverse             then Forward
      in Unstranded, Unknown then self
      end
    end
  end

  # Whether a molecule is linear or circular, such as a plasmid or a
  # mitochondrial genome. See `Bio::Sequence#topology`.
  enum Topology
    Linear
    Circular
  end

  # A contiguous interval of a sequence, in **zero-based, half-open**
  # coordinates: `start` is the index of the first residue and `stop` is one
  # past the last, so `stop - start` is the length and `start == stop` is an
  # empty interval (a site between two residues).
  #
  # Every bio-crystal API uses these coordinates internally, matching Crystal's
  # `String` and `Range` indexing. File formats that count differently are
  # converted explicitly where they are parsed and written:
  #
  # | Format field | Convention | To a `Span` |
  # | --- | --- | --- |
  # | INSDC `a..b`, GFF3 `start`/`end`, SAM/VCF `POS` | one-based, closed | `Span.from_one_based(a, b)` |
  # | INSDC site `a^a+1` | between two bases | `Span.from_one_based(a + 1, a)` (empty) |
  # | BED `chromStart`/`chromEnd` | zero-based, half-open | `Span.new(chromStart, chromEnd)` |
  #
  # PDB residue numbers are author labels with insertion codes, not sequence
  # coordinates; they are modeled separately and never converted to a `Span`.
  #
  # ```
  # # INSDC "complement(<345..500)"
  # span = Bio::Span.from_one_based(345, 500, strand: Bio::Strand::Reverse,
  #   start_fuzziness: Bio::Span::Fuzziness::Before)
  # span.start        # => 344
  # span.stop         # => 500
  # span.size         # => 156
  # span.to_one_based # => {345, 500}
  # span.fuzzy?       # => true
  #
  # seq = Bio::Sequence.new("ACGTACGT")
  # seq[Bio::Span.new(2, 5).to_range].seq # => "GTA"
  # ```
  #
  # A span on another record, as in INSDC `J00194.1:100..202`, carries that
  # record's `accession`. A feature that crosses the origin of a circular
  # sequence (`Topology::Circular`) is two spans, as INSDC writes it:
  # `join(9..10,1..2)` on a 10 bp molecule is
  # `[Span.from_one_based(9, 10), Span.from_one_based(1, 2)]`. A single span
  # always has `start <= stop`. `Bio::Locations.parse` reads the full INSDC
  # location grammar (joins, orders, complements) into spans.
  #
  # Coordinates are `Int64` because some assemblies are longer than
  # `Int32::MAX`.
  struct Span
    # How exactly a span end is known.
    enum Fuzziness
      # The position is exact.
      Exact
      # INSDC `<`: the true position is at or before this one.
      Before
      # INSDC `>`: the true position is at or after this one.
      After
    end

    # Zero-based index of the first residue.
    getter start : Int64

    # Zero-based index one past the last residue.
    getter stop : Int64

    getter strand : Strand
    getter start_fuzziness : Fuzziness
    getter stop_fuzziness : Fuzziness

    # Accession of the record this span refers to, or `nil` for the record that
    # holds the span.
    getter accession : String?

    # Creates a span from zero-based, half-open coordinates.
    #
    # Raises `ArgumentError` unless `0 <= start <= stop`.
    def initialize(start : Int, stop : Int, *, @strand : Strand = Strand::Forward,
                   @start_fuzziness : Fuzziness = Fuzziness::Exact,
                   @stop_fuzziness : Fuzziness = Fuzziness::Exact, @accession : String? = nil)
      if start < 0 || stop < start
        raise ArgumentError.new("Invalid span #{start}...#{stop}: need 0 <= start <= stop")
      end
      @start = start.to_i64
      @stop = stop.to_i64
    end

    # Creates a span from one-based, closed coordinates, as used by INSDC, GFF,
    # SAM, and VCF: residues *first* through *last*, both included.
    #
    # `last == first - 1` gives an empty span just before residue *first*.
    # Raises `ArgumentError` if *first* is less than 1 or *last* is less than
    # `first - 1`.
    #
    # ```
    # Bio::Span.from_one_based(1, 1).to_range     # => 0...1
    # Bio::Span.from_one_based(124, 123).to_range # => 123...123 (INSDC "123^124")
    # ```
    def self.from_one_based(first : Int, last : Int, *, strand : Strand = Strand::Forward,
                            start_fuzziness : Fuzziness = Fuzziness::Exact,
                            stop_fuzziness : Fuzziness = Fuzziness::Exact,
                            accession : String? = nil) : Span
      raise ArgumentError.new("Invalid one-based position #{first}: must be at least 1") if first < 1
      if last < first - 1
        raise ArgumentError.new("Invalid one-based interval #{first}..#{last}: last must be at least first - 1")
      end
      new(first.to_i64 - 1, last, strand: strand, start_fuzziness: start_fuzziness,
        stop_fuzziness: stop_fuzziness, accession: accession)
    end

    # Returns `{first, last}`: the one-based, closed coordinates of this span.
    # The inverse of `.from_one_based`; an empty span gives `last == first - 1`.
    def to_one_based : {Int64, Int64}
      {@start + 1, @stop}
    end

    # Number of residues covered.
    def size : Int64
      @stop - @start
    end

    # Returns `true` for a zero-length span (a site between residues).
    def empty? : Bool
      @start == @stop
    end

    # Returns `true` if either end is not `Fuzziness::Exact`.
    def fuzzy? : Bool
      !@start_fuzziness.exact? || !@stop_fuzziness.exact?
    end

    # Returns `true` if this span refers to another record by `accession`.
    def remote? : Bool
      !@accession.nil?
    end

    # Returns `true` if the zero-based *position* lies inside this span.
    def includes?(position : Int) : Bool
      @start <= position < @stop
    end

    # The exclusive range `start...stop`, for indexing a `Bio::Sequence` or
    # `String`. It drops strand, fuzziness, and accession.
    def to_range : Range(Int64, Int64)
      @start...@stop
    end

    # Returns a copy with the given fields replaced, validated like `.new`.
    def copy_with(start : Int = @start, stop : Int = @stop, *, strand : Strand = @strand,
                  start_fuzziness : Fuzziness = @start_fuzziness,
                  stop_fuzziness : Fuzziness = @stop_fuzziness,
                  accession : String? = @accession) : Span
      Span.new(start, stop, strand: strand, start_fuzziness: start_fuzziness,
        stop_fuzziness: stop_fuzziness, accession: accession)
    end
  end
end
