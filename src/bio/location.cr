require "./errors"
require "./coordinates"
require "./read_only"

module Bio
  # An INSDC location string that could not be parsed or does not fit the
  # sequence it was checked against.
  #
  # `location` is the text being parsed and `column` the one-based character
  # position of the offending token in it. The message quotes the text (an
  # excerpt around `column` when it is long) and names the column:
  #
  # ```text
  # Expected ',' or ')' after a location at column 10 of "join(1..2 3..4)" (format INSDC location)
  # ```
  #
  # A feature-table reader can rescue this error and raise one that adds its
  # own line number and entry ID.
  class LocationError < ParseError
    FORMAT_NAME = "INSDC location"

    # The location text being parsed.
    getter location : String

    # One-based character position of the offending token in `location`.
    getter column : Int32

    def initialize(message : String, @location : String, @column : Int32)
      super("#{message} at column #{@column} of #{LocationError.excerpt(@location, @column)}",
        format: FORMAT_NAME)
    end

    # :nodoc:
    # Quotes *text*, cut to about 60 characters around *column* when longer.
    def self.excerpt(text : String, column : Int32) : String
      return text.inspect if text.size <= 60
      first = (column - 31).clamp(0, text.size - 60)
      snippet = text[first, 60].inspect
      prefix = first > 0 ? "..." : ""
      suffix = first + 60 < text.size ? "..." : ""
      "#{prefix}#{snippet}#{suffix}"
    end
  end

  # One position or interval of an INSDC location: a range (`340..565`), a
  # single base (`467`), or a site between two bases (`123^124`), with what
  # the location string says about it.
  #
  # `span` holds the residues in **zero-based, half-open** coordinates (see
  # `Bio::Span`); this type only remembers how INSDC wrote them, so that
  # `#to_s` gives the same text back:
  #
  # | INSDC | `kind` | `span.to_range` |
  # | --- | --- | --- |
  # | `340..565` | `Range` | `339...565` |
  # | `467` | `Base` | `466...467` |
  # | `123^124` | `Site` | `123...123` (empty) |
  # | `10^1` on a circular 10 bp molecule | `OriginSite` | `10...10` (empty) |
  #
  # The rest of the INSDC syntax maps to `span` fields: `<` and `>` to its
  # fuzziness, `complement(...)` to `Strand::Reverse`, and an `ACC.1:` prefix to
  # its `accession`. `replace(location,"seq")` sets `replacement`.
  #
  # ```
  # loc = Bio::Locations.parse("complement(<345..500)").first
  # loc.span.to_range # => 344...500
  # loc.strand        # => Bio::Strand::Reverse
  # loc.fuzzy?        # => true
  # loc.to_s          # => "complement(<345..500)"
  # ```
  struct Location
    # How INSDC wrote a location.
    enum Kind
      # `a..b`: residues *a* through *b*.
      Range
      # `a`: the single residue *a*.
      Base
      # `a^b` with `b == a + 1`: the site between residues *a* and *b*.
      Site
      # `n^1` on a circular molecule of *n* residues: the site between the last
      # residue and the first. Its span is the empty span `n...n`.
      OriginSite
    end

    getter span : Span
    getter kind : Kind

    # The sequence of an INSDC `replace(location,"sequence")`, or `nil` for a
    # location without one. `""` is a deletion.
    getter replacement : String?

    delegate start, stop, size, empty?, strand, accession, remote?, fuzzy?,
      start_fuzziness, stop_fuzziness, to_one_based, to_range, to: @span

    # Creates a location of *kind* covering *span*.
    #
    # Raises `ArgumentError` if *span* does not fit *kind*: a `Range` must not
    # be empty, a `Base` covers one residue with at most one fuzzy end, a
    # `Site` or `OriginSite` is empty and exact, and an `OriginSite` follows
    # residue 1 or later.
    def initialize(@span : Span, @kind : Kind = Kind::Range, @replacement : String? = nil)
      case @kind
      in .range?
        raise ArgumentError.new("A range location needs a non-empty span, got #{span_text}") if @span.empty?
      in .base?
        raise ArgumentError.new("A single-base location needs a one-residue span, got #{span_text}") unless @span.size == 1
        if !@span.start_fuzziness.exact? && !@span.stop_fuzziness.exact?
          raise ArgumentError.new("A single-base location can have only one fuzzy end")
        end
      in .site?, .origin_site?
        raise ArgumentError.new("A site location needs an empty span, got #{span_text}") unless @span.empty?
        raise ArgumentError.new("A site location cannot be fuzzy") if @span.fuzzy?
        if @kind.origin_site? && @span.start == 0
          raise ArgumentError.new("An origin site needs a sequence of at least one residue")
        end
      end
    end

    def_equals_and_hash @span, @kind, @replacement

    # Returns `true` for a site between two residues (`Site` or `OriginSite`).
    def site? : Bool
      @kind.site? || @kind.origin_site?
    end

    # Returns a copy with the given fields replaced, validated like `.new`.
    def copy_with(span : Span = @span, kind : Kind = @kind, replacement : String? = @replacement) : Location
      Location.new(span, kind, replacement)
    end

    # Writes this location in INSDC syntax: one-based, with any `<`/`>`,
    # accession prefix, `complement(...)` (for `Strand::Reverse` only), and
    # `replace(...)`.
    def to_s(io : IO) : Nil
      io << "replace(" if @replacement
      io << "complement(" if @span.strand.reverse?
      if accession = @span.accession
        io << accession << ':'
      end
      first, last = @span.to_one_based
      case @kind
      in .range?
        Location.write_fuzziness(io, @span.start_fuzziness)
        io << first << ".."
        Location.write_fuzziness(io, @span.stop_fuzziness)
        io << last
      in .base?
        fuzziness = @span.start_fuzziness.exact? ? @span.stop_fuzziness : @span.start_fuzziness
        Location.write_fuzziness(io, fuzziness)
        io << first
      in .site?
        io << last << '^' << first
      in .origin_site?
        io << last << "^1"
      end
      io << ')' if @span.strand.reverse?
      if replacement = @replacement
        io << ",\"" << replacement << "\")"
      end
    end

    # :nodoc:
    def self.write_fuzziness(io : IO, fuzziness : Span::Fuzziness) : Nil
      case fuzziness
      in .exact?
      in .before? then io << '<'
      in .after?  then io << '>'
      end
    end

    # Returns a copy on the opposite strand.
    protected def complemented : Location
      copy_with(span: @span.copy_with(strand: @span.strand.opposite))
    end

    private def span_text : String
      "#{@span.start}...#{@span.stop}"
    end
  end

  # A full INSDC location expression, as written in a GenBank or EMBL feature
  # table: one `Bio::Location` or a `join(...)` or `order(...)` of nested
  # expressions, any of which may be wrapped in `complement(...)`.
  #
  # `.parse` converts the one-based, closed INSDC positions to zero-based,
  # half-open `Bio::Span`s, and `#to_s` converts back. The tree keeps the
  # structure of the text, so `parse(text).to_s == text` for any text in the
  # supported grammar written without spaces (see `.parse`).
  #
  # As an `Enumerable(Location)` it yields the leaf locations in biological
  # order, 5' to 3' along the feature, with each `complement(...)` applied:
  # `complement(join(a,b))` yields `complement(b)` then `complement(a)`, as
  # INSDC defines it.
  #
  # ```
  # cds = Bio::Locations.parse("complement(join(1..3,7..9))")
  # cds.join?       # => true
  # cds.complement? # => true
  # cds.spans       # => [Span 6...9 reverse, Span 0...3 reverse]
  # cds.strand      # => Bio::Strand::Reverse
  # cds.to_s        # => "complement(join(1..3,7..9))"
  #
  # na = Bio::Sequence::NA.new("atgcccttt")
  # na.splice(cds).seq # => "aaacat"
  # ```
  class Locations
    include Enumerable(Location)

    # How the elements of a compound location combine.
    enum Operator
      # `join(...)`: the elements are joined into one contiguous feature.
      Join
      # `order(...)`: the elements are in this order, but nothing says they
      # are joined.
      Order
    end

    # An element of a compound location: a leaf or a nested expression.
    alias Element = Location | Locations

    # Deepest nesting of `join`, `order`, `complement`, and `replace` that
    # `.parse` accepts, so malicious input cannot exhaust the stack.
    MAX_DEPTH = 256

    # `join` or `order`, or `nil` for a single location.
    getter operator : Operator?

    # Whether the whole `join`/`order` is wrapped in `complement(...)`. A
    # single location carries its strand in its `span` instead.
    getter? complement : Bool

    # The elements as written: unlike `#each`, it does not apply the
    # `complement` of this expression to them.
    getter elements : Slice(Element)

    # Creates a `join(...)` or `order(...)` of *elements*, wrapped in
    # `complement(...)` if *complement* is `true`.
    #
    # Raises `ArgumentError` if *elements* is empty.
    def initialize(operator : Operator, elements : Enumerable(Element), *, complement : Bool = false)
      @operator = operator
      @complement = complement
      @elements = Bio.read_only(elements.map(&.as(Element)))
      raise ArgumentError.new("#{operator.to_s.downcase}(...) needs at least one element") if @elements.empty?
    end

    # Creates the expression for the single *location*.
    def initialize(location : Location)
      @operator = nil
      @complement = false
      @elements = Bio.read_only([location] of Element)
    end

    def_equals_and_hash @operator, @complement, @elements

    # Parses the INSDC location *text*.
    #
    # Positions are one-based and closed, as INSDC writes them, and become
    # zero-based, half-open spans: `5..9` is `Span.new(4, 9)`, `5` is
    # `Span.new(4, 5)`, and the site `5^6` is the empty `Span.new(5, 5)`.
    #
    # Supported syntax:
    #
    # - ranges `a..b`, single bases `a`, and sites `a^b` (where `b == a + 1`);
    # - fuzzy ends `<a` and `>b` (on either end of a range);
    # - remote positions `ACC.1:a..b`;
    # - `join(...)`, `order(...)`, and `complement(...)`, nested to any depth up
    #   to `MAX_DEPTH`;
    # - `replace(location,"sequence")` around a single location.
    #
    # Spaces and line breaks between tokens are ignored, so a location
    # continued over several feature-table lines can be passed as read.
    #
    # On a circular molecule (*topology* `Circular`), a range may cross the
    # origin: with *sequence_length* given, `9..2` on a 10 bp molecule becomes
    # `join(9..10,1..2)`, and the origin site `10^1` is accepted. When
    # *sequence_length* is given, positions past it raise.
    #
    # Within-positions (`(102.110)`, `102.110`), `one-of(...)`, `gap(...)`,
    # `bond(...)`, and `group(...)` are not supported.
    #
    # Raises `Bio::LocationError`, with the column of the problem, for
    # malformed or unsupported text.
    #
    # ```
    # Bio::Locations.parse("J00194.1:100..202").first.span.accession # => "J00194.1"
    # Bio::Locations.parse("join(9..10,1..2)").spans.map(&.to_range) # => [8...10, 0...2]
    # Bio::Locations.parse("9..2", topology: :circular, sequence_length: 10).to_s
    # # => "join(9..10,1..2)"
    # Bio::Locations.parse("join(1..2")
    # # raises Bio::LocationError: Expected ',' or ')' after a location at column 10 of "join(1..2" ...
    # ```
    def self.parse(text : String, *, topology : Topology = Topology::Linear,
                   sequence_length : Int? = nil) : Locations
      Parser.new(text, topology, sequence_length.try(&.to_i64)).parse
    end

    # Returns `true` for `join(...)`.
    def join? : Bool
      @operator == Operator::Join
    end

    # Returns `true` for `order(...)`.
    def order? : Bool
      @operator == Operator::Order
    end

    # Yields each leaf location in biological order with its strand resolved.
    # See the type documentation.
    def each(& : Location ->) : Nil
      to_a.each { |location| yield location }
    end

    # The leaf locations in biological order, as yielded by `#each`.
    def to_a : Array(Location)
      leaves = [] of Location
      collect_leaves(leaves, false)
      leaves
    end

    protected def collect_leaves(leaves : Array(Location), flip : Bool) : Nil
      flip ^= @complement
      elements = flip ? @elements.reverse_each : @elements.each
      elements.each do |element|
        case element
        in Location  then leaves << (flip ? element.complemented : element)
        in Locations then element.collect_leaves(leaves, flip)
        end
      end
    end

    # Returns the leaf location at *index* in biological order.
    #
    # Raises `IndexError` if out of bounds.
    def [](index : Int) : Location
      to_a[index]
    end

    # The span of each leaf location, in biological order. Pass them to
    # `Bio::Sequence::Common#splice`, or the expression itself.
    def spans : Array(Span)
      map(&.span)
    end

    # The strand shared by every leaf, or `nil` if they differ.
    def strand : Strand?
      strands = map(&.strand).uniq!
      strands.size == 1 ? strands.first : nil
    end

    # Returns `true` if any leaf has a fuzzy end.
    def fuzzy? : Bool
      any?(&.fuzzy?)
    end

    # Returns `true` if any leaf is on another record.
    def remote? : Bool
      any?(&.remote?)
    end

    # Total number of residues covered by the leaves, local and remote. Sites
    # count zero.
    def length : Int64
      sum(0_i64, &.size)
    end

    # The smallest span from the first to the last residue of the local
    # (non-remote) leaves, on this expression's `strand` (`Unknown` if mixed),
    # or `nil` if every leaf is remote.
    #
    # Like BioRuby's `Locations#span`, it ignores topology: for a feature that
    # crosses the origin, such as `join(9..10,1..2)`, it is the whole
    # molecule, `0...10`.
    def bounds : Span?
      local = reject(&.remote?)
      return if local.empty?
      Span.new(local.min_of(&.start), local.max_of(&.stop), strand: strand || Strand::Unknown)
    end

    # Returns this expression wrapped in `complement(...)`.
    protected def complemented : Locations
      operator = @operator
      return Locations.new(@elements.first.as(Location).complemented) unless operator
      Locations.new(operator, @elements, complement: !@complement)
    end

    # Writes this expression in INSDC syntax.
    def to_s(io : IO) : Nil
      operator = @operator
      unless operator
        io << @elements.first
        return
      end
      io << "complement(" if @complement
      io << (operator.join? ? "join(" : "order(")
      @elements.join(io, ',')
      io << ')'
      io << ')' if @complement
    end

    def inspect(io : IO) : Nil
      io << "#<Bio::Locations " << self << '>'
    end

    # A recursive-descent parser over a stream of `Token`s.
    private class Parser
      enum TokenType
        Number
        Word
        String
        Range # ..
        Dot   # .
        Caret
        Less
        Greater
        LParen
        RParen
        Comma
        Colon
        EOF
      end

      record Token, type : TokenType, text : String, index : Int32

      @tokens : Array(Token)
      @position = 0
      # The tokenizer's place in `@text`. `Char::Reader` is a struct, so it is
      # kept here rather than passed to helpers, which would advance a copy.
      @reader : Char::Reader
      # Characters before `@reader.pos`, counted as the tokenizer advances:
      # converting a byte index to a character index rescans the text, which
      # made long locations quadratic.
      @chars = 0

      def initialize(@text : String, @topology : Topology, @sequence_length : Int64?)
        @reader = Char::Reader.new(@text)
        @tokens = tokenize
      end

      def parse : Locations
        error("Empty location", 0) if current.type.eof?
        element, _ = parse_expression(0)
        expect_end
        element.is_a?(Location) ? Locations.new(element) : element
      end

      # Returns the parsed element and whether it is a `join` made by splitting
      # a range across the origin, which a parent `join` inlines.
      private def parse_expression(depth : Int32) : {Element, Bool}
        token = current
        error("Location nested too deeply (more than #{MAX_DEPTH} levels)", token.index) if depth > MAX_DEPTH
        if token.type.word? && peek.type.l_paren?
          case token.text
          when "join", "order"
            return {parse_compound(token.text == "join" ? Operator::Join : Operator::Order, depth), false}
          when "complement"
            return parse_complement(depth)
          when "replace"
            return {parse_replace(depth), false}
          else
            error("Unsupported location operator '#{token.text}'", token.index)
          end
        end
        parse_leaf
      end

      private def parse_compound(operator : Operator, depth : Int32) : Locations
        advance # keyword
        advance # (
        elements = [] of Element
        loop do
          element, origin_split = parse_expression(depth + 1)
          if origin_split && operator.join? && element.is_a?(Locations)
            elements.concat(element.elements)
          else
            elements << element
          end
          token = current
          case token.type
          when .comma?   then advance
          when .r_paren? then break advance
          when .eof?     then error("Expected ',' or ')' after a location", token.index)
          else                error("Expected ',' or ')' after a location, found #{describe(token)}", token.index)
          end
        end
        Locations.new(operator, elements)
      end

      private def parse_complement(depth : Int32) : {Element, Bool}
        advance # complement
        advance # (
        element, _ = parse_expression(depth + 1)
        expect(TokenType::RParen, "after complement(...)")
        {element.complemented, false}
      end

      private def parse_replace(depth : Int32) : Location
        advance         # replace
        start = advance # (
        element, _ = parse_expression(depth + 1)
        unless element.is_a?(Location)
          error("replace(...) takes a single position or range", start.index + 1)
        end
        error("Nested replace(...) is not supported", start.index + 1) if element.replacement
        expect(TokenType::Comma, "after the location in replace(...)")
        token = current
        error("Expected a quoted sequence in replace(...), found #{describe(token)}", token.index) unless token.type.string?
        unless token.text.each_char.all?(&.ascii_letter?)
          error("replace(...) sequence must contain only letters", token.index)
        end
        advance
        expect(TokenType::RParen, "after replace(...)")
        element.copy_with(replacement: token.text)
      end

      private def parse_leaf : {Element, Bool}
        accession = parse_accession
        first_token = current
        first_fuzziness = parse_fuzziness
        first = parse_number

        case current.type
        when .range?
          advance
          last_token = current
          last_fuzziness = parse_fuzziness
          last = parse_number
          build_range(first, last, first_fuzziness, last_fuzziness, accession, first_token, last_token)
        when .caret?
          caret = advance
          error("A site cannot have a fuzzy end", first_token.index) unless first_fuzziness.exact?
          if current.type.less? || current.type.greater?
            error("A site cannot have a fuzzy end", current.index)
          end
          last_token = current
          last = parse_number
          {build_site(first, last, accession, first_token, last_token, caret), false}
        when .dot?
          error("Within-positions like 102.110 are not supported", first_token.index)
        else
          span = Span.from_one_based(first, first,
            start_fuzziness: first_fuzziness.before? ? first_fuzziness : Span::Fuzziness::Exact,
            stop_fuzziness: first_fuzziness.after? ? first_fuzziness : Span::Fuzziness::Exact,
            accession: accession)
          check_in_sequence(first, accession, first_token)
          {Location.new(span, Location::Kind::Base), false}
        end
      end

      # Reads an optional `ACC.1:` prefix.
      private def parse_accession : String?
        return unless current.type.word?
        word = advance
        unless current.type.colon?
          error("Unsupported location operator '#{word.text}'", word.index) if current.type.l_paren?
          error("Expected a position, found #{describe(word)}", word.index)
        end
        advance # :
        unless word.text.matches?(/\A[A-Za-z][A-Za-z0-9_]*(\.[0-9]+)?\z/)
          error("Invalid accession '#{word.text}'", word.index)
        end
        word.text
      end

      private def build_range(first, last, first_fuzziness, last_fuzziness, accession, first_token, last_token) : {Element, Bool}
        check_in_sequence(first, accession, first_token)
        check_in_sequence(last, accession, last_token)
        if first <= last
          span = Span.from_one_based(first, last, start_fuzziness: first_fuzziness,
            stop_fuzziness: last_fuzziness, accession: accession)
          return {Location.new(span), false}
        end

        unless @topology.circular?
          error("Range #{first}..#{last} ends before it starts (only a circular molecule's ranges may cross the origin)", first_token.index)
        end
        error("Range #{first}..#{last} crosses the origin of a remote record", first_token.index) if accession
        length = @sequence_length
        error("Range #{first}..#{last} crosses the origin; pass sequence_length to split it", first_token.index) unless length
        to_end = Location.new(Span.from_one_based(first, length, start_fuzziness: first_fuzziness))
        from_origin = Location.new(Span.from_one_based(1, last, stop_fuzziness: last_fuzziness))
        {Locations.new(Operator::Join, [to_end, from_origin] of Element), true}
      end

      private def build_site(first, last, accession, first_token, last_token, caret) : Location
        check_in_sequence(first, accession, first_token)
        if last == first + 1
          check_in_sequence(last, accession, last_token)
          return Location.new(Span.from_one_based(last, first, accession: accession), Location::Kind::Site)
        end
        if last == 1 && @topology.circular? && accession.nil?
          length = @sequence_length
          if length.nil? || first == length
            return Location.new(Span.new(first, first), Location::Kind::OriginSite)
          end
          error("Site #{first}^1 must start at the last residue (#{length})", first_token.index)
        end
        if last == 1 && accession.nil?
          error("Site #{first}^1 crosses the origin, which only a circular molecule has", first_token.index)
        end
        error("Site #{first}^#{last} must be between adjacent residues (#{first}^#{first + 1})", caret.index)
      end

      private def check_in_sequence(position : Int64, accession : String?, token : Token) : Nil
        return if accession
        if (length = @sequence_length) && position > length
          error("Position #{position} is past the end of the sequence (#{length})", token.index)
        end
      end

      private def parse_fuzziness : Span::Fuzziness
        fuzziness = case current.type
                    when .less?    then Span::Fuzziness::Before
                    when .greater? then Span::Fuzziness::After
                    else                return Span::Fuzziness::Exact
                    end
        advance
        fuzziness
      end

      private def parse_number : Int64
        token = current
        if token.type.l_paren?
          error("Within-positions like (102.110) are not supported", token.index)
        end
        error("Expected a position, found #{describe(token)}", token.index) unless token.type.number?
        advance
        value = token.text.to_i64? || error("Position #{token.text} is too large", token.index)
        error("Positions start at 1, found 0", token.index) if value == 0
        value
      end

      private def expect(type : TokenType, context : String) : Token
        token = current
        unless token.type == type
          error("Expected #{describe(type)} #{context}, found #{describe(token)}", token.index)
        end
        advance
      end

      private def expect_end : Nil
        token = current
        error("Unexpected #{describe(token)} after the location", token.index) unless token.type.eof?
      end

      private def current : Token
        @tokens[@position]
      end

      private def peek : Token
        @tokens[{@position + 1, @tokens.size - 1}.min]
      end

      private def advance : Token
        token = current
        @position += 1 unless token.type.eof?
        token
      end

      private def describe(token : Token) : String
        case token.type
        when .eof?    then "end of text"
        when .number? then "number #{token.text}"
        when .word?   then "'#{token.text}'"
        when .string? then "string #{token.text.inspect}"
        else               describe(token.type)
        end
      end

      private def describe(type : TokenType) : String
        case type
        in .number?  then "a position"
        in .word?    then "a name"
        in .string?  then "a quoted sequence"
        in .range?   then "'..'"
        in .dot?     then "'.'"
        in .caret?   then "'^'"
        in .less?    then "'<'"
        in .greater? then "'>'"
        in .l_paren? then "'('"
        in .r_paren? then "')'"
        in .comma?   then "','"
        in .colon?   then "':'"
        in .eof?     then "end of text"
        end
      end

      private def error(message : String, index : Int32) : NoReturn
        raise LocationError.new(message, @text, index + 1)
      end

      PUNCTUATION = {
        '^' => TokenType::Caret, '<' => TokenType::Less, '>' => TokenType::Greater,
        '(' => TokenType::LParen, ')' => TokenType::RParen, ',' => TokenType::Comma,
        ':' => TokenType::Colon,
      }

      private def tokenize : Array(Token)
        tokens = [] of Token
        while @reader.has_next?
          if @reader.current_char.whitespace?
            next_char
          else
            tokens << next_token
          end
        end
        tokens << Token.new(TokenType::EOF, "", @chars)
      end

      private def next_token : Token
        start = @reader.pos
        start_char = @chars
        char = @reader.current_char
        next_char
        if type = PUNCTUATION[char]?
          token(type, start, start_char)
        elsif char == '.'
          return token(TokenType::Dot, start, start_char) unless @reader.current_char == '.'
          next_char
          token(TokenType::Range, start, start_char)
        elsif char.ascii_number?
          skip_while(&.ascii_number?)
          token(TokenType::Number, start, start_char)
        elsif char.ascii_letter?
          skip_while { |next_char| word_char?(next_char) }
          token(TokenType::Word, start, start_char)
        elsif char == '"'
          skip_while { |next_char| next_char != '"' }
          error("Unterminated quoted sequence", start_char) unless @reader.has_next?
          next_char
          Token.new(TokenType::String, @text.byte_slice(start + 1, @reader.pos - start - 2), start_char)
        else
          error("Unexpected character #{char.inspect}", start_char)
        end
      end

      private def token(type : TokenType, start : Int32, start_char : Int32) : Token
        Token.new(type, @text.byte_slice(start, @reader.pos - start), start_char)
      end

      private def next_char : Nil
        @reader.next_char
        @chars += 1
      end

      private def skip_while(& : Char -> Bool) : Nil
        while @reader.has_next? && yield @reader.current_char
          next_char
        end
      end

      # A word may contain `.` (accession versions) and `-` (`one-of`), so
      # that a malformed name such as `AB..1` is read, and rejected, whole.
      private def word_char?(char : Char) : Bool
        char.ascii_alphanumeric? || char == '_' || char == '-' || char == '.'
      end
    end
  end
end
