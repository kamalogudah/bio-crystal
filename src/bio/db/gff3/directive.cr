module Bio::GFF3
  # A `##sequence-region seqid start end` directive: the extent of a
  # landmark, in zero-based, half-open coordinates.
  #
  # ```
  # region = Bio::GFF3::SequenceRegion.parse("##sequence-region ctg123 1 1497228")
  # region.seqid         # => "ctg123"
  # region.span.to_range # => 0...1497228
  # ```
  struct SequenceRegion
    # The landmark, unescaped.
    getter seqid : String

    # The extent of the landmark.
    getter span : Span

    # Raises `ArgumentError` if *seqid* is empty or *span* is empty or remote.
    def initialize(@seqid : String, @span : Span)
      raise ArgumentError.new("A GFF3 sequence region needs a seqid") if @seqid.empty?
      raise ArgumentError.new("A GFF3 sequence region cannot be empty") if @span.empty?
      raise ArgumentError.new("A GFF3 sequence region cannot have an accession") if @span.remote?
    end

    def_equals_and_hash @seqid, @span

    # Parses the directive, with or without its `##sequence-region` prefix.
    # The seqid is unescaped.
    #
    # Raises `ArgumentError` if it is malformed or start is after end.
    def self.parse(text : String) : SequenceRegion
      prefix = "##sequence-region"
      data = text.starts_with?(prefix) ? text[prefix.size..] : text
      words = data.split
      first = words[1]?.try { |word| GFF3.parse_position(word.to_slice) }
      last = words[2]?.try { |word| GFF3.parse_position(word.to_slice) }
      glued = data.size < text.size && !data.empty? && !data[0].ascii_whitespace?
      if glued || words.size != 3 || first.nil? || last.nil?
        raise ArgumentError.new("Expected \"##sequence-region seqid start end\", got #{text.inspect}")
      end
      raise ArgumentError.new("Sequence region #{text.inspect} starts after it ends") if first > last
      new(GFF3.unescape(words[0]), Span.from_one_based(first, last))
    end
  end

  # A `##` directive other than those `Reader` interprets (`##gff-version`,
  # `##sequence-region`, `###`, and `##FASTA`), such as
  # `##feature-ontology URI` or `##species URI`.
  #
  # ```
  # directive = Bio::GFF3::Directive.parse("##species https://example.org/taxon?id=6239")
  # directive.name # => "species"
  # directive.data # => "https://example.org/taxon?id=6239"
  # ```
  struct Directive
    # The name after `##`.
    getter name : String

    # The rest of the line without surrounding whitespace; `""` if none.
    getter data : String

    def initialize(@name : String, @data : String = "")
      raise ArgumentError.new("A GFF3 directive needs a name") if @name.empty?
    end

    def_equals_and_hash @name, @data

    # Parses a `##name data` line.
    #
    # Raises `ArgumentError` unless it starts with `##` and a name.
    def self.parse(line : String) : Directive
      raise ArgumentError.new("Expected a ##directive, got #{line.inspect}") unless line.starts_with?("##")
      text = line[2..].strip
      space = text.index(/\s/) || text.size
      new(text[0, space], text[space..].strip)
    end
  end
end
