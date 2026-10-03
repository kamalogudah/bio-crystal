module Bio::GFF3
  # Streams the feature lines of a GFF3 input as `Record`s, then its
  # `##FASTA` section as `Bio::Sequence`s.
  #
  # ```
  # Bio::GFF3::Reader.open("annotation.gff3.gz") do |reader|
  #   reader.each { |record| puts "#{record.seqid}\t#{record.type}\t#{record.span.to_range}" }
  #   reader.sequences.each { |sequence| puts sequence.entry_id }
  # end
  # ```
  #
  # The reader holds one fixed `Bio::FlatFile::Buffer` and the line being
  # parsed, never seeks, and never reads ahead past the line, so it reads
  # pipes, sockets, and decompressing streams in bounded memory. It keeps
  # the directives it passes: `#version`, `#sequence_regions`, and
  # `#directives` grow as the reader advances.
  #
  # Three views read the same stream, and each continues where the last
  # stopped:
  #
  # * `#next` and `#each` yield the feature lines one at a time, skipping
  #   directives and comments, and stop where the annotation ends.
  # * `#blocks` yields the lines between `###` directives as `Block`s, with
  #   multi-line features grouped and `Parent` links resolved. A block is
  #   held whole.
  # * `#sequences` yields the FASTA records after the annotation, skipping
  #   (but still checking) any feature lines not yet read.
  #   `#annotated_sequences` reads the remaining blocks first and attaches
  #   their features to the sequences.
  #
  # See `Bio::GFF3` for the accepted syntax and the strict and lenient rules.
  class Reader
    include Iterator(Record)

    # Returns `true` if malformed input is logged and recovered from instead
    # of raised.
    getter? lenient : Bool

    # The version on the `##gff-version` line (`"3"`, `"3.1.26"`), or `nil`
    # before it has been read.
    getter version : String?

    # The longest line accepted, in bytes, or `nil` for no limit.
    getter max_line_size : Int64?

    # Returns `true` once `#close` has been called.
    getter? closed : Bool = false

    # Where the reader is in the input.
    private enum State
      Annotation
      Fasta
      Done
    end

    # Returned by `#read_item` for a `###` directive.
    private record Barrier

    @state = State::Annotation
    @seen_content = false
    @sequence_regions = [] of SequenceRegion
    @directives = [] of Directive
    @line = IO::Memory.new
    @columns = [] of Bytes
    @fasta : Fasta::Reader? = nil
    @closer : IO?
    @input : FlatFile::Buffer

    # The line being parsed, for errors.
    @line_number = 1_i64
    @line_offset = 0_i64
    @line_bytes = Bytes.empty

    # Reads *io*, decompressing it if it is gzip (see
    # `Bio::FlatFile.uncompressed` for *gzip*). `#close` closes *io* only
    # with *sync_close*.
    #
    # *max_line_size* caps the length of one line, so a corrupt input
    # without line breaks cannot exhaust memory.
    def initialize(io : IO, *, @lenient : Bool = false, gzip : Bool? = nil, sync_close : Bool = false,
                   max_line_size : Int? = nil)
      if max_line_size && max_line_size <= 0
        raise ArgumentError.new("max_line_size must be positive")
      end
      @max_line_size = max_line_size.try(&.to_i64)
      input = FlatFile.uncompressed(io, gzip: gzip, sync_close: sync_close)
      @closer = sync_close || !input.same?(io) ? input : nil
      @input = FlatFile::Buffer.new(input)
    end

    # Opens the file at *path* (decompressing gzip), yields a reader over it,
    # and closes the file when the block returns.
    def self.open(path : Path | String, *, lenient : Bool = false, gzip : Bool? = nil,
                  max_line_size : Int? = nil, & : Reader -> T) : T forall T
      File.open(path, "rb") do |file|
        reader = new(file, lenient: lenient, gzip: gzip, max_line_size: max_line_size)
        begin
          yield reader
        ensure
          reader.close
        end
      end
    end

    # The `##sequence-region` directives read so far, in order.
    def sequence_regions : Array(SequenceRegion)
      @sequence_regions.dup
    end

    # The other directives read so far, in order (see `Directive`).
    def directives : Array(Directive)
      @directives.dup
    end

    # The 1-based line number of the next unread line.
    def line_number : Int64
      @input.line_number
    end

    # Returns `true` once the annotation has ended (at `##FASTA`, a `>` line,
    # or the end of the input).
    def annotation_done? : Bool
      !@state.annotation?
    end

    # Parses and returns the next feature line, or `Iterator::Stop::INSTANCE`
    # where the annotation ends.
    def next : Record | Iterator::Stop
      loop do
        case item = read_item
        when Record  then return item
        when Barrier then next
        else              return stop
        end
      end
    end

    # Yields the remaining feature lines as `Block`s, ending each at a `###`
    # directive. See `Block`.
    def each_block(& : Block ->) : Nil
      while block = next_block
        yield block
      end
    end

    # The remaining feature lines as an iterator of `Block`s.
    def blocks : Iterator(Block)
      BlockIterator.new(self)
    end

    # Reads the next block, or returns `nil` where the annotation ends.
    def next_block : Block?
      records = [] of Record
      loop do
        case item = read_item
        when Record  then records << item
        when Barrier then break unless records.empty?
        else              break
        end
      end
      Block.new(records, lenient: @lenient) unless records.empty?
    end

    # The FASTA records after the annotation. Feature lines not yet read
    # are parsed and dropped first, so their errors still surface. Empty if
    # the input has no FASTA section.
    #
    # Records come from `Bio::Fasta::Reader` with this reader's *lenient*;
    # their errors carry positions in the whole input.
    def sequences : Iterator(Bio::Sequence)
      fasta_reader || EMPTY_SEQUENCES
    end

    # Reads the remaining blocks, then yields each FASTA record with the
    # features whose seqid is its `entry_id` (in the order read, converted
    # with `Feature#to_feature`) as its `features`, made circular if one of
    # them has `Is_circular=true`.
    #
    # The features are held until the sequences are read. Features of a
    # seqid that has no sequence are dropped.
    def annotated_sequences : Iterator(Bio::Sequence)
      features = {} of String => Array(Bio::Feature)
      circular = Set(String).new
      each_block do |block|
        block.each do |feature|
          (features[feature.seqid] ||= [] of Bio::Feature) << feature.to_feature
          circular << feature.seqid if feature.circular?
        end
      end
      AnnotatedSequences.new(sequences, features, circular)
    end

    # Stops reading and closes what the reader owns: a decompressing wrapper
    # it created, and the original `IO` with *sync_close*.
    def close : Nil
      return if @closed
      @closed = true
      @closer.try(&.close)
    end

    private EMPTY_SEQUENCES = ([] of Bio::Sequence).each

    private class BlockIterator
      include Iterator(Block)

      def initialize(@reader : Reader)
      end

      def next : Block | Iterator::Stop
        @reader.next_block || stop
      end
    end

    private class AnnotatedSequences
      include Iterator(Bio::Sequence)

      def initialize(@sequences : Iterator(Bio::Sequence), @features : Hash(String, Array(Bio::Feature)),
                     @circular : Set(String))
      end

      def next : Bio::Sequence | Iterator::Stop
        sequence = @sequences.next
        return sequence if sequence.is_a?(Iterator::Stop)

        id = sequence.entry_id || return sequence
        features = @features[id]?
        circular = @circular.includes?(id)
        return sequence unless features || circular
        sequence.copy_with(features: features || sequence.features,
          topology: circular ? Topology::Circular : sequence.topology)
      end
    end

    # The FASTA reader over the rest of the input, once the annotation is
    # read through.
    private def fasta_reader : Fasta::Reader?
      while read_item
      end
      return @fasta if @fasta || !@state.fasta?

      @fasta = Fasta::Reader.new(BufferIO.new(@input), lenient: @lenient,
        line_number: @input.line_number, byte_offset: @input.byte_offset)
    end

    # Reads the rest of a `Bio::FlatFile::Buffer` as an `IO`.
    private class BufferIO < IO
      def initialize(@buffer : FlatFile::Buffer)
      end

      def read(slice : Bytes) : Int32
        @buffer.read(slice)
      end

      def write(slice : Bytes) : NoReturn
        raise IO::Error.new("Can't write to a GFF3 input")
      end
    end

    # Reads up to the next feature line or `###`, handling the directives on
    # the way. Returns `nil` where the annotation ends.
    private def read_item : Record | Barrier?
      raise IO::Error.new("Closed GFF3 reader") if @closed
      while line = next_line
        next if line.all?(&.unsafe_chr.ascii_whitespace?)

        check_version(line)
        if line[0] == '#'.ord
          next if comment?(line)
          item = read_directive(line)
          return item if item
        elsif record = parse_record(line)
          return record
        end
      end
      nil
    end

    # Reads the next line of the annotation, without its line break, or
    # returns `nil` where the annotation ends.
    private def next_line : Bytes?
      return unless @state.annotation?
      if @input.eof?
        @state = State::Done
        return
      end
      if @input.line_starts_with?(">".to_slice)
        @state = State::Fasta
        return
      end

      @line_number = @input.line_number
      @line_offset = @input.byte_offset
      @line.clear
      begin
        @input.read_line(@line, @max_line_size)
      rescue error : FlatFile::Buffer::LimitError
        raise ParseError.new("Line exceeds max_line_size (#{error.limit} bytes)", format: FORMAT_NAME,
          line_number: @line_number, byte_offset: @line_offset)
      end
      @line_bytes = chomp(@line.to_slice)
    end

    # Returns `true` for a `#` line that is not a directive: a comment, or
    # `##` without a name.
    private def comment?(line : Bytes) : Bool
      line.size < 3 || line[1] != '#'.ord || line[2].unsafe_chr.ascii_whitespace?
    end

    # On the first non-blank line, which must be `##gff-version`.
    private def check_version(line : Bytes) : Nil
      return if @seen_content
      @seen_content = true
      prefix = "##gff-version".to_slice
      return if line.size > prefix.size && line[0, prefix.size] == prefix && line[prefix.size].unsafe_chr.ascii_whitespace?
      recover error("Expected ##gff-version 3 as the first line", 0), "read on as GFF3"
    end

    # Handles a `##` line. Returns a `Barrier` for `###`.
    private def read_directive(line : Bytes) : Barrier?
      text = String.new(line)
      unless text.valid_encoding?
        recover error("Directive is not valid UTF-8", 0), "replaced invalid bytes with U+FFFD"
        text = text.scrub
      end
      return Barrier.new if text.rstrip == "###"

      directive = Directive.parse(text)
      case directive.name
      when "gff-version"
        version = directive.data
        unless version == "3" || version.starts_with?("3.")
          raise error("Unsupported GFF version #{version.inspect}: only GFF3 is read (GFF2 and GTF are not supported)", 2)
        end
        @version = version
      when "sequence-region"
        begin
          @sequence_regions << SequenceRegion.parse(text.rstrip)
        rescue ex : ArgumentError
          recover error(ex.message || "Malformed ##sequence-region", 2), "skipped the directive"
        end
      when "FASTA"
        @state = State::Fasta
      else
        @directives << directive
      end
      nil
    end

    # Parses a feature line. Returns `nil` for a line skipped in lenient mode.
    private def parse_record(line : Bytes) : Record?
      columns = split(line, '\t'.ord.to_u8, @columns)
      unless columns.size == 9
        message = "Expected 9 tab-separated columns, found #{columns.size}"
        if columns.size == 8
          recover error(message, line.size), "read the line without attributes"
        else
          recover error(message, columns.size > 9 ? index_of(columns[9]) : line.size), "skipped the line"
          return
        end
      end

      seqid = required_text(columns[0], "seqid") || return
      source = optional_text(columns[1])
      type = required_text(columns[2], "type") || return
      first = position(columns[3], "start") || return
      last = position(columns[4], "end") || return
      if first > last
        recover error("Start #{first} is after end #{last}", index_of(columns[3])), "skipped the line"
        return
      end
      score = score(columns[5])
      strand = strand(columns[6])
      phase = phase(columns[7], type)
      attributes = columns.size > 8 ? attributes(columns[8]) : Slice(Attribute).empty
      targets = targets(attributes, columns.size > 8 ? columns[8] : line[line.size, 0])
      check_ids(attributes, columns[8]?)

      Record.new(seqid, source, type, Span.from_one_based(first, last, strand: strand), score, phase,
        attributes, targets, @line_number, @line_offset)
    end

    private def required_text(column : Bytes, name : String) : String?
      if column.empty? || column == ".".to_slice
        recover error("Missing #{name}", index_of(column)), "skipped the line"
        return
      end
      text(column)
    end

    private def optional_text(column : Bytes) : String?
      text(column) unless column == ".".to_slice
    end

    # Unescapes *bytes*, a part of the current line.
    private def text(bytes : Bytes) : String
      result = GFF3.unescape(bytes)
      if result.is_a?(Int32)
        recover error("Invalid escape #{String.new(bytes[result, Math.min(3, bytes.size - result)]).inspect}",
          index_of(bytes) + result), "kept the text as written"
        result = String.new(bytes)
      end
      unless result.valid_encoding?
        recover error("Text is not valid UTF-8", index_of(bytes)), "replaced invalid bytes with U+FFFD"
        result = result.scrub
      end
      result
    end

    private def position(column : Bytes, name : String) : Int64?
      GFF3.parse_position(column) || begin
        recover error("Invalid #{name} #{String.new(column).inspect}: expected a positive integer", index_of(column)),
          "skipped the line"
        nil
      end
    end

    private def score(column : Bytes) : Float64?
      return if column == ".".to_slice
      valid = !column.empty? && column.all? { |byte| byte.unsafe_chr.ascii_number? || byte.unsafe_chr.in?('.', 'e', 'E', '+', '-') }
      if valid && (value = String.new(column).to_f?(whitespace: false, strict: true)) && value.finite?
        return value
      end
      recover error("Invalid score #{String.new(column).inspect}", index_of(column)), "read it as '.'"
      nil
    end

    private def strand(column : Bytes) : Strand
      if column.size == 1 && column[0].unsafe_chr.in?('+', '-', '.', '?')
        return Strand.from_symbol(column[0].unsafe_chr)
      end
      recover error("Invalid strand #{String.new(column).inspect}: expected +, -, ., or ?", index_of(column)),
        "read it as '?'"
      Strand::Unknown
    end

    private def phase(column : Bytes, type : String) : Int32?
      if column.size == 1 && column[0].unsafe_chr.in?('0'..'2')
        return (column[0] - '0'.ord).to_i32
      end
      if column == ".".to_slice
        recover error("CDS without a phase", index_of(column)), "read it as '.'" if type == "CDS"
      else
        recover error("Invalid phase #{String.new(column).inspect}: expected 0, 1, 2, or .", index_of(column)),
          "read it as '.'"
      end
      nil
    end

    private def attributes(column : Bytes) : Slice(Attribute)
      return Slice(Attribute).empty if column.empty? || column == ".".to_slice

      attributes = [] of Attribute
      split(column, ';'.ord.to_u8).each do |pair|
        next if pair.empty?
        equals = pair.index('='.ord.to_u8)
        unless equals && equals > 0
          message = equals ? "Attribute without a tag" : "Attribute #{String.new(pair).inspect} has no '='"
          recover error(message, index_of(pair)), "skipped the attribute"
          next
        end
        tag = text(pair[0, equals])
        values = split(pair[equals + 1..], ','.ord.to_u8).map { |value| text(value) }
        attributes << Attribute.new(tag, values)
      end
      Bio.read_only(attributes)
    end

    private def targets(attributes : Slice(Attribute), column : Bytes) : Slice(Target)
      return Slice(Target).empty unless attributes.any? { |attribute| attribute.tag == "Target" }

      targets = [] of Target
      attributes.each do |attribute|
        next unless attribute.tag == "Target"
        attribute.values.each do |value|
          if target = Target.parse?(value)
            targets << target
          else
            recover error("Malformed Target #{value.inspect}: expected \"target_id start end [strand]\"",
              index_of(column)), "left it out of targets"
          end
        end
      end
      Bio.read_only(targets)
    end

    private def check_ids(attributes : Slice(Attribute), column : Bytes?) : Nil
      count = attributes.sum { |attribute| attribute.tag == "ID" ? attribute.values.size : 0 }
      return if count <= 1
      recover error("Feature has #{count} IDs; GFF3 allows one", column ? index_of(column) : 0),
        "kept them; id is the first"
    end

    # Splits *bytes* at *separator* into views of it.
    private def split(bytes : Bytes, separator : UInt8, into : Array(Bytes) = [] of Bytes) : Array(Bytes)
      into.clear
      start = 0
      while index = bytes.index(separator, start)
        into << bytes[start, index - start]
        start = index + 1
      end
      into << bytes[start, bytes.size - start]
    end

    # Drops the line break and a carriage return before it.
    private def chomp(line : Bytes) : Bytes
      line = line[0, line.size - 1] if line.size > 0 && line[-1] == '\n'.ord
      line = line[0, line.size - 1] if line.size > 0 && line[-1] == '\r'.ord
      line
    end

    # The index of *part*, a view of the current line, in that line.
    private def index_of(part : Bytes) : Int32
      (part.to_unsafe - @line_bytes.to_unsafe).to_i32
    end

    # An error at byte *index* of the current line, naming the line's `ID`
    # when it has a readable one.
    private def error(message : String, index : Int32) : ParseError
      ParseError.new(message, format: FORMAT_NAME, line_number: @line_number,
        byte_offset: @line_offset + index, entry_id: line_id)
    end

    # The `ID` of the current line, if it can be read.
    private def line_id : String?
      columns = split(@line_bytes, '\t'.ord.to_u8)
      return unless columns.size >= 9
      split(columns[8], ';'.ord.to_u8).each do |pair|
        next unless pair.size > 3 && pair[0, 3] == "ID=".to_slice
        value = pair[3..]
        value = value[0, value.index(','.ord.to_u8) || value.size]
        id = GFF3.unescape(value)
        return id if id.is_a?(String) && id.valid_encoding? && !id.empty?
      end
      nil
    end

    # Raises *error* in strict mode; logs it with the recovery *action* in
    # lenient mode.
    private def recover(error : ParseError, action : String) : Nil
      raise error unless @lenient
      Log.warn(exception: error) { "#{error.message}; #{action}" }
    end
  end
end
