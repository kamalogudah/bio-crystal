module Bio
  class Alignment
    # Returns an alignment of the same rows with the result of the block as
    # each row's residues, as BioRuby's `alignment_collect` does.
    #
    # ```
    # Bio::Alignment.new(["at-g", "atcg"]).map_sequences(&.tr("t", "u")).sequences # => ["au-g", "aucg"]
    # ```
    def map_sequences(& : Row -> String) : Alignment
      copy_with(map { |row| Row.new(row.name, yield row) })
    end

    # Returns *count* columns from the zero-based *start* (negative counts
    # from the end). Rows that end before a column give the part they have,
    # which may be empty, as BioRuby's `alignment_window` does.
    #
    # ```
    # aln = Bio::Alignment.new(["a", "at", "atgca", "atg", ""])
    # aln.slice(1, 3).sequences # => ["", "t", "tgc", "tg", ""]
    # ```
    #
    # Raises `IndexError` if *start* is outside `0..length` and
    # `ArgumentError` if *count* is negative.
    def slice(start : Int, count : Int) : Alignment
      raise ArgumentError.new("Negative count: #{count}") if count < 0
      start += @length if start < 0
      raise IndexError.new("Column #{start} is outside an alignment of #{@length} columns") unless 0 <= start <= @length
      map_sequences { |row| row.seq.byte_slice?(start, count) || "" }
    end

    # Returns the columns in *range*, zero-based, as `#slice(start, count)`
    # does. A range past the end is truncated.
    #
    # Raises `IndexError` if the range starts outside `0..length`.
    def slice(range : Range) : Alignment
      start, count = Indexable.range_to_index_and_count(range, @length) || raise IndexError.new
      slice(start, count)
    end

    # Returns columns *first* through *last*, counted from 1 and both
    # included, as BioRuby's `alignment_subseq` does; `last == first - 1`
    # gives empty rows.
    #
    # Raises `ArgumentError` if *first* is less than 1 or *last* is less
    # than `first - 1`, and `IndexError` if *last* is past the end.
    def subseq(first : Int, last : Int = @length) : Alignment
      span = Span.from_one_based(first, last)
      if span.stop > @length
        raise IndexError.new("Column #{last} is past the end of an alignment of #{@length} columns")
      end
      slice(span.start.to_i32, span.size.to_i32)
    end

    # Yields each window of *window_size* columns, starting at column 0 and
    # moving *step_size* columns at a time, and returns the columns after the
    # end of the last window, as BioRuby's `each_window` does for a positive
    # step.
    #
    # If no window fits, nothing is yielded and the whole alignment is
    # returned. Raises `ArgumentError` unless both sizes are positive.
    def each_window(window_size : Int, step_size : Int = 1, & : Alignment ->) : Alignment
      unless window_size > 0 && step_size > 0
        raise ArgumentError.new("Window and step sizes must be positive: #{window_size}, #{step_size}")
      end
      stop = 0
      0.step(to: @length - window_size, by: step_size) do |start|
        yield slice(start, window_size)
        stop = start + window_size
      end
      slice(stop, @length - stop)
    end

    # Returns the alignment with every row padded to `#length` with
    # `gap_char`, as BioRuby's `alignment_normalize!` does.
    def normalize : Alignment
      return self if aligned?
      map_sequences { |row| row.seq + @gap_char.to_s * (@length - row.size) }
    end

    # Returns the alignment without its leading columns that hold only gaps,
    # as BioRuby's `alignment_lstrip!` does. A row that ends within them
    # becomes empty.
    def lstrip : Alignment
      count = 0
      while count < @length && gap_column?(count)
        count += 1
      end
      return self if count == 0
      map_sequences { |row| row.seq.byte_slice?(count, row.size) || "" }
    end

    # Returns the alignment without its trailing columns that hold only gaps,
    # as BioRuby's `alignment_rstrip!` does. Rows are cut to the new length;
    # shorter rows are kept as they are.
    def rstrip : Alignment
      stop = @length
      while stop > 0 && gap_column?(stop - 1)
        stop -= 1
      end
      return self if stop == @length
      map_sequences { |row| row.size > stop ? row.seq.byte_slice(0, stop) : row.seq }
    end

    # Returns the alignment without the leading and trailing columns that
    # hold only gaps.
    def strip : Alignment
      rstrip.lstrip
    end

    # Returns the alignment with every gap symbol removed from every row, as
    # BioRuby's `remove_all_gaps!` does. The rows are then the original,
    # unaligned sequences, and usually differ in length.
    def remove_all_gaps : Alignment
      map_sequences do |row|
        String.build(row.size) do |io|
          row.seq.each_byte { |byte| io.write_byte(byte) unless @gaps.includes?(byte) }
        end
      end
    end

    # Returns the alignment with each residue of every row after the first
    # replaced by *match_char* where it equals the first row's residue,
    # unless that residue is a gap, as BioRuby's `convert_match` does.
    # Residues are compared case-sensitively.
    #
    # ```
    # Bio::Alignment.new(["aaaa", "accc", "acac"]).convert_match.sequences # => ["aaaa", ".ccc", ".c.c"]
    # ```
    #
    # Raises `ArgumentError` if *match_char* is not printable ASCII.
    def convert_match(match_char : Char = '.') : Alignment
      check_symbol(match_char)
      first = @rows.first?.try(&.seq) || return self
      convert_after_first do |byte, position|
        position < first.bytesize && first.to_unsafe[position] == byte && !@gaps.includes?(byte) ? match_char.ord.to_u8 : byte
      end
    end

    # Reverses `#convert_match`: returns the alignment with each
    # *match_char* in the rows after the first replaced by the first row's
    # residue at that position, as BioRuby's `convert_unmatch` does. A
    # *match_char* past the end of the first row is kept.
    #
    # Raises `ArgumentError` if *match_char* is not printable ASCII.
    def convert_unmatch(match_char : Char = '.') : Alignment
      check_symbol(match_char)
      first = @rows.first?.try(&.seq) || return self
      match = match_char.ord.to_u8
      convert_after_first do |byte, position|
        byte == match && position < first.bytesize ? first.to_unsafe[position] : byte
      end
    end

    # Returns the alignment with each row extended by the row of *other* with
    # the same name, as BioRuby's `concat` does for two alignments. Rows that
    # *other* lacks are kept as they are, and rows only in *other* are left
    # out.
    #
    # ```
    # left = Bio::Alignment.new({"a" => "ac", "b" => "ag"})
    # right = Bio::Alignment.new({"b" => "TT", "c" => "GG"})
    # left.concat(right).sequences # => ["ac", "agTT"]
    # ```
    def concat(other : Alignment) : Alignment
      map_sequences { |row| (tail = other[row.name]?) ? row.seq + tail.seq : row.seq }
    end

    # Returns the alignment with the *n*th of *sequences* appended to the
    # *n*th row. Extra sequences are left out, and rows without one are kept
    # as they are.
    #
    # Raises `ArgumentError` if a sequence holds a byte outside printable
    # ASCII.
    def concat(sequences : Enumerable(String)) : Alignment
      tails = sequences.first(size)
      map_sequences { |row| (tail = tails[@index[row.name]]?) ? row.seq + tail : row.seq }
    end

    # Returns the alignment with *suffix* appended to every row.
    #
    # Raises `ArgumentError` if *suffix* holds a byte outside printable
    # ASCII.
    def concat(suffix : String) : Alignment
      map_sequences { |row| row.seq + suffix }
    end

    private def gap_column?(position : Int32) : Bool
      @rows.all? { |row| position >= row.size || @gaps.includes?(row.seq.to_unsafe[position]) }
    end

    private def convert_after_first(& : UInt8, Int32 -> UInt8) : Alignment
      copy_with(map_with_index do |row, index|
        next row if index == 0
        Row.new(row.name, String.new(row.size) do |buffer|
          row.seq.each_byte.with_index { |byte, position| buffer[position] = yield byte, position }
          {row.size, row.size}
        end)
      end)
    end

    private def check_symbol(char : Char) : Nil
      raise ArgumentError.new("Symbol must be printable ASCII, not #{char.inspect}") unless Alignment.printable?(char)
    end
  end
end
