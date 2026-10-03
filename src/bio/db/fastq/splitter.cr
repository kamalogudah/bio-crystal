class Bio::Fastq < Bio::DB
  # Cuts FASTQ input into records for `Bio::FlatFile`.
  #
  # FASTQ records cannot be split at line prefixes: a wrapped quality line can
  # begin with `@` or `+`. This splitter reads each record's structure
  # instead, as `Reader` does: the title, the sequence lines up to the `+`
  # line, then quality lines until there is one character per residue. It
  # does not check the characters themselves; `Bio::Fastq.from_flat_file`
  # does. Blank lines between records are not part of either record.
  #
  # ```
  # splitter = Bio::Fastq::Splitter.new
  # input = Bio::FlatFile::Buffer.new(IO::Memory.new("@a\nAC\n+\n@@\n@b\nG\n+\n+\n"))
  # splitter.next_entry(input).try(&.to_s) # => "@a\nAC\n+\n@@\n"
  # splitter.next_entry(input).try(&.to_s) # => "@b\nG\n+\n+\n"
  # ```
  #
  # | Malformed input | Strict | Lenient |
  # | --- | --- | --- |
  # | Non-blank line where a record should start with `@` | raises | skips the line |
  # | No `+` line, or quality longer or shorter than the sequence | raises | raises |
  # | A record larger than *max_entry_size* | raises | raises |
  class Splitter < FlatFile::Splitter
    @scratch = IO::Memory.new
    @parser : Parser

    def initialize(*, max_entry_size : Int? = nil, log : ::Log = Fastq::Log)
      super(FORMAT_NAME, max_entry_size: max_entry_size, log: log)
      @parser = Parser.new(FORMAT_NAME, log)
    end

    def next_entry(input : FlatFile::Buffer, lenient : Bool = false) : FlatFile::RawEntry?
      @scratch.clear
      return unless @parser.scan(input, lenient, @scratch, @max_entry_size)

      slice = @scratch.to_slice
      FlatFile::RawEntry.new(Slice.new(slice.to_unsafe, slice.size, read_only: true), @parser.line_number,
        @parser.byte_offset, FORMAT_NAME)
    end
  end
end
