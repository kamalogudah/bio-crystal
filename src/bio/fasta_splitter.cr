require "./db/fasta"

module Bio::Fasta
  # Splits a multi-FASTA stream into several outputs.
  #
  # ```
  # input = IO::Memory.new(">a\nACGT\n>b\nAC\n>c\nGGGG\n")
  # outputs = [] of IO::Memory
  # parts = Bio::Fasta::Splitter.split(input, records: 2) do |_|
  #   outputs << IO::Memory.new
  #   outputs.last
  # end
  # parts.map(&.ids) # => [["a", "b"], ["c"]]
  # ```
  #
  # Records are read one at a time (a sequence is held whole, the stream is
  # not), so memory is bounded by the longest record. The records are
  # rewritten with `Bio::Fasta::Writer` at *width* columns (`nil` for one
  # line), so line wrapping is normalized and the definitions are kept.
  #
  # Choose one rule:
  #
  # * `records: n` starts a new part after *n* records.
  # * `bases: n` starts a new part when adding the next record would pass *n*
  #   residues; a record longer than *n* goes in a part of its own, so no
  #   record is split.
  #
  # The block receives the 1-based part number and returns the `IO` to write
  # it to. The splitter closes that `IO` when the part is complete (including
  # `IO::Memory`, which stays readable). A part is created only when it has a
  # record, so empty input gives no parts. `Splitter.split_file` writes
  # numbered files.
  #
  # `Splitter.windows` cuts one long record into windows instead.
  module Splitter
    struct Part
      getter number : Int32
      getter ids : Array(String)
      getter bases : Int64

      def initialize(@number, @ids, @bases)
      end

      def records : Int32
        @ids.size
      end
    end

    # Splits *input*. Raises `ArgumentError` unless exactly one of *records*
    # and *bases* is a positive number, and `Bio::ParseError` for malformed
    # FASTA (see `Bio::Fasta::Reader`).
    def self.split(input : IO, *, records : Int? = nil, bases : Int? = nil, width : Int32? = Writer::DEFAULT_WIDTH,
                   lenient : Bool = false, & : Int32 -> IO) : Array(Part)
      limit = records || bases
      unless (records.nil? ^ bases.nil?) && limit && limit > 0
        raise ArgumentError.new("Give exactly one positive limit: records: or bases:")
      end
      parts = [] of Part
      io = nil.as(IO?)
      writer = nil.as(Writer?)
      ids = [] of String
      count = 0_i64
      finish = -> do
        if current = io
          current.close
          parts << Part.new(parts.size + 1, ids, count)
          io = nil
          writer = nil
          ids = [] of String
          count = 0_i64
        end
      end
      reader = Reader.new(input, lenient: lenient)
      loop do
        record = reader.next
        break if record.is_a?(Iterator::Stop)
        full = (records && ids.size >= records) || (bases && !ids.empty? && count + record.size > bases)
        finish.call if full
        unless current = writer
          output = yield(parts.size + 1)
          io = output
          writer = current = Writer.new(output, width)
        end
        current.write(record)
        ids << (record.entry_id || "")
        count += record.size
      end
      finish.call
      parts
    end

    # Splits the file at *path* into files in *directory*, named
    # `stem.part0001.ext` after the input file. Returns the paths written.
    def self.split_file(path : Path | String, directory : Path | String, *, records : Int? = nil, bases : Int? = nil,
                        width : Int32? = Writer::DEFAULT_WIDTH, lenient : Bool = false) : Array(String)
      source = Path[path]
      ext = source.extension
      stem = source.basename.chomp(ext)
      ext = ".fa" if ext.empty?
      paths = [] of String
      File.open(source, "rb") do |file|
        split(file, records: records, bases: bases, width: width, lenient: lenient) do |number|
          target = File.join(directory.to_s, "#{stem}.part#{number.to_s.rjust(4, '0')}#{ext}")
          paths << target
          File.open(target, "wb")
        end
      end
      paths
    end

    # Cuts *record* into windows of *size* residues that start every
    # *size - overlap* residues, named `id_first-last` (one-based, closed).
    # The last window may be shorter; a record no longer than *size* gives one
    # window with the original name.
    def self.windows(record : Bio::Sequence, size : Int, overlap : Int = 0) : Array(Bio::Sequence)
      raise ArgumentError.new("size must be positive, not #{size}") unless size > 0
      raise ArgumentError.new("overlap must be in 0...#{size}, not #{overlap}") unless 0 <= overlap < size
      residues = record.seq
      return [record] if residues.size <= size
      id = record.entry_id || "seq"
      result = [] of Bio::Sequence
      start = 0
      while start < residues.size
        stop = Math.min(start + size, residues.size)
        result << Bio::Sequence.new(residues[start...stop], entry_id: "#{id}_#{start + 1}-#{stop}", definition: record.definition)
        break if stop == residues.size
        start += size - overlap
      end
      result
    end
  end
end
