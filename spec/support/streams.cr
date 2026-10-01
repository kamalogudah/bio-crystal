# Read-only `IO` that returns at most *chunk_size* bytes per `read`, to exercise
# parsers at every buffer boundary.
class ChunkedIO < IO
  def initialize(@source : IO, @chunk_size : Int32 = 1)
  end

  def read(slice : Bytes) : Int32
    return 0 if slice.empty?
    @source.read(slice[0, Math.min(slice.size, @chunk_size)])
  end

  def write(slice : Bytes) : NoReturn
    raise IO::Error.new("ChunkedIO is read-only")
  end
end

# Read-only `IO` that generates FASTA records on demand without holding the
# whole stream. Record *n* is `>synthetic-n record n` followed by *length*
# residues wrapped at 60 columns. Pass `records: nil` for an endless stream.
class SyntheticFastaIO < IO
  RESIDUES = "ACGT".to_slice

  # Total bytes handed out by `read` so far.
  getter bytes_produced = 0_i64

  @pending = IO::Memory.new
  @record = 0_i64

  def initialize(*, @records : Int64? = nil, @length : Int32 = 1_000)
  end

  def read(slice : Bytes) : Int32
    if @pending.pos == @pending.size
      return 0 if (records = @records) && @record >= records
      generate_record
    end
    count = @pending.read(slice)
    @bytes_produced += count
    count
  end

  def write(slice : Bytes) : NoReturn
    raise IO::Error.new("SyntheticFastaIO is read-only")
  end

  # The sequence of record *index*, as `read` emits it.
  def self.residues(index : Int64, length : Int32) : String
    String.new(length) do |buffer|
      length.times { |offset| buffer[offset] = RESIDUES[(index + offset) % 4] }
      {length, length}
    end
  end

  private def generate_record : Nil
    @pending.clear
    @pending << ">synthetic-" << @record << " record " << @record << '\n'
    residues = self.class.residues(@record, @length).to_slice
    0.step(to: residues.size - 1, by: 60) do |start|
      @pending.write(residues[start, Math.min(60, residues.size - start)])
      @pending << '\n'
    end
    @pending.rewind
    @record += 1
  end
end
