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

# Read-only `IO` that generates FASTQ records on demand without holding the
# whole stream. Record *n* is `@synthetic-n record n`, then *length* residues
# and Sanger quality characters, each wrapped at 60 columns, with the title
# repeated on the `+` line. Pass `records: nil` for an endless stream.
class SyntheticFastqIO < IO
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
    raise IO::Error.new("SyntheticFastqIO is read-only")
  end

  # The Sanger quality characters of record *index*: scores 0 to 41 in turn,
  # so wrapped lines begin with `@` and `+` too.
  def self.quality(index : Int64, length : Int32) : String
    String.new(length) do |buffer|
      length.times { |offset| buffer[offset] = (33 + (index + offset) % 42).to_u8 }
      {length, length}
    end
  end

  private def generate_record : Nil
    @pending.clear
    title = "synthetic-#{@record} record #{@record}"
    @pending << '@' << title << '\n'
    wrap(SyntheticFastaIO.residues(@record, @length).to_slice)
    @pending << '+' << title << '\n'
    wrap(self.class.quality(@record, @length).to_slice)
    @pending.rewind
    @record += 1
  end

  private def wrap(bytes : Bytes) : Nil
    0.step(to: bytes.size - 1, by: 60) do |start|
      @pending.write(bytes[start, Math.min(60, bytes.size - start)])
      @pending << '\n'
    end
  end
end

# Read-only `IO` that generates GenBank entries on demand without holding the
# whole stream. Entry *n* is `SYN<n>` with *length* residues (as
# `SyntheticFastaIO.residues`, lower case), a source and a CDS feature with a
# wrapped `/note`, and a reference. Pass `records: nil` for an endless stream.
class SyntheticGenBankIO < IO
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
    raise IO::Error.new("SyntheticGenBankIO is read-only")
  end

  # The name of entry *index*.
  def self.name(index : Int64) : String
    "SYN#{index}"
  end

  private def generate_record : Nil
    @pending.clear
    name = self.class.name(@record)
    @pending << "LOCUS       " << name.ljust(16) << ' ' << @length.to_s.rjust(11) << " bp    DNA     linear   SYN 01-OCT-2026\n"
    @pending << "DEFINITION  Synthetic entry " << @record << ".\n"
    @pending << "ACCESSION   " << name << "\nVERSION     " << name << ".1\nKEYWORDS    .\n"
    @pending << "SOURCE      synthetic construct\n  ORGANISM  synthetic construct\n            other sequences; artificial sequences.\n"
    @pending << "REFERENCE   1  (bases 1 to " << @length << ")\n  AUTHORS   Doe,J.\n  TITLE     Synthetic\n  JOURNAL   Unpublished\n"
    @pending << "FEATURES             Location/Qualifiers\n"
    @pending << "     source          1.." << @length << "\n                     /organism=\"synthetic construct\"\n"
    @pending << "     CDS             1.." << @length << "\n                     /note=\"entry " << @record
    @pending << " with a note that wraps onto\n                     a second line\"\n"
    @pending << "ORIGIN\n"
    residues = SyntheticFastaIO.residues(@record, @length).downcase
    0.step(to: residues.size - 1, by: 60) do |start|
      @pending << (start + 1).to_s.rjust(9)
      start.step(to: Math.min(start + 60, residues.size) - 1, by: 10) do |block|
        @pending << ' ' << residues[block, Math.min(10, residues.size - block)]
      end
      @pending << '\n'
    end
    @pending << "//\n"
    @pending.rewind
    @record += 1
  end
end

# Read-only `IO` that generates EMBL entries on demand without holding the
# whole stream. Entry *n* is `SYN<n>` with *length* residues (as
# `SyntheticFastaIO.residues`, lower case), a source and a CDS feature with a
# wrapped `/note`, and a reference. Pass `records: nil` for an endless stream.
class SyntheticEMBLIO < IO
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
    raise IO::Error.new("SyntheticEMBLIO is read-only")
  end

  private def generate_record : Nil
    @pending.clear
    name = SyntheticGenBankIO.name(@record)
    residues = SyntheticFastaIO.residues(@record, @length).downcase
    @pending << "ID   " << name << "; SV 1; linear; genomic DNA; STD; SYN; " << @length << " BP.\nXX\n"
    @pending << "AC   " << name << ";\nXX\nDE   Synthetic entry " << @record << ".\nXX\nKW   .\nXX\n"
    @pending << "OS   synthetic construct\nOC   other sequences; artificial sequences.\nXX\n"
    @pending << "RN   [1]\nRP   1-" << @length << "\nRA   Doe J.;\nRT   \"Synthetic\";\nRL   Unpublished.\nXX\n"
    @pending << "FH   Key             Location/Qualifiers\nFH\n"
    @pending << "FT   source          1.." << @length << "\nFT                   /organism=\"synthetic construct\"\n"
    @pending << "FT   CDS             1.." << @length << "\nFT                   /note=\"entry " << @record
    @pending << " with a note that wraps onto\nFT                   a second line\"\nXX\n"
    @pending << "SQ   Sequence " << @length << " BP; 0 A; 0 C; 0 G; 0 T; 0 other;\n"
    0.step(to: residues.size - 1, by: 60) do |start|
      stop = Math.min(start + 60, residues.size)
      line = String.build do |text|
        text << "    "
        start.step(to: stop - 1, by: 10) { |block| text << ' ' << residues[block, Math.min(10, stop - block)] }
      end
      @pending << line.ljust(70) << stop.to_s.rjust(10) << '\n'
    end
    @pending << "//\n"
    @pending.rewind
    @record += 1
  end
end

# Read-only `IO` that generates a GFF3 file on demand without holding the
# whole stream: the version line, then *records* exon lines on `chr1`, line
# *n* being `exon<n>` at `10n + 1..10n + 9` with `Parent=mrna<n / 10>` and an
# escaped `Note`. Pass `records: nil` for an endless stream.
class SyntheticGFF3IO < IO
  # Total bytes handed out by `read` so far.
  getter bytes_produced = 0_i64

  @pending = IO::Memory.new
  @record = 0_i64
  @header = true

  def initialize(*, @records : Int64? = nil)
  end

  def read(slice : Bytes) : Int32
    if @pending.pos == @pending.size
      return 0 if (records = @records) && @record >= records
      generate_line
    end
    count = @pending.read(slice)
    @bytes_produced += count
    count
  end

  def write(slice : Bytes) : NoReturn
    raise IO::Error.new("SyntheticGFF3IO is read-only")
  end

  private def generate_line : Nil
    @pending.clear
    if @header
      @pending << "##gff-version 3\n"
      @header = false
    end
    start = @record * 10 + 1
    @pending << "chr1\tsynthetic\texon\t" << start << '\t' << start + 8 << "\t.\t+\t.\tID=exon" << @record
    @pending << ";Parent=mrna" << @record // 10 << ";Note=synthetic%20exon%3B" << @record << '\n'
    @pending.rewind
    @record += 1
  end
end
