# Deterministic structure-aware mutations for the fuzz harness. The same
# seed corpus, seed, and iteration number give the same input on every
# platform, so any case can be replayed from its numbers alone.
module Fuzz
  # xorshift64*, fixed here so inputs do not depend on stdlib PRNG changes.
  class Random
    def initialize(seed : UInt64)
      @state = seed == 0 ? 0x9E3779B97F4A7C15_u64 : seed
    end

    def next_u64 : UInt64
      @state ^= @state >> 12
      @state ^= @state << 25
      @state ^= @state >> 27
      @state &* 0x2545F4914F6CDD1D_u64
    end

    # A number in `0...bound` (`bound` must be positive).
    def below(bound : Int) : Int32
      (next_u64 % bound.to_u64).to_i32
    end

    def pick(array : Indexable(T)) : T forall T
      array[below(array.size)]
    end
  end

  # Tokens that the parsers treat specially, spliced into inputs.
  TOKENS = [
    "\n", "\r\n", "\r", "\t", " ", "\0", "\xFF", "é", "\\", "\"", "'", "''", "\"\"",
    ">", "@", "+", ";", "//", "##", "###", "##FASTA\n", "##gff-version 3\n", "XX\n", "\n//\n",
    "(", ")", ",", ":", "[", "]", "[&&NHX:", "[&R]", "[&U]", "=", "%", "%2", "%ZZ", "%00",
    "..", "^", "<", ">", "join(", "order(", "complement(", "replace(", "one-of(", ".1:", "\"",
    "/note=\"", "/pseudo", "/translation=\"", "     CDS             ", "                     ",
    "FT   ", "FT                   ", "SQ   Sequence ", "ORIGIN\n", "LOCUS       ", "ID   ",
    "0", "-1", "-0", "1e308", "1e-400", "NaN", "inf", "2147483647", "2147483648",
    "9223372036854775807", "9223372036854775808", "99999999999999999999999", "0x1F",
  ]

  # Returns a mutation of *seed*, using *corpus* for splices. The result is
  # at most *max_size* bytes.
  def self.mutate(rng : Random, seed : Bytes, corpus : Array(Bytes), max_size : Int32) : Bytes
    data = Array(UInt8).new(seed.size) { |index| seed[index] }
    (1 + rng.below(6)).times { mutate_once(rng, data, corpus) }
    data = data[0, max_size] if data.size > max_size
    Slice.new(data.size) { |index| data[index] }
  end

  private def self.mutate_once(rng : Random, data : Array(UInt8), corpus : Array(Bytes)) : Nil
    choice = rng.below(13)
    if choice < 7
      mutate_bytes(rng, data, choice)
    else
      mutate_structure(rng, data, corpus, choice)
    end
  end

  private def self.mutate_bytes(rng : Random, data : Array(UInt8), choice : Int32) : Nil
    case choice
    when 0 # flip a bit
      return if data.empty?
      index = rng.below(data.size)
      data[index] ^= 1_u8 << rng.below(8)
    when 1 # set a byte
      return if data.empty?
      data[rng.below(data.size)] = rng.pick(Bytes[0, 9, 10, 13, 32, 0x7F, 0x80, 0xFF, 'A'.ord, '"'.ord]).to_u8
    when 2 # delete a range
      return if data.empty?
      start = rng.below(data.size)
      data.delete_at(start, Math.min(data.size - start, 1 + rng.below(32)))
    when 3 # duplicate a range in place
      return if data.empty?
      start = rng.below(data.size)
      chunk = data[start, 1 + rng.below(64)]
      data.insert_all(start, chunk)
    when 4 # insert a token
      insert(data, rng.below(data.size + 1), rng.pick(TOKENS).to_slice)
    when 5 # replace a number with another
      replace_number(rng, data)
    else # truncate
      data.pop(rng.below(data.size + 1)) unless data.empty?
    end
  end

  private def self.mutate_structure(rng : Random, data : Array(UInt8), corpus : Array(Bytes), choice : Int32) : Nil
    case choice
    when 7 # delete a line
      lines = line_starts(data)
      line = rng.below(lines.size)
      stop = line + 1 < lines.size ? lines[line + 1] : data.size
      data.delete_at(lines[line], stop - lines[line])
    when 8 # duplicate or move a line
      lines = line_starts(data)
      line = rng.below(lines.size)
      stop = line + 1 < lines.size ? lines[line + 1] : data.size
      chunk = data[lines[line], stop - lines[line]]
      insert(data, lines[rng.below(lines.size)], Slice.new(chunk.size) { |index| chunk[index] })
    when 9 # splice in part of another corpus entry
      other = rng.pick(corpus)
      return if other.empty?
      start = rng.below(other.size)
      insert(data, rng.below(data.size + 1), other[start, Math.min(other.size - start, 1 + rng.below(256))])
    when 10 # insert random bytes
      bytes = Bytes.new(1 + rng.below(8)) { rng.below(256).to_u8 }
      insert(data, rng.below(data.size + 1), bytes)
    when 11 # repeat a token many times (deep nesting, long lines)
      token = rng.pick(["(", "join(", "[", "\"", "A", " ", "\n", "%", ",", "complement("]).to_slice
      count = rng.pick([16, 256, 4096])
      repeated = Bytes.new(token.size * count) { |index| token[index % token.size] }
      insert(data, rng.below(data.size + 1), repeated)
    else # swap line endings
      data.each_with_index { |byte, index| data[index] = '\r'.ord.to_u8 if byte == '\n'.ord && rng.below(4) == 0 }
    end
  end

  private def self.insert(data : Array(UInt8), at : Int32, bytes : Bytes) : Nil
    data.insert_all(at, bytes.to_a)
  end

  private def self.line_starts(data : Array(UInt8)) : Array(Int32)
    starts = [0]
    data.each_with_index { |byte, index| starts << index + 1 if byte == '\n'.ord && index + 1 < data.size }
    starts
  end

  NUMBERS = ["0", "-1", "1", "2147483648", "9223372036854775808", "99999999999999999999",
             "4294967296", "1e308", "1.5", "-0", "00001"]

  private def self.replace_number(rng : Random, data : Array(UInt8)) : Nil
    digits = [] of Int32
    data.each_with_index { |byte, index| digits << index if byte.chr.ascii_number? }
    return if digits.empty?
    start = rng.pick(digits)
    stop = start
    while stop < data.size && data[stop].chr.ascii_number?
      stop += 1
    end
    while start > 0 && data[start - 1].chr.ascii_number?
      start -= 1
    end
    data.delete_at(start, stop - start)
    insert(data, start, rng.pick(NUMBERS).to_slice)
  end
end
