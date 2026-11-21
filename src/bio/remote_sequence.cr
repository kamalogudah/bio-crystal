require "./residues"

module Bio
  # A sequence that lives on a remote service and is fetched on demand, a
  # block at a time. Nothing is requested when it is made; a read fetches only
  # the blocks it touches and keeps the most recent few.
  #
  # The service is reached through a `Fetcher`. `require
  # "bio-crystal/bio/remote_sequence/ncbi"` adds `.ncbi`, a fetcher on the
  # existing `Bio::NCBI::REST` client, so its retries, rate limit, and
  # transport apply unchanged; like that client it is not loaded by
  # `require "bio-crystal"`, which keeps the core free of HTTP and TLS.
  #
  # ```
  # client = Bio::NCBI::REST.new(email: "me@example.org")
  # chr = Bio::RemoteSequence.ncbi(client, "NC_000001.11", size: 248_956_422)
  # chr[1_000_000, 50].to_s # one EFetch request for the block that holds these residues
  # chr[1_000_020, 10].to_s # served from that block, no request
  # ```
  #
  # The size must be given: it is how bounds, `#size`, and views are decided
  # without a request. A fetch that returns a different number of residues than
  # asked raises `Residues::StaleSourceError` (the record was probably revised),
  # as does a response for another accession version.
  #
  # ## Errors
  #
  # * `Residues::UnavailableSourceError`: the service could not be reached or
  #   answered with an error; the `Bio::NetworkError` is its `cause`.
  # * `Residues::StaleSourceError`: the answer is not the record or length
  #   this sequence was made for.
  #
  # Neither is cached, so a later read tries again.
  #
  # ## Concurrency
  #
  # Reads from several fibers are safe: the block cache is guarded by a mutex,
  # which is not held while waiting for the service, so two fibers wanting the
  # same new block may both fetch it.
  class RemoteSequence < Residues::Source
    # Fetches residues from one remote sequence. Implement `#fetch` to add a
    # service; it must not keep state that a concurrent call could corrupt.
    abstract class Fetcher
      # A name for the sequence for error messages: a URL or accession.
      abstract def origin : String

      # Returns exactly *count* residues from the zero-based *start*, as ASCII
      # with no line breaks, or raises `Residues::UnavailableSourceError` or
      # `Residues::StaleSourceError`.
      abstract def fetch(start : Int64, count : Int32) : Bytes
    end

    # Residues of a block, from `start`. Immutable once made.
    private class Block
      getter start : Int64
      getter bytes : Bytes

      def initialize(@start : Int64, @bytes : Bytes)
      end
    end

    getter fetcher : Fetcher
    getter size : Int64
    getter? rna : Bool

    # Residues fetched per request.
    getter block_size : Int32

    # How many blocks are kept.
    getter cache_blocks : Int32

    # How many fetches the sequence has made, for tests and tuning.
    getter fetches : Int32 = 0

    @blocks = [] of Block # most recently used first
    @lock = Mutex.new

    # Makes a sequence of *size* residues read through *fetcher*.
    def initialize(@fetcher : Fetcher, *, @size : Int64, @rna : Bool = false, @block_size : Int32 = 131_072,
                   @cache_blocks : Int32 = 4)
      raise ArgumentError.new("size must not be negative, not #{@size}") if @size < 0
      raise ArgumentError.new("block size must be positive, not #{@block_size}") unless @block_size > 0
      raise ArgumentError.new("cache must keep at least one block, not #{@cache_blocks}") unless @cache_blocks > 0
    end

    def read(start : Int64, dest : Bytes) : Nil
      count = dest.size
      return if count == 0
      position = start
      done = 0
      while done < count
        block = block_at(position)
        from = (position - block.start).to_i32
        take = Math.min(block.bytes.size - from, count - done)
        (block.bytes.to_unsafe + from).copy_to(dest.to_unsafe + done, take)
        done += take
        position += take
      end
    end

    protected def unsafe_byte_at(index : Int64) : UInt8
      block = block_at(index)
      block.bytes.unsafe_fetch(index - block.start)
    end

    private def block_at(position : Int64) : Block
      start = position - position % @block_size
      @lock.synchronize do
        if found = @blocks.index { |block| block.start == start }
          block = @blocks.delete_at(found)
          @blocks.unshift(block)
          return block
        end
      end
      count = Math.min(@block_size.to_i64, @size - start).to_i32
      bytes = @fetcher.fetch(start, count)
      unless bytes.size == count
        raise Residues::StaleSourceError.new("Fetched #{bytes.size} residues, expected #{count}", @fetcher.origin)
      end
      block = Block.new(start, bytes)
      @lock.synchronize do
        @fetches += 1
        @blocks.reject! { |kept| kept.start == start }
        @blocks.unshift(block)
        @blocks.pop(@blocks.size - @cache_blocks) if @blocks.size > @cache_blocks
      end
      block
    end
  end
end
