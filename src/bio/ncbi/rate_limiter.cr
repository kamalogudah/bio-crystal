module Bio::NCBI
  # Elapsed time and sleeping, as `Bio::NCBI::RateLimiter` and the retries of
  # `Bio::NCBI::REST` see them. `Clock.system` is the real clock; a test can
  # substitute one that advances when it sleeps, so rate limits and backoff
  # are checked without waiting.
  abstract class Clock
    # Time since an arbitrary fixed origin. Only differences are meaningful.
    abstract def now : Time::Span

    # Waits for *span*.
    abstract def sleep(span : Time::Span) : Nil

    # The monotonic system clock and `::sleep`.
    def self.system : Clock
      SYSTEM
    end

    # :nodoc:
    class System < Clock
      @origin = Time.instant

      def now : Time::Span
        Time.instant - @origin
      end

      def sleep(span : Time::Span) : Nil
        ::sleep(span)
      end
    end

    private SYSTEM = System.new
  end

  # Spaces requests at least `interval` apart.
  #
  # `#wait` reserves the next free slot and sleeps until it, so concurrent
  # callers (fibers or threads) are spaced too, each sleeping outside the
  # lock. The first request does not wait.
  #
  # ```
  # limiter = Bio::NCBI::RateLimiter.new(3.0) # 3 requests per second
  # 3.times { limiter.wait }                  # returns after about 2/3 s
  # ```
  class RateLimiter
    # The least time between two requests.
    getter interval : Time::Span

    @next_slot : Time::Span? = nil
    @mutex = Mutex.new

    @@shared = {} of {String?, Float64} => RateLimiter
    @@shared_mutex = Mutex.new

    # Allows *requests_per_second* requests per second, a positive number.
    def initialize(requests_per_second : Float64, @clock : Clock = Clock.system)
      unless requests_per_second.finite? && requests_per_second > 0
        raise ArgumentError.new("requests_per_second must be a positive number, not #{requests_per_second}")
      end
      @interval = (1.0 / requests_per_second).seconds
    end

    # The process-wide limiter for *api_key* (`nil` for requests without a
    # key) at *requests_per_second*, on the system clock. NCBI counts requests
    # per key, or per address without one, so every client that shares a key
    # should share its limiter.
    def self.shared(api_key : String?, requests_per_second : Float64) : RateLimiter
      @@shared_mutex.synchronize do
        @@shared[{api_key, requests_per_second}] ||= new(requests_per_second)
      end
    end

    # Sleeps until the next request may be sent, and reserves that slot.
    def wait : Nil
      delay = @mutex.synchronize do
        now = @clock.now
        slot = @next_slot.try { |reserved| reserved > now ? reserved : now } || now
        @next_slot = slot + @interval
        slot - now
      end
      @clock.sleep(delay) if delay > Time::Span.zero
    end
  end
end
