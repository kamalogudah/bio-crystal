require "spec"
require "../src/bio-crystal"
require "./support/fixtures"
require "./support/network"
require "./support/commands"
require "./support/streams"
require "./support/eutils"

# Used heap bytes after a full collection. `GC.stats.heap_size` counts the
# pages the runtime has mapped, including free pages it does not return, so it
# can grow under fragmentation even when live data does not. `heap_size -
# free_bytes` is the mapped-but-used heap that a bounded-memory spec should
# track, and it is stable when many specs share one process.
def used_heap : Int64
  GC.collect
  GC.stats.heap_size.to_i64 - GC.stats.free_bytes.to_i64
end
