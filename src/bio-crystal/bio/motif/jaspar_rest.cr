# Selective require path under the shard name. Not loaded by `require "bio-crystal"` (pulls in HTTP::Client).
require "../../../bio/motif/jaspar_rest"
