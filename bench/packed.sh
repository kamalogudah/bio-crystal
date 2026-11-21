#!/bin/sh
# Builds the packed-sequence benchmark and runs each mode on a 250 Mbp
# synthetic chromosome (chr1 is 249 Mbp), each in its own process.
# Usage: bench/packed.sh [RESULTS_FILE] [MBP]
set -eu
cd "$(dirname "$0")/.."

crystal build --release bench/packed.cr -o bin/bench_packed
MBP="${2:-250}"
{
  echo "command: bench/packed.sh ($(date -u +%Y-%m-%dT%H:%M:%SZ)), $MBP Mbp"
  echo "cpu: $( (grep -m1 'model name' /proc/cpuinfo 2>/dev/null || sysctl -n machdep.cpu.brand_string 2>/dev/null || echo unknown) | sed 's/.*: //')"
  for mode in string packed2 packed4 file views; do
    echo
    bin/bench_packed "$mode" "$MBP"
  done
} | tee "${1:-/dev/null}"
