#!/bin/sh
# Builds the pairwise-alignment benchmark and runs each mode at several
# lengths, each in its own process.
# Usage: bench/msa.sh [RESULTS_FILE]
set -eu
cd "$(dirname "$0")/.."

crystal build --release bench/msa.cr -o bin/bench_msa
{
  echo "command: bench/msa.sh ($(date -u +%Y-%m-%dT%H:%M:%SZ))"
  echo "cpu: $( (grep -m1 'model name' /proc/cpuinfo 2>/dev/null || sysctl -n machdep.cpu.brand_string 2>/dev/null || echo unknown) | sed 's/.*: //')"
  for length in 2000 5000 10000; do
    for mode in full linear anchored; do
      bin/bench_msa "$mode" "$length"
    done
  done
} | tee "${1:-/dev/null}"
