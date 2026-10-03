#!/bin/sh
# Builds the GenBank benchmark, generates and checks the small and large corpora,
# and runs each mode in its own process. Usage: bench/genbank.sh [RESULTS_FILE]
set -eu
cd "$(dirname "$0")/.."

bench/corpora.sh genbank

{
  echo "command: bench/genbank.sh ($(date -u +%Y-%m-%dT%H:%M:%SZ))"
  echo "cpu: $( (grep -m1 'model name' /proc/cpuinfo 2>/dev/null || sysctl -n machdep.cpu.brand_string 2>/dev/null || echo unknown) | sed 's/.*: //')"
  for corpus in small large; do
    for mode in read convert transform; do
      echo
      bin/bench_genbank "$mode" "bench/data/$corpus.gb" 5
    done
  done
} | tee "${1:-/dev/null}"
