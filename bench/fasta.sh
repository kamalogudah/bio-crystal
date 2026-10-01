#!/bin/sh
# Builds the FASTA benchmark, generates the small and large corpora, and runs
# each mode in its own process. Usage: bench/fasta.sh [RESULTS_FILE]
set -eu
cd "$(dirname "$0")/.."

mkdir -p bin bench/data
crystal build --release bench/fasta.cr -o bin/bench_fasta

[ -f bench/data/small.fa ] || bin/bench_fasta generate bench/data/small.fa 1000 100 2000 42
[ -f bench/data/large.fa ] || bin/bench_fasta generate bench/data/large.fa 100000 100 2000 42

{
  echo "command: bench/fasta.sh ($(date -u +%Y-%m-%dT%H:%M:%SZ))"
  echo "cpu: $( (grep -m1 'model name' /proc/cpuinfo 2>/dev/null || sysctl -n machdep.cpu.brand_string 2>/dev/null || echo unknown) | sed 's/.*: //')"
  for corpus in small large; do
    for mode in read transform; do
      echo
      bin/bench_fasta "$mode" "bench/data/$corpus.fa" 5
    done
  done
} | tee "${1:-/dev/null}"
