#!/bin/sh
# Builds the FASTQ benchmark, generates the small and large corpora, and runs
# each mode in its own process. Usage: bench/fastq.sh [RESULTS_FILE]
set -eu
cd "$(dirname "$0")/.."

mkdir -p bin bench/data
crystal build --release bench/fastq.cr -o bin/bench_fastq

[ -f bench/data/small.fq ] || bin/bench_fastq generate bench/data/small.fq 5000 50 300 42
[ -f bench/data/large.fq ] || bin/bench_fastq generate bench/data/large.fq 250000 50 300 42

{
  echo "command: bench/fastq.sh ($(date -u +%Y-%m-%dT%H:%M:%SZ))"
  echo "cpu: $( (grep -m1 'model name' /proc/cpuinfo 2>/dev/null || sysctl -n machdep.cpu.brand_string 2>/dev/null || echo unknown) | sed 's/.*: //')"
  for corpus in small large; do
    for mode in read flatfile transform; do
      echo
      bin/bench_fastq "$mode" "bench/data/$corpus.fq" 5
    done
  done
} | tee "${1:-/dev/null}"
