#!/bin/sh
# Runs bio-crystal, BioRuby, and Biopython on the same small and large FASTA,
# FASTQ, and GenBank corpora, each mode in its own process, and writes the raw
# reports. bench/summarize.cr turns them into the tables in bench/README.md.
# Usage: bench/compare.sh [RESULTS_FILE] [ITERATIONS]
set -eu
cd "$(dirname "$0")/.."
iterations=${2:-5}

bench/corpora.sh fasta fastq genbank
bench/baselines.sh setup

run() {
  echo
  echo "\$ $*"
  "$@"
}

{
  echo "command: bench/compare.sh ($(date -u +%Y-%m-%dT%H:%M:%SZ)), $iterations timed passes"
  echo "cpu: $( (grep -m1 'model name' /proc/cpuinfo 2>/dev/null || sysctl -n machdep.cpu.brand_string 2>/dev/null || echo unknown) | sed 's/.*: //')"
  echo "os: $(uname -srm)"
  echo "governor: $(cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null || echo unknown)"
  for spec in "fasta fa read transform|read lowlevel transform" \
    "fastq fq read flatfile transform|read lowlevel transform" \
    "genbank gb read convert transform|read transform"; do
    crystal_modes=${spec%%|*}
    python_modes=${spec#*|}
    # shellcheck disable=SC2086
    set -- $crystal_modes
    format=$1 ext=$2
    shift 2
    crystal_modes=$*
    for corpus in small large; do
      input="bench/data/$corpus.$ext"
      for mode in $crystal_modes; do run "bin/bench_$format" "$mode" "$input" "$iterations"; done
      for mode in $crystal_modes; do
        [ "$mode" = flatfile ] || run bench/baselines.sh ruby "$format" "$mode" "$input" "$iterations"
      done
      for mode in $python_modes; do run bench/baselines.sh python "$format" "$mode" "$input" "$iterations"; done
    done
  done
} | tee "${1:-/dev/null}"
