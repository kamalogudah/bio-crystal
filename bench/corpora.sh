#!/bin/sh
# Builds the benchmark binaries for FORMATs (fasta, fastq, genbank; default all)
# with --release, generates any missing corpus into bench/data/ (git-ignored),
# and checks every corpus against bench/corpora.sha256. Usage:
#   bench/corpora.sh [FORMAT...]
set -eu
cd "$(dirname "$0")/.."
mkdir -p bin bench/data
[ $# -gt 0 ] || set -- fasta fastq genbank

sha256() {
  if command -v sha256sum >/dev/null 2>&1; then sha256sum "$@"; else shasum -a 256 "$@"; fi
}

for format in "$@"; do
  crystal build --release "bench/$format.cr" -o "bin/bench_$format"
  # Corpus name, extension, and generator arguments (RECORDS MIN MAX SEED).
  case "$format" in
    fasta) set_small="small fa 1000 100 2000 42" set_large="large fa 100000 100 2000 42" ;;
    fastq) set_small="small fq 5000 50 300 42" set_large="large fq 250000 50 300 42" ;;
    genbank) set_small="small gb 50 1000 20000 42" set_large="large gb 5000 1000 20000 42" ;;
    *) echo "unknown format $format" >&2; exit 2 ;;
  esac
  for corpus in "$set_small" "$set_large"; do
    # shellcheck disable=SC2086
    set -- $corpus
    file="bench/data/$1.$2"
    shift 2
    [ -f "$file" ] || "bin/bench_$format" generate "$file" "$@"
    grep " $file\$" bench/corpora.sha256 | sha256 -c - >/dev/null ||
      { echo "$file does not match bench/corpora.sha256" >&2; exit 1; }
  done
done
