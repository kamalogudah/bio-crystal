#!/bin/sh
# Regenerates the original EMBOSS fixtures in this directory from invented
# sequences (see invent.py): global (needle) and local (water) pairwise
# alignment reports in EMBOSS's srspair and pair formats, and the FASTA that
# seqret, revseq, and transeq write. Needs python3 and Docker; the parsers and
# their specs never run EMBOSS.
#
#   spec/fixtures/emboss/generate.sh
#
# Output depends on the image, so it is pinned by digest. Alignment reports
# print the time of the run as "Rundate", so that line changes every time;
# nothing else does.
set -eu
IMAGE=quay.io/biocontainers/emboss@sha256:a9bf499a690de7950a3f553793ea45daa947c63946a43edaefdbcfb0e9960a97
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

emboss() {
  docker run --rm --network none -u "$(id -u):$(id -g)" -v "$WORK:/w" -w /w "$IMAGE" "$@" -auto -stdout
}

python3 -I "$HERE/invent.py" "$WORK"
cp "$WORK"/*.fa "$HERE/"

emboss needle -asequence protein.fa -bsequence proteins.fa -gapopen 10 -gapextend 0.5 > "$HERE/needle.txt"
emboss needle -asequence dna.fa -bsequence dnas.fa -gapopen 10 -gapextend 0.5 -aformat pair > "$HERE/needle.pair.txt"
emboss needle -asequence dna_end.fa -bsequence dna.fa -gapopen 10 -gapextend 0.5 -endweight > "$HERE/needle.endgaps.txt"
emboss water -asequence dna.fa -bsequence dnas.fa -gapopen 10 -gapextend 0.5 > "$HERE/water.txt"
emboss seqret -sequence dnas.fa -osformat embl > "$HERE/seqret.embl"
emboss revseq -sequence dna.fa > "$HERE/revseq.fa"
emboss transeq -sequence dna.fa -frame 6 > "$HERE/transeq.fa"
docker run --rm --network none "$IMAGE" embossversion -auto -stdout > "$HERE/VERSION"
