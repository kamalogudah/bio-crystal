#!/bin/sh
# Regenerates the original PHYLIP fixtures in this directory from invented
# alignments (see invent.py): distance matrices from dnadist (square and
# lower-triangular) and protdist, two bootstrap replicates from seqboot, and
# dnadist's matrices for both. Needs python3 and Docker; the parsers and their
# specs never run PHYLIP.
#
#   spec/fixtures/phylip/generate.sh
#
# PHYLIP programs read `infile`, write `outfile`, and take their options as
# menu answers on standard input. Output depends on the image, so it is
# pinned by digest; nothing in it changes between runs.
set -eu
IMAGE=quay.io/biocontainers/phylip@sha256:567ca7014610bee983b4b773c14f95e3466e60edcb30e73d6296f586786768aa
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

python3 -I "$HERE/invent.py" "$WORK"
cp "$WORK"/*.phy "$HERE/"

# phylip PROGRAM INPUT OUTPUT MENU_ANSWERS
phylip() {
  rm -f "$WORK/infile" "$WORK/outfile"
  cp "$HERE/$2" "$WORK/infile"
  printf '%b' "$4" | docker run --rm -i --network none -u "$(id -u):$(id -g)" -v "$WORK:/w" -w /w "$IMAGE" "$1" >/dev/null
  cp "$WORK/outfile" "$HERE/$3"
}

phylip dnadist dna.interleaved.phy dna.dist 'Y\n'
phylip dnadist dna.sequential.phy dna.lower.dist 'I\nL\nY\n'
phylip protdist protein.phy protein.dist 'Y\n'
phylip seqboot dna.interleaved.phy dna.boot.phy 'R\n2\nY\n13\n'
phylip dnadist dna.boot.phy dna.boot.dist 'M\nD\n2\nY\n'
docker run --rm --network none "$IMAGE" sh -c 'ls /usr/local/share/ | grep "^phylip-"' > "$HERE/VERSION"
