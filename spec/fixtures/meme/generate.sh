#!/bin/sh
# Regenerates the original MEME suite fixtures in this directory from invented
# sequences (see invent.py): MEME text reports for DNA (both strands) and
# protein, their motifs in MEME's minimal motif format (meme2meme), and MAST
# hit lists of those motifs against the same sequences. Needs python3 and
# Docker; the parsers and their specs never run the MEME suite.
#
#   spec/fixtures/meme/generate.sh
#
# Output depends on the image, so it is pinned by digest. MEME reports print
# the time each motif took ("Time"), so those lines can change; nothing else
# does.
set -eu
IMAGE=quay.io/biocontainers/meme@sha256:d7190afc62a2a1e2a050ab165274014b4d5a8ef559f8bbced405c57d2bf86353
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

meme_suite() {
  docker run --rm --network none -u "$(id -u):$(id -g)" -v "$WORK:/w" -w /w "$IMAGE" "$@"
}

python3 -I "$HERE/invent.py" "$WORK"
cp "$WORK/sequences.fa" "$WORK/proteins.fa" "$WORK/planted.tsv" "$HERE/"

meme_suite meme sequences.fa -dna -oc dna -mod zoops -nmotifs 2 -minw 8 -maxw 14 -revcomp -seed 7 -nostatus
meme_suite meme proteins.fa -protein -oc protein -mod oops -nmotifs 1 -minw 6 -maxw 12 -seed 7 -nostatus
cp "$WORK/dna/meme.txt" "$HERE/dna.meme.txt"
cp "$WORK/protein/meme.txt" "$HERE/protein.meme.txt"
meme_suite meme2meme dna/meme.txt > "$HERE/dna.motifs.txt"
meme_suite mast -hit_list -nostatus dna/meme.txt sequences.fa > "$HERE/dna.mast.txt"
meme_suite mast -hit_list -nostatus -norc dna/meme.txt sequences.fa > "$HERE/dna.norc.mast.txt"
meme_suite mast -hit_list -nostatus protein/meme.txt proteins.fa > "$HERE/protein.mast.txt"
meme_suite meme -version > "$HERE/VERSION"
