#!/bin/sh
# Regenerates the original PAML fixtures in this directory: a codon alignment
# simulated by evolver (see invent.py), its translation, and the reports of
# codeml (site models M0 to M8), aaml (codeml on proteins), baseml, and yn00,
# with the rates files of aaml and baseml. Needs python3 and Docker; the
# report parsers and their specs never run PAML.
#
#   spec/fixtures/paml/generate.sh
#
# Output depends on the image, so it is pinned by digest. Reports print the
# time each run took ("Time used"), so those lines can change; nothing else
# does.
set -eu
IMAGE=quay.io/biocontainers/paml@sha256:0cc80584314881e9695926a4c0c83fa396dd9d261c8a7d67a27615bdf9ca259d
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

paml() {
  docker run --rm --network none -u "$(id -u):$(id -g)" -v "$WORK:/w" -w /w "$IMAGE" "$@"
}

python3 -I "$HERE/invent.py" control "$WORK"
for partition in slow fast; do
  paml evolver 6 "$partition.dat" >/dev/null
  mv "$WORK/mc.txt" "$WORK/$partition.txt"
done
python3 -I "$HERE/invent.py" mix "$WORK"
printf '  6  1\n\n((((alpha,beta),gamma),delta),epsilon,zeta);\n' > "$WORK/species.tree"
cp "$WORK/codons.phy" "$WORK/proteins.phy" "$WORK/species.tree" "$HERE/"

# control NAME KEY=VALUE... writes NAME.ctl
control() {
  name=$1
  shift
  : > "$WORK/$name.ctl"
  for option in "$@"; do
    printf '%14s = %s\n' "${option%%=*}" "${option#*=}" >> "$WORK/$name.ctl"
  done
}

CODEML="seqfile=codons.phy treefile=species.tree noisy=0 verbose=0 runmode=0 seqtype=1 CodonFreq=2
clock=0 model=0 icode=0 fix_kappa=0 kappa=2 fix_omega=0 omega=1.5 fix_alpha=1 alpha=0 Malpha=0
ncatG=10 getSE=0 RateAncestor=0 Small_Diff=.5e-6 cleandata=1 method=0"

# codeml NAME NSSITES
codeml() {
  # shellcheck disable=SC2086
  control "codeml-$1" outfile="codeml-$1.txt" $CODEML "NSsites=$2"
  paml codeml "codeml-$1.ctl" >/dev/null
  cp "$WORK/codeml-$1.txt" "$HERE/"
}

codeml m0 "0"
codeml m0m3 "0 3"
codeml m1m2 "1 2"
codeml m7m8 "7 8"
cp "$WORK/codeml-m0m3.ctl" "$HERE/codeml.ctl"

control aaml seqfile=proteins.phy treefile=species.tree outfile=aaml.txt noisy=0 verbose=0 runmode=0 \
  seqtype=2 aaRatefile=/usr/local/dat/wag.dat model=3 clock=0 fix_alpha=0 alpha=0.5 Malpha=0 ncatG=4 \
  getSE=0 RateAncestor=1 Small_Diff=.5e-6 cleandata=1 method=0
paml codeml aaml.ctl >/dev/null
cp "$WORK/aaml.txt" "$HERE/"
cp "$WORK/rates" "$HERE/aaml.rates"

control baseml seqfile=codons.phy treefile=species.tree outfile=baseml.txt noisy=0 verbose=0 runmode=0 \
  model=4 Mgene=0 clock=0 fix_kappa=0 kappa=2.5 fix_alpha=0 alpha=0.5 Malpha=0 ncatG=5 nhomo=0 \
  getSE=0 RateAncestor=1 Small_Diff=1e-6 cleandata=1 method=0
paml baseml baseml.ctl >/dev/null
cp "$WORK/baseml.txt" "$HERE/"
cp "$WORK/rates" "$HERE/baseml.rates"

control yn00 seqfile=codons.phy outfile=yn00.txt verbose=0 icode=0 weighting=0 commonf3x4=0
paml yn00 yn00.ctl >/dev/null
cp "$WORK/yn00.txt" "$HERE/"

paml evolver 0 2>/dev/null | sed -n '1p' > "$HERE/VERSION"
