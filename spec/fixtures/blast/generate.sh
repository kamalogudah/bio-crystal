#!/bin/sh
# Regenerates the original BLAST+ fixtures in this directory from invented
# sequences (see invent.py). Needs python3 and Docker; the report parsers and
# their specs never run BLAST+.
#
#   spec/fixtures/blast/generate.sh
#
# Output depends on the image, so it is pinned by digest. Text reports also
# print the database's "Posted date", which is the time of the run, so that
# line changes every time; nothing else does.
set -eu
IMAGE=ncbi/blast@sha256:d7329b9c524e9d16009d6a132c292fc0c255a9eb23f02f4fda211287fcec4699
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

python3 -I "$HERE/invent.py" "$WORK"
cp "$WORK"/*.fa "$HERE/"

blast() {
  docker run --rm --network none -u "$(id -u):$(id -g)" -v "$WORK:/w" -w /w "$IMAGE" "$@"
}

blast makeblastdb -in proteins.fa -dbtype prot -out proteins -parse_seqids >/dev/null
blast makeblastdb -in nucleotides.fa -dbtype nucl -out nucleotides >/dev/null

TABULAR_FIELDS="qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen sstrand qframe sframe score nident positive gaps stitle qseq sseq"

# search NAME PROGRAM QUERY DB [OPTIONS...]
search() {
  name=$1 program=$2 query=$3 db=$4
  shift 4
  for fmt in 0 5 6 7; do
    case $fmt in
      0) ext=txt ;;
      5) ext=xml ;;
      6) ext=tsv ;;
      7) ext=commented.tsv ;;
    esac
    blast "$program" -query "$query" -db "$db" -outfmt "$fmt" "$@" > "$HERE/$name.$ext"
  done
  blast "$program" -query "$query" -db "$db" -outfmt "7 $TABULAR_FIELDS" "$@" > "$HERE/$name.fields.commented.tsv"
}

search blastp blastp protein_queries.fa proteins -evalue 1e-3
search blastn blastn nucleotide_queries.fa nucleotides -evalue 1e-5 -dust no
search blastx blastx translated_queries.fa proteins -evalue 1e-3
blast blastn -query nucleotide_queries.fa -db nucleotides -evalue 1e-5 -dust no -outfmt "6 $TABULAR_FIELDS" > "$HERE/blastn.fields.tsv"
blast psiblast -query protein_queries.fa -db proteins -evalue 1e-3 -num_iterations 3 -outfmt 0 > "$HERE/psiblast.txt"
blast psiblast -query protein_queries.fa -db proteins -evalue 1e-3 -num_iterations 3 -outfmt 5 > "$HERE/psiblast.xml"
blast psiblast -query protein_queries.fa -db proteins -evalue 1e-3 -num_iterations 3 -outfmt 7 > "$HERE/psiblast.commented.tsv"
blast blastp -version > "$HERE/VERSION"
