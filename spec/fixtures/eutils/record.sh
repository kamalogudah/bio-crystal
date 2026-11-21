#!/bin/sh
# Re-records the NCBI E-utilities responses in this directory. The specs replay
# them through a fake transport and never reach NCBI; see LICENSES/provenance.md.
# Needs curl and network access; sends no email address or API key.
#
#   spec/fixtures/eutils/record.sh
#
# Each request is the POST form that Bio::NCBI::REST sends. Results change as
# PubMed grows, so the specs that replay them must be updated after re-recording.
# MEDLINE abstracts (AB, OAB) are replaced by a placeholder, since publishers
# may hold copyright in them. http429.json and http502.html are real error
# responses captured by hand (a burst of six parallel einfo requests, and a
# transient gateway error); they cannot be re-recorded on demand, and the
# client address NCBI echoes in http429.json was replaced by 192.0.2.1.
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
EUTILS=https://eutils.ncbi.nlm.nih.gov/entrez/eutils

# post OUTPUT UTILITY [curl form arguments...]
post() {
  out=$1 util=$2
  shift 2
  sleep 1 # stay well under 3 requests per second
  curl -sS --fail-with-body -o "$HERE/$out" -d tool=bio-crystal "$@" "$EUTILS/$util.fcgi"
}

# Replaces each AB/OAB field (with its continuation lines) by a placeholder.
strip_abstracts() {
  awk '
    /^(AB|OAB) *- / { print substr($0, 1, 6) "(Abstract omitted from this fixture; see PubMed.)"; skip = 1; next }
    skip && /^      / { next }
    { skip = 0; print }
  ' "$HERE/$1" > "$HERE/$1.tmp"
  mv "$HERE/$1.tmp" "$HERE/$1"
}

post einfo.xml einfo
post einfo_pubmed.xml einfo -d db=pubmed

for start in 0 3 6; do
  post "esearch_bioruby_$start.xml" esearch -d db=pubmed -d term=bioruby -d retmax=3 -d retstart=$start
done
post esearch_count.xml esearch -d db=pubmed -d term=bioruby -d rettype=count
post esearch_not_found.xml esearch -d db=pubmed --data-urlencode "term=bioruby AND zzqqxyzzy"
post esearch_empty_term.xml esearch -d db=pubmed -d term=

post esearch_history.xml esearch -d db=pubmed -d term=bioruby -d usehistory=y -d retmax=0
web_env=$(sed -n 's:.*<WebEnv>\([^<]*\)</WebEnv>.*:\1:p' "$HERE/esearch_history.xml")
post efetch_history_0.txt efetch -d db=pubmed -d rettype=medline -d retmode=text \
  -d "WebEnv=$web_env" -d query_key=1 -d retstart=0 -d retmax=5
post efetch_history_5.txt efetch -d db=pubmed -d rettype=medline -d retmode=text \
  -d "WebEnv=$web_env" -d query_key=1 -d retstart=5 -d retmax=3
strip_abstracts efetch_history_0.txt
strip_abstracts efetch_history_5.txt

post efetch_medline.txt efetch -d db=pubmed -d rettype=medline -d retmode=text -d id=20739307,16734914
strip_abstracts efetch_medline.txt
# NCBI answers an unknown database with HTTP 400 and an XML error body.
curl -sS -o "$HERE/efetch_bad_db.xml" -d tool=bio-crystal -d db=nosuchdb -d id=1 "$EUTILS/efetch.fcgi"

post esummary.xml esummary -d db=pubmed -d id=20739307,16734914
post elink.xml elink -d dbfrom=pubmed -d db=pmc -d id=20739307,16734914 -d linkname=pubmed_pmc
post elink_history.xml elink -d dbfrom=pubmed -d db=pmc -d id=20739307,16734914 -d linkname=pubmed_pmc \
  -d cmd=neighbor_history
post epost.xml epost -d db=pubmed -d id=20739307,16734914
# One valid and one unknown UID: NCBI reports the unknown one as an ERROR
# element next to the other's DocSum.
post esummary_partial.xml esummary -d db=pubmed -d id=20739307,999999999
post epost_invalid.xml epost -d db=pubmed -d id=abc
