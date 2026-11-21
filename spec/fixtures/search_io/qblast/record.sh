#!/bin/sh
# Re-records the qblast responses in this directory from NCBI's BLAST URL API.
# The offline specs replay them through a fake transport; see LICENSES/provenance.md.
# Needs curl and network access. A search takes about a minute. NCBI asks for at
# most one request every ten seconds and one poll a minute per RID, so this
# script sleeps accordingly; do not loop it.
#
#   spec/fixtures/search_io/qblast/record.sh
#
# recorded_put.html and recorded_status_waiting.html are real pages from one run
# (2026-11-20; the search stayed WAITING for 30 minutes and was abandoned, so no
# real READY page or report was captured). The other committed files were written by hand to the layout the URL API documents
# (the QBlastInfoBegin/QBlastInfoEnd block of each page); this script is how to
# replace them with real recordings. Results change as the databases grow, so
# the specs that replay a recorded report must be updated after re-recording.
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
URL=https://blast.ncbi.nlm.nih.gov/Blast.cgi
QUERY=MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG

curl -sS -o "$HERE/put.html" \
  -d CMD=Put -d PROGRAM=blastp -d DATABASE=swissprot -d HITLIST_SIZE=3 -d QUERY=$QUERY \
  -d tool=bio-crystal "$URL"
RID=$(sed -n 's/^[[:space:]]*RID = \(.*\)$/\1/p' "$HERE/put.html")
RTOE=$(sed -n 's/^[[:space:]]*RTOE = \(.*\)$/\1/p' "$HERE/put.html")
echo "RID=$RID RTOE=$RTOE"
sleep "$RTOE"
while :; do
  sleep 60
  curl -sS -o "$HERE/status.tmp" -d CMD=Get -d RID="$RID" -d FORMAT_OBJECT=SearchInfo -d tool=bio-crystal "$URL"
  grep -q 'Status=WAITING' "$HERE/status.tmp" || break
  cp "$HERE/status.tmp" "$HERE/status_waiting.html"
done
mv "$HERE/status.tmp" "$HERE/status_ready.html"
sleep 10
curl -sS -o "$HERE/result.xml" -d CMD=Get -d RID="$RID" -d FORMAT_TYPE=XML -d tool=bio-crystal "$URL"
