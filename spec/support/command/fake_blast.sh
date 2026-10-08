#!/bin/sh
# Stands in for a BLAST+ program in Bio::Blast::Runner specs. Writes its
# arguments, NUL-separated, to $FAKE_BLAST_ARGS and its standard input to
# $FAKE_BLAST_STDIN when they are set, prints the file $FAKE_BLAST_REPORT,
# writes $FAKE_BLAST_STDERR to standard error, sleeps $FAKE_BLAST_SLEEP
# seconds if set, and exits with $FAKE_BLAST_STATUS (default 0).
if [ -n "${FAKE_BLAST_ARGS:-}" ]; then printf '%s\0' "$@" > "$FAKE_BLAST_ARGS"; fi
if [ -n "${FAKE_BLAST_STDIN:-}" ]; then cat > "$FAKE_BLAST_STDIN"; else cat > /dev/null; fi
if [ -n "${FAKE_BLAST_REPORT:-}" ]; then cat "$FAKE_BLAST_REPORT"; fi
if [ -n "${FAKE_BLAST_STDERR:-}" ]; then printf '%s\n' "$FAKE_BLAST_STDERR" >&2; fi
if [ -n "${FAKE_BLAST_SLEEP:-}" ]; then exec sleep "$FAKE_BLAST_SLEEP"; fi
exit "${FAKE_BLAST_STATUS:-0}"
