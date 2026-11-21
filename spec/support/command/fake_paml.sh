#!/bin/sh
# Stands in for a PAML program (codeml, baseml, yn00) in Bio::PAML runner
# specs. Takes the control file as its only argument, as PAML does. Copies
# the control file to $FAKE_PAML_CONTROL and lists the working directory's
# files, one per line, to $FAKE_PAML_FILES when they are set; copies the file
# $FAKE_PAML_REPORT to the control file's outfile and $FAKE_PAML_RATES to
# `rates` when set; prints "fake PAML" and $FAKE_PAML_STDERR (to standard
# error); and exits with $FAKE_PAML_STATUS (default 0).
control=$1
if [ -n "${FAKE_PAML_CONTROL:-}" ]; then cp "$control" "$FAKE_PAML_CONTROL"; fi
if [ -n "${FAKE_PAML_FILES:-}" ]; then ls -1 > "$FAKE_PAML_FILES"; fi
outfile=$(sed -n 's/^outfile = //p' "$control")
if [ -n "${FAKE_PAML_REPORT:-}" ]; then cp "$FAKE_PAML_REPORT" "$outfile"; fi
if [ -n "${FAKE_PAML_RATES:-}" ]; then cp "$FAKE_PAML_RATES" rates; fi
echo "fake PAML"
if [ -n "${FAKE_PAML_STDERR:-}" ]; then printf '%s\n' "$FAKE_PAML_STDERR" >&2; fi
exit "${FAKE_PAML_STATUS:-0}"
