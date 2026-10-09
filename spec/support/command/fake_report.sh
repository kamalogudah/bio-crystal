#!/bin/sh
# Stands in for a program that prints a report (MAST, EMBOSS) in runner
# specs. Writes its arguments, NUL-separated, to $FAKE_ARGS and its standard
# input to $FAKE_STDIN when they are set, prints the file $FAKE_REPORT,
# writes $FAKE_STDERR to standard error, and exits with $FAKE_STATUS
# (default 0).
if [ -n "${FAKE_ARGS:-}" ]; then printf '%s\0' "$@" > "$FAKE_ARGS"; fi
if [ -n "${FAKE_STDIN:-}" ]; then cat > "$FAKE_STDIN"; else cat > /dev/null; fi
if [ -n "${FAKE_REPORT:-}" ]; then cat "$FAKE_REPORT"; fi
if [ -n "${FAKE_STDERR:-}" ]; then printf '%s\n' "$FAKE_STDERR" >&2; fi
exit "${FAKE_STATUS:-0}"
