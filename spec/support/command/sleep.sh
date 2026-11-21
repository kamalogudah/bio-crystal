#!/bin/sh
# Writes "started" to stdout and $2 to stderr, then sleeps for $1 seconds.
# With $3 = ignore-term the sleep ignores SIGTERM; with $3 = background a second
# sleep runs as a child that keeps stdout and stderr open after the first is
# killed.
echo started
printf '%s' "$2" >&2
case "$3" in
  ignore-term) trap '' TERM ;;
  background) sleep "$1" & ;;
esac
exec sleep "$1"
