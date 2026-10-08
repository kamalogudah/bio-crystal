#!/bin/sh
# Writes $2 to stdout and $3 to stderr, then exits with status $1.
printf '%s' "$2"
printf '%s' "$3" >&2
exit "$1"
