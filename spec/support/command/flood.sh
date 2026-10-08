#!/bin/sh
# Writes $1 KiB to standard error, then $1 KiB to standard output, then copies
# standard input to standard output. Fills every pipe buffer.
{ dd if=/dev/zero bs=1024 count="$1" 2>/dev/null; } >&2
dd if=/dev/zero bs=1024 count="$1" 2>/dev/null
cat
