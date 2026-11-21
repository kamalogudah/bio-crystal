#!/bin/sh
# Writes each argument followed by a NUL byte, so the spec can split them back
# exactly, newlines and all.
printf '%s\0' "$@"
