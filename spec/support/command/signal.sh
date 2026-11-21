#!/bin/sh
# Writes to stderr, then kills itself with SIGTERM.
printf 'terminating' >&2
kill -s TERM $$
