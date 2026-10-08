#!/bin/sh
# Writes one line, waits for a line on standard input, then writes another.
echo first
read reply
echo "second $reply"
