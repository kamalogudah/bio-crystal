#!/bin/sh
# Stands in for a multiple alignment program (clustalw2, mafft, muscle,
# probcons, t_coffee) in Bio::Alignment::Factory specs.
#
# Writes its arguments, NUL-separated, to $FAKE_ARGS and its working
# directory to $FAKE_PWD when they are set. Finds its input file as the
# argument after $FAKE_IN_OPTION, the argument starting with
# $FAKE_IN_PREFIX (prefix removed), or the first or last argument
# ($FAKE_IN=first or last), and copies it to $FAKE_INPUT when set. Writes
# the file $FAKE_REPORT to the argument after $FAKE_OUT_OPTION or starting
# with $FAKE_OUT_PREFIX, or else prints it. Writes $FAKE_STDERR to standard
# error and exits with $FAKE_STATUS (default 0).
if [ -n "${FAKE_ARGS:-}" ]; then printf '%s\0' "$@" > "$FAKE_ARGS"; fi
if [ -n "${FAKE_PWD:-}" ]; then pwd > "$FAKE_PWD"; fi
in=""; out=""; prev=""; first=""; last=""
for arg in "$@"; do
  if [ -z "$first" ]; then first=$arg; fi
  last=$arg
  if [ -n "${FAKE_IN_OPTION:-}" ] && [ "$prev" = "$FAKE_IN_OPTION" ]; then in=$arg; fi
  if [ -n "${FAKE_OUT_OPTION:-}" ] && [ "$prev" = "$FAKE_OUT_OPTION" ]; then out=$arg; fi
  if [ -n "${FAKE_IN_PREFIX:-}" ] && [ "${arg#"$FAKE_IN_PREFIX"}" != "$arg" ]; then in=${arg#"$FAKE_IN_PREFIX"}; fi
  if [ -n "${FAKE_OUT_PREFIX:-}" ] && [ "${arg#"$FAKE_OUT_PREFIX"}" != "$arg" ]; then out=${arg#"$FAKE_OUT_PREFIX"}; fi
  prev=$arg
done
case "${FAKE_IN:-}" in
  first) in=$first ;;
  last) in=$last ;;
esac
if [ -n "${FAKE_INPUT:-}" ] && [ -n "$in" ]; then cp "$in" "$FAKE_INPUT"; fi
if [ -n "${FAKE_REPORT:-}" ]; then
  if [ -n "$out" ]; then cp "$FAKE_REPORT" "$out"; else cat "$FAKE_REPORT"; fi
fi
if [ -n "${FAKE_STDERR:-}" ]; then printf '%s\n' "$FAKE_STDERR" >&2; fi
exit "${FAKE_STATUS:-0}"
