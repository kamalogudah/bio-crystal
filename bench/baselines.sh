#!/bin/sh
# Installs the pinned BioRuby and Biopython baselines under bench/baselines/
# (git-ignored) and runs their benchmark scripts. Neither is a dependency of
# the shard. Usage:
#   bench/baselines.sh setup                          # bundle install + uv venv
#   bench/baselines.sh ruby FORMAT MODE IN [ITERATIONS]
#   bench/baselines.sh python FORMAT MODE IN [ITERATIONS]
# Needs Ruby with Bundler for BioRuby, and uv (https://docs.astral.sh/uv/),
# which downloads its own CPython $PYTHON_VERSION, for Biopython.
set -eu
cd "$(dirname "$0")/.."
root=$PWD/bench/baselines
PYTHON_VERSION=${PYTHON_VERSION:-3.13.7}
export BUNDLE_GEMFILE="$root/Gemfile" BUNDLE_PATH="$root/vendor" BUNDLE_FROZEN=true

command=${1:-}
[ $# -gt 0 ] && shift
case "$command" in
  setup)
    bundle install --quiet
    uv python install --quiet "$PYTHON_VERSION"
    uv venv --quiet --allow-existing --managed-python --python "$PYTHON_VERSION" "$root/.venv"
    VIRTUAL_ENV="$root/.venv" uv pip install --quiet --require-hashes -r "$root/requirements.txt"
    ;;
  ruby)
    exec bundle exec ruby -W0 bench/bioruby.rb "$@"
    ;;
  python)
    exec "$root/.venv/bin/python" bench/biopython.py "$@"
    ;;
  *)
    echo "usage: bench/baselines.sh setup | ruby ARGS... | python ARGS..." >&2
    exit 2
    ;;
esac
