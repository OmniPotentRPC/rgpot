#!/usr/bin/env bash
# Render the rgpot LJ double-well 2D PES (local optimizer vs anneal global).
# Builds this checkout first (scripts/stack_env.sh).
#
#     pixi run -e rpctest pes-double-well [out.png]
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
. "$ROOT/scripts/stack_env.sh"

python "$ROOT/tests/pes_double_well.py" "$@"
