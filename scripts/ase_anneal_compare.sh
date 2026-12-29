#!/usr/bin/env bash
# The scripts of the molecular tutorial on rgpot potentials, in one command:
#
#     pixi run -e rpctest ase-anneal-compare
#
# It builds this checkout (scripts/stack_env.sh), then runs:
#   1. tests/ase_vs_anneal.py  -- ASE LBFGSLineSearch vs scipy dual_annealing vs anneal
#      portfolio on an LJ7 cluster (global minimization showcase).
#   2. tests/con_relax_demo.py -- readcon -> rgpot -> ASE relaxation of a CuH2
#      structure loaded from a .con file.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
. "$ROOT/scripts/stack_env.sh"

echo
python "$ROOT/tests/ase_vs_anneal.py"
echo
python "$ROOT/tests/con_relax_demo.py" "$STACK_BUILD/relaxed.con"
