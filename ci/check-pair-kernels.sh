#!/usr/bin/env bash
# rgpot-pair/csrc holds copies of the CppCore/rgpot C kernels its build script
# compiles, so the crate builds from its crates.io tarball, which cannot reach
# files outside rgpot-pair. Fail when a copy differs from its source; with
# --sync, copy the sources over.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
status=0
while read -r name; do
  [ -n "$name" ] || continue
  if [ "${1:-}" = "--sync" ]; then
    mkdir -p "rgpot-pair/csrc/$(dirname "$name")"
    cp "CppCore/rgpot/$name" "rgpot-pair/csrc/$name"
  elif ! cmp -s "CppCore/rgpot/$name" "rgpot-pair/csrc/$name"; then
    echo "rgpot-pair/csrc/$name differs from CppCore/rgpot/$name; run bash ci/check-pair-kernels.sh --sync" >&2
    status=1
  fi
done < rgpot-pair/csrc/FILES
exit "$status"
