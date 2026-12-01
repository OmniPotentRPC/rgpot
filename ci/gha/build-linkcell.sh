#!/usr/bin/env bash
# MIT License
# Copyright 2023--present rgpot developers
# Builds the linkcell library that librgpot loads at run time, at the
# commit third_party/linkcell/PIN names, and exports its path as
# RGPOT_LINKCELL_LIBRARY for the steps that follow.
# Usage: ci/gha/build-linkcell.sh [RUST_TARGET]
# Needs git and cargo. With a windows-gnu RUST_TARGET on a Linux host the
# exported path is the one wine sees.
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
pin="$root/third_party/linkcell/PIN"
rev=$(awk '$1 == "linkcell" { print $2 }' "$pin")
url=$(awk '$1 == "url" { print $2 }' "$pin")
header=$(awk '$1 == "path" { print $2 }' "$pin")
target="${1:-}"
src="${RUNNER_TEMP:-${TMPDIR:-/tmp}}/linkcell-$rev"

if [ ! -f "$src/Cargo.toml" ]; then
  mkdir -p "$src"
  git -C "$src" init --quiet
  git -C "$src" fetch --quiet --depth 1 "$url" "$rev"
  git -C "$src" checkout --quiet FETCH_HEAD
fi
# The header librgpot was compiled against is the one of this commit.
cmp "$src/$header" "$root/third_party/linkcell/linkcell.h"

# linkcell's build script looks for libomp under LIBOMP_PREFIX, the
# active prefix, Homebrew, and the two usual opt paths. This step runs
# before that prefix exists. The neighbour loader does not need the
# OpenMP region, so a Darwin target without libomp builds the rest.
# The target decides, including a cross build whose host is not Darwin.
have_libomp() {
  local prefix
  local brew_prefix=""
  if command -v brew >/dev/null 2>&1; then
    brew_prefix="$(brew --prefix libomp 2>/dev/null || true)"
  fi
  for prefix in "${LIBOMP_PREFIX:-}" "${CONDA_PREFIX:-}" "$brew_prefix" \
      /opt/homebrew/opt/libomp /usr/local/opt/libomp; do
    if [ -n "$prefix" ] && [ -f "$prefix/include/omp.h" ] &&
      [ -f "$prefix/lib/libomp.dylib" ]; then
      return 0
    fi
  done
  return 1
}

case "${target:-$(uname -s)}" in
  *darwin* | *Darwin* | *apple*)
    if ! have_libomp; then
      export LINKCELL_OPENMP=0
    fi
    ;;
esac

if [ -n "$target" ]; then
  cargo build --manifest-path "$src/Cargo.toml" --release --locked --lib --target "$target"
  out="$src/target/$target/release"
else
  cargo build --manifest-path "$src/Cargo.toml" --release --locked --lib
  out="$src/target/release"
fi

case "${target:-$(uname -s)}" in
  *windows* | MINGW* | MSYS* | CYGWIN*) lib="$out/linkcell.dll" ;;
  *darwin* | Darwin) lib="$out/liblinkcell.dylib" ;;
  *) lib="$out/liblinkcell.so" ;;
esac
test -f "$lib"

case "$(uname -s)" in
  MINGW* | MSYS* | CYGWIN*) lib=$(cygpath -w "$lib") ;;
  Linux)
    case "$target" in
      *windows*) lib="Z:${lib//\//\\}" ;;
    esac
    ;;
esac
echo "linkcell $rev: $lib"
if [ -n "${GITHUB_ENV:-}" ]; then
  echo "RGPOT_LINKCELL_LIBRARY=$lib" >> "$GITHUB_ENV"
fi
