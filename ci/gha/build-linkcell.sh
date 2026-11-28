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

# The row grid needs no OpenMP. linkcell otherwise compiles its OpenMP
# k-nearest region, which on macOS needs libomp, and a runner has none
# before the pixi environment is set up.
case "${target:-$(uname -s)}" in
  *darwin* | Darwin) export LINKCELL_OPENMP=0 ;;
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
