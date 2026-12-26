#!/usr/bin/env bash
# MIT License
# Copyright 2023--present rgpot developers
# Builds the minimage library that librgpot loads at run time, at the
# commit third_party/minimage/PIN names, and exports its path as
# RGPOT_MINIMAGE_LIBRARY for the steps that follow.
# Usage: ci/gha/build-minimage.sh [RUST_TARGET]
# Needs git and cargo, and python3 for a windows DLL.
# With a windows-gnu RUST_TARGET on a Linux host the exported path is
# the one wine sees.
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
pin="$root/third_party/minimage/PIN"
rev=$(awk '$1 == "minimage" { print $2 }' "$pin")
url=$(awk '$1 == "url" { print $2 }' "$pin")
headers=$(awk '$1 == "path" { for (i = 2; i <= NF; i++) print $i }' "$pin")
target="${1:-}"
src="${RUNNER_TEMP:-${TMPDIR:-/tmp}}/minimage-$rev"

if [ ! -f "$src/Cargo.toml" ]; then
  bash "$root/ci/gha/fetch-pinned.sh" "$src" "$url" "$rev"
fi
# The headers librgpot was compiled against are the ones of this commit.
for header in $headers; do
  cmp "$src/$header" "$root/third_party/minimage/$(basename "$header")"
done

if [ -n "$target" ]; then
  cargo build --manifest-path "$src/Cargo.toml" --release --locked --lib --target "$target"
  out="$src/target/$target/release"
else
  cargo build --manifest-path "$src/Cargo.toml" --release --locked --lib
  out="$src/target/release"
fi

case "${target:-$(uname -s)}" in
  *windows* | MINGW* | MSYS* | CYGWIN*) lib="$out/minimage.dll" ;;
  *darwin* | Darwin) lib="$out/libminimage.dylib" ;;
  *) lib="$out/libminimage.so" ;;
esac
test -f "$lib"

# GNU ld records a TLS displacement as a HIGHLOW base relocation.
# The loader then adds the rebase delta to that offset. Wine rebases
# the DLL, so the first TLS read faults. The second library is rebased
# on Windows too, because both prefer the same base. Drop those entries.
# A load at the preferred base is unchanged.
case "$lib" in
  *.dll) python3 "$root/ci/gha/neutralize_pe_tls_disp.py" "$lib" ;;
esac

case "$(uname -s)" in
  MINGW* | MSYS* | CYGWIN*) lib=$(cygpath -w "$lib") ;;
  Linux)
    case "$target" in
      *windows*) lib="Z:${lib//\//\\}" ;;
    esac
    ;;
esac
echo "minimage $rev: $lib"
if [ -n "${GITHUB_ENV:-}" ]; then
  echo "RGPOT_MINIMAGE_LIBRARY=$lib" >> "$GITHUB_ENV"
fi
