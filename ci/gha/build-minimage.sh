#!/usr/bin/env bash
# MIT License
# Copyright 2023--present rgpot developers
# Builds the minimage library that librgpot loads at run time, at the
# commit third_party/minimage/PIN names, and exports its path as
# RGPOT_MINIMAGE_LIBRARY for the steps that follow.
# Usage: ci/gha/build-minimage.sh [RUST_TARGET]
# Needs git and cargo. With a windows-gnu RUST_TARGET on a Linux host the
# exported path is the one wine sees.
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
pin="$root/third_party/minimage/PIN"
rev=$(awk '$1 == "minimage" { print $2 }' "$pin")
url=$(awk '$1 == "url" { print $2 }' "$pin")
headers=$(awk '$1 == "path" { for (i = 2; i <= NF; i++) print $i }' "$pin")
target="${1:-}"
src="${RUNNER_TEMP:-${TMPDIR:-/tmp}}/minimage-$rev"

if [ ! -f "$src/Cargo.toml" ]; then
  mkdir -p "$src"
  git -C "$src" init --quiet
  git -C "$src" fetch --quiet --depth 1 "$url" "$rev"
  git -C "$src" checkout --quiet FETCH_HEAD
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
