#!/usr/bin/env bash
# MIT License
# Copyright 2023--present rgpot developers
# Builds the linkcell library that librgpot loads at run time, at the
# commit third_party/linkcell/PIN names, and exports its path as
# RGPOT_LINKCELL_LIBRARY for the steps that follow.
# Usage: ci/gha/build-linkcell.sh [RUST_TARGET]
# Needs git and cargo, and python3 for a windows DLL.
# With a windows-gnu RUST_TARGET on a Linux host the exported path is
# the one wine sees.
# RGPOT_LINKCELL_SANITIZE is empty or thread.
# Empty, the default, is this release build.
# thread rebuilds the standard library with the thread sanitizer and
# links the shared library with the caller's clang.
# Unless LINKCELL_OPENMP is already set, thread turns OpenMP off.
# Any other value is an error.
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
pin="$root/third_party/linkcell/PIN"
rev=$(awk '$1 == "linkcell" { print $2 }' "$pin")
url=$(awk '$1 == "url" { print $2 }' "$pin")
header=$(awk '$1 == "path" { print $2 }' "$pin")
target="${1:-}"
# Reject a typo before the fetch. Empty and thread are the only values.
case "${RGPOT_LINKCELL_SANITIZE:-}" in
  "")
    ;;
  thread)
    ;;
  *)
    echo "RGPOT_LINKCELL_SANITIZE=${RGPOT_LINKCELL_SANITIZE} is not a known value" >&2
    echo "known values are an empty string and thread" >&2
    exit 1
    ;;
esac
src="${RUNNER_TEMP:-${TMPDIR:-/tmp}}/linkcell-$rev"

if [ ! -f "$src/Cargo.toml" ]; then
  bash "$root/ci/gha/fetch-pinned.sh" "$src" "$url" "$rev"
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

# thread instruments the cdylib the sanitized process dlopens.
# --target keeps those rustflags off the build script.
# -Zexternal-clangrt skips the runtime rustc would link.
# -fsanitize=thread leaves __tsan_* undefined, so the loader binds
# them to the runtime already linked into the interpreter.
# A set LINKCELL_OPENMP is left as the caller wrote it.
# Unset, OpenMP is turned off and the cdylib does not link libgomp.
cargo_std=()
if [ "${RGPOT_LINKCELL_SANITIZE:-}" = "thread" ]; then
  if [ -z "${LINKCELL_OPENMP+x}" ]; then
    export LINKCELL_OPENMP=0
  fi
  linker="${CC:-clang}"
  host="$("${RUSTC:-rustc}" -vV | awk '/^host:/ { print $2; exit }')"
  if [ -z "${host}" ]; then
    echo "RGPOT_LINKCELL_SANITIZE=thread: rustc did not report a host" >&2
    exit 1
  fi
  if [ -z "${target}" ]; then
    target="${host}"
  fi
  tsan_flags="-Zsanitizer=thread -Zexternal-clangrt -C linker=${linker} -C link-arg=-fsanitize=thread"
  if [ -n "${RUSTFLAGS:-}" ]; then
    export RUSTFLAGS="${RUSTFLAGS} ${tsan_flags}"
  else
    export RUSTFLAGS="${tsan_flags}"
  fi
  cargo_std=("-Zbuild-std=std,panic_abort")
fi

# Bash 3.2 treats "${cargo_std[@]}" as unbound when the array is empty.
# The + form is the one rgpot_reduced_build.sh uses for an empty array.
if [ -n "$target" ]; then
  cargo build --manifest-path "$src/Cargo.toml" --release --locked --lib \
    --target "$target" ${cargo_std[@]+"${cargo_std[@]}"}
  out="$src/target/$target/release"
else
  cargo build --manifest-path "$src/Cargo.toml" --release --locked --lib \
    ${cargo_std[@]+"${cargo_std[@]}"}
  out="$src/target/release"
fi

case "${target:-$(uname -s)}" in
  *windows* | MINGW* | MSYS* | CYGWIN*) lib="$out/linkcell.dll" ;;
  *darwin* | Darwin) lib="$out/liblinkcell.dylib" ;;
  *) lib="$out/liblinkcell.so" ;;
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
echo "linkcell $rev: $lib"
if [ -n "${GITHUB_ENV:-}" ]; then
  echo "RGPOT_LINKCELL_LIBRARY=$lib" >> "$GITHUB_ENV"
fi
