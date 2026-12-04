#!/usr/bin/env bash
# Release-build rgpot-pair and fail when the Gupta object contains a
# fused multiply-add. The Morse kernel calls fma() on purpose, so its
# count is not a contraction signal. At -O0 those instructions are not
# formed even with contraction on, so this is a release build.
# cc appends CFLAGS after the build script's -ffp-contract=off. A later
# -ffp-contract=fast turns contraction back on. That override is by
# design. This check guards the default cargo path.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

if [[ "$(uname -s)" != "Linux" || "$(uname -m)" != "x86_64" ]]; then
  echo "rgpot-pair contraction check runs on x86_64 Linux only; skipping"
  exit 0
fi

if ! command -v objdump >/dev/null 2>&1; then
  echo "objdump is required for the rgpot-pair contraction check" >&2
  exit 1
fi

cargo build --locked --release -p rgpot-pair

# CARGO_TARGET_DIR, build.target-dir and CARGO_BUILD_TARGET all move the
# output, so ask cargo for the target directory and search below it.
target_dir="$(
  cargo metadata --locked --format-version 1 --no-deps \
    | sed -n 's/.*"target_directory":"\([^"]*\)".*/\1/p'
)"
if [[ -z "${target_dir}" || ! -d "${target_dir}" ]]; then
  echo "cargo metadata gave no target directory" >&2
  exit 1
fi
# Older cargo writes build script output to rgpot-pair-<hash>/out and
# newer cargo writes it to rgpot-pair/<hash>/out, so match both.
lib="$(
  find "${target_dir}" \
    \( -path '*/release/build/rgpot-pair-*/out/*' \
    -o -path '*/release/build/rgpot-pair/*/out/*' \) \
    -name librgpot_cluster_kernels.a -printf '%T@ %p\n' \
    | sort -n \
    | tail -n 1 \
    | cut -d' ' -f2-
)"
if [[ -z "${lib}" || ! -f "${lib}" ]]; then
  echo "librgpot_cluster_kernels.a was not produced by the release build" >&2
  exit 1
fi
lib="$(realpath -- "${lib}")"

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
(cd "$tmp" && ar x "${lib}")
shopt -s nullglob
objs=("$tmp"/*gupta.o)
if [[ "${#objs[@]}" -ne 1 ]]; then
  echo "expected one gupta object in ${lib}, found ${#objs[@]}" >&2
  exit 1
fi

# Disassemble to a file first so an objdump failure stops the script
# instead of reading as a count of zero.
objdump -d "${objs[0]}" >"$tmp/gupta.dis"
count="$(grep -Ec '[[:space:]]vf(madd|msub|nmadd|nmsub)' "$tmp/gupta.dis" || true)"
echo "gupta fused multiply-add count: ${count} (${lib})"
if [[ "${count}" != "0" ]]; then
  echo "contraction is on in the cargo release build of rgpot-pair" >&2
  exit 1
fi
