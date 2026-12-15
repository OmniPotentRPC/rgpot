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

for tool in ar objdump python3; do
  if ! command -v "${tool}" >/dev/null 2>&1; then
    echo "${tool} is required for the rgpot-pair contraction check" >&2
    exit 1
  fi
done

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

# Read out_dir straight from cargo's build-script-executed message for
# this build. That covers both rgpot-pair-<hash>/out (older cargo) and
# rgpot-pair/<hash>/out (newer cargo), honours CARGO_TARGET_DIR,
# CARGO_BUILD_TARGET and CARGO_BUILD_BUILD_DIR (including symlinks),
# and cannot pick a stale archive from another toolchain or target.
cargo build --locked --release -p rgpot-pair \
  --message-format=json-render-diagnostics >"$tmp/cargo.json"

out_dir="$(
  python3 - "$tmp/cargo.json" <<'PY'
import json
import sys

out_dirs = []
with open(sys.argv[1], encoding="utf-8") as fh:
    for line in fh:
        line = line.strip()
        if not line:
            continue
        msg = json.loads(line)
        if msg.get("reason") != "build-script-executed":
            continue
        libs = msg.get("linked_libs") or []
        if any(
            lib == "rgpot_cluster_kernels" or lib.endswith("=rgpot_cluster_kernels")
            for lib in libs
        ):
            out_dir = msg.get("out_dir")
            if out_dir:
                out_dirs.append(out_dir)

if len(out_dirs) != 1:
    sys.stderr.write(
        f"expected one rgpot_cluster_kernels build-script out_dir, found {len(out_dirs)}\n"
    )
    sys.exit(1)

print(out_dirs[0])
PY
)"

lib="${out_dir}/librgpot_cluster_kernels.a"
if [[ ! -f "${lib}" ]]; then
  echo "librgpot_cluster_kernels.a was not produced at ${lib}" >&2
  exit 1
fi
lib="$(realpath -- "${lib}")"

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
if ! grep -Eq '^[0-9a-fA-F]+[[:space:]]+<gupta_avx2(\.[^>]+)?>:' "$tmp/gupta.dis"; then
  echo "expected gupta_avx2 symbol in ${objs[0]} disassembly" >&2
  exit 1
fi

set +e
count="$(grep -Ec '[[:space:]]vf(madd|msub|nmadd|nmsub)' "$tmp/gupta.dis")"
grep_rc=$?
set -e
if [[ "${grep_rc}" -gt 1 ]]; then
  echo "grep failed while inspecting ${objs[0]} disassembly" >&2
  exit 1
fi

echo "gupta fused multiply-add count: ${count} (${lib})"
if [[ "${count}" != "0" ]]; then
  echo "contraction is on in the cargo release build of rgpot-pair" >&2
  exit 1
fi
