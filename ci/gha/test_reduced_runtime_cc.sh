#!/bin/bash
# MIT License
# Copyright 2023--present rgpot developers
# ensure_runtime_library must not hand the caller's compiler or sanitizer
# flags to the runtime-library build. A stub stands in for build-linkcell.sh.
set -euo pipefail

root="$(cd "$(dirname "$0")/../.." && pwd)"
build="${root}/.github/scripts/rgpot_reduced_build.sh"
work="$(mktemp -d)"
trap 'rm -rf "${work}"' EXIT

mkdir -p "${work}/bin"
cat > "${work}/bin/cargo" << 'EOF'
#!/bin/sh
exit 0
EOF
chmod +x "${work}/bin/cargo"

lib="${work}/liblinkcell.so"
stub="${work}/build-linkcell.sh"
report="${work}/seen.env"
cat > "${stub}" << EOF
#!/bin/bash
: > '${lib}'
: > '${report}'
if [ -r /proc/self/environ ]; then
  while IFS= read -r -d '' entry || [ -n "\${entry}" ]; do
    name="\${entry%%=*}"
    case "\${name}" in
      CC|CXX|CPP|CFLAGS|CXXFLAGS|LDFLAGS|RUSTFLAGS|LINKCELL_OPENMP|\\
      TARGET_CC|TARGET_CXX|TARGET_CPP|\\
      HOST_CC|HOST_CXX|HOST_CPP|\\
      HOST_CFLAGS|TARGET_CFLAGS|CFLAGS_*|\\
      CARGO_ENCODED_RUSTFLAGS|\\
      CC_*|CXX_*|CPP_*)
        printf '%s=%s\n' "\${name}" "\${entry#*=}" >> '${report}'
        ;;
    esac
  done < /proc/self/environ
fi
printf 'linkcell stub: %s\n' '${lib}'
EOF
chmod +x "${stub}"

fail() {
  printf 'FAIL: %s\n' "$*" >&2
  if [ -f "${report}" ]; then
    printf 'stub environment:\n' >&2
    cat "${report}" >&2
  fi
  exit 1
}

assert_absent() {
  local key="$1"
  if grep -q "^${key}=" "${report}"; then
    fail "${key} reached the runtime build"
  fi
}

assert_exact() {
  local key="$1"
  local want="$2"
  local got
  got="$(awk -F= -v key="${key}" '$1 == key { print substr($0, index($0, "=") + 1) }' "${report}")"
  if [ "${got}" != "${want}" ]; then
    fail "${key} is [${got}], wanted [${want}]"
  fi
}

run_build() {
  : > "${report}"
  unset RGPOT_LINKCELL_LIBRARY
  ensure_runtime_library linkcell "${stub}" RGPOT_LINKCELL_LIBRARY
}

export PATH="${work}/bin:${PATH}"
export RGPOT_REDUCED_BUILD_FUNCTIONS_ONLY=1
export STUB_REPORT="${report}"
# shellcheck disable=SC1090
source "${build}"

# Inherited clang and the sanitizer flags stay out of the runtime build.
# The caller keeps CC for the rgpot compile that follows.
export CC=clang
export CXX=clang++
export CPP=cpp
export CFLAGS='-fsanitize=thread'
export CXXFLAGS='-fsanitize=thread'
export TARGET_CC=clang
export TARGET_CXX=clang++
export HOST_CC=clang
export HOST_CXX=clang++
export CC_x86_64_unknown_linux_gnu=clang
export CXX_x86_64_unknown_linux_gnu=clang++
export HOST_CFLAGS='-Ikeep'
export TARGET_CFLAGS='-Ikeep-target'
export CFLAGS_x86_64_unknown_linux_gnu='-Ikeep-triple'
export CARGO_ENCODED_RUSTFLAGS='keep-rustflags'
unset RGPOT_RUNTIME_CC
unset RGPOT_RUNTIME_CXX
unset LINKCELL_OPENMP
run_build
assert_absent CC
assert_absent CXX
assert_absent CPP
assert_absent CFLAGS
assert_absent CXXFLAGS
assert_absent TARGET_CC
assert_absent TARGET_CXX
assert_absent HOST_CC
assert_absent HOST_CXX
assert_absent CC_x86_64_unknown_linux_gnu
assert_absent CXX_x86_64_unknown_linux_gnu
assert_absent LINKCELL_OPENMP
assert_exact HOST_CFLAGS '-Ikeep'
assert_exact TARGET_CFLAGS '-Ikeep-target'
assert_exact CFLAGS_x86_64_unknown_linux_gnu '-Ikeep-triple'
assert_exact CARGO_ENCODED_RUSTFLAGS 'keep-rustflags'
if [ "${CC}" != clang ]; then
  fail "caller CC changed to [${CC}]"
fi

# A set but empty runtime compiler is the same as unset.
# The caller variable stays empty. The stub must not see CC= or CXX=.
export RGPOT_RUNTIME_CC=
export RGPOT_RUNTIME_CXX=
export CC=clang
export CXX=clang++
export CFLAGS='-fsanitize=thread'
run_build
assert_absent CC
assert_absent CXX
assert_absent CFLAGS
if [ "${CC}" != clang ]; then
  fail "caller CC changed to [${CC}]"
fi
if [ "${CXX}" != clang++ ]; then
  fail "caller CXX changed to [${CXX}]"
fi
if [ "${RGPOT_RUNTIME_CC+x}" != x ] || [ -n "${RGPOT_RUNTIME_CC}" ]; then
  fail "RGPOT_RUNTIME_CC was not left set and empty"
fi
if [ "${RGPOT_RUNTIME_CXX+x}" != x ] || [ -n "${RGPOT_RUNTIME_CXX}" ]; then
  fail "RGPOT_RUNTIME_CXX was not left set and empty"
fi

# A chosen runtime compiler is the only compiler the stub sees.
export RGPOT_RUNTIME_CC=foo
export CC=clang
export CFLAGS='-fsanitize=thread'
run_build
assert_exact CC foo
assert_absent CXX
assert_absent CFLAGS
if [ "${CC}" != clang ]; then
  fail "caller CC changed to [${CC}]"
fi

export RGPOT_RUNTIME_CXX=bar
export LINKCELL_OPENMP=0
run_build
assert_exact CC foo
assert_exact CXX bar
assert_exact LINKCELL_OPENMP 0
assert_absent CFLAGS

# A set but empty LINKCELL_OPENMP is passed through as it is, also
# when the caller did not export it.
unset LINKCELL_OPENMP
LINKCELL_OPENMP=
run_build
if ! grep -qx 'LINKCELL_OPENMP=' "${report}"; then
  fail "an empty LINKCELL_OPENMP did not reach the runtime build"
fi
unset LINKCELL_OPENMP

# Without python the names come from /proc/self/environ and compgen.
# A CC exported after the shell started is only in compgen.
nopy="${work}/nopy"
mkdir -p "${nopy}"
for tool in bash env awk; do
  ln -s "$(command -v "${tool}")" "${nopy}/${tool}"
done
ln -s "${work}/bin/cargo" "${nopy}/cargo"
# shellcheck disable=SC2016
env -i PATH="${nopy}" HOME="${work}" "${nopy}/bash" -c '
set -euo pipefail
export CC=clang
export CXX=clang++
export RGPOT_REDUCED_BUILD_FUNCTIONS_ONLY=1
source "$1"
ensure_runtime_library linkcell "$2" RGPOT_LINKCELL_LIBRARY
' bash "${build}" "${stub}"
assert_absent CC
assert_absent CXX

# A hyphenated CC_<target> is not a bash name. Inject it and require
# that the runtime build does not see it.
python3 - "${build}" "${stub}" "${lib}" "${report}" "${work}/bin" << 'PY'
import os
import subprocess
import sys

build, stub, lib, report, bindir = sys.argv[1:]
env = os.environ.copy()
env["PATH"] = bindir + os.pathsep + env.get("PATH", "")
env["RGPOT_REDUCED_BUILD_FUNCTIONS_ONLY"] = "1"
env["CC"] = "clang"
env["CFLAGS"] = "-fsanitize=thread"
env["CC_x86_64-unknown-linux-gnu"] = "clang-hyphen"
env["CFLAGS_x86_64-unknown-linux-gnu"] = "-Ikeep-dash"
env["RGPOT_RUNTIME_CC"] = ""
env["RGPOT_RUNTIME_CXX"] = ""
env.pop("RGPOT_LINKCELL_LIBRARY", None)
env.pop("LINKCELL_OPENMP", None)
code = """
set -euo pipefail
source "$1"
unset RGPOT_LINKCELL_LIBRARY
ensure_runtime_library linkcell "$2" RGPOT_LINKCELL_LIBRARY
"""
subprocess.run(["bash", "-c", code, "bash", build, stub], env=env, check=True)
PY
assert_absent 'CC_x86_64-unknown-linux-gnu'
assert_absent CC
assert_absent CXX
assert_absent CFLAGS
assert_exact 'CFLAGS_x86_64-unknown-linux-gnu' '-Ikeep-dash'

printf 'ok\n'
