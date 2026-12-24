#!/bin/bash
# MIT License
# Copyright 2023--present rgpot developers
# RGPOT_LINKCELL_SANITIZE=thread asks the linkcell build for sanitizer
# flags. Empty, the default, leaves that command unchanged.
set -euo pipefail

root="$(cd "$(dirname "$0")/../.." && pwd)"
build="${root}/ci/gha/build-linkcell.sh"
reduced="${root}/.github/scripts/rgpot_reduced_build.sh"
work="$(mktemp -d)"
trap 'rm -rf "${work}"' EXIT

pin="${root}/third_party/linkcell/PIN"
rev="$(awk '$1 == "linkcell" { print $2 }' "${pin}")"
header="$(awk '$1 == "path" { print $2 }' "${pin}")"
src="${work}/linkcell-${rev}"
mkdir -p "${src}/$(dirname "${header}")"
: > "${src}/Cargo.toml"
cp "${root}/third_party/linkcell/linkcell.h" "${src}/${header}"

mkdir -p "${work}/bin"
cat > "${work}/bin/git" << 'EOF'
#!/bin/bash
echo "git should not run: $*" >&2
exit 99
EOF
cat > "${work}/bin/rustc" << 'EOF'
#!/bin/bash
if [ "${1:-}" = "-vV" ]; then
  printf 'host: x86_64-unknown-linux-gnu\n'
  exit 0
fi
echo "unexpected rustc: $*" >&2
exit 1
EOF
cat > "${work}/bin/cargo" << 'EOF'
#!/bin/bash
set -eu
printf '%s\n' "$*" >> "${CARGO_LOG:?}"
{
  if [ -n "${RUSTFLAGS+x}" ]; then
    printf 'RUSTFLAGS=%s\n' "${RUSTFLAGS}"
  else
    printf 'RUSTFLAGS_UNSET\n'
  fi
  if [ -n "${LINKCELL_OPENMP+x}" ]; then
    printf 'LINKCELL_OPENMP=%s\n' "${LINKCELL_OPENMP}"
  else
    printf 'LINKCELL_OPENMP_UNSET\n'
  fi
  if [ -n "${CC+x}" ]; then
    printf 'CC=%s\n' "${CC}"
  else
    printf 'CC_UNSET\n'
  fi
} > "${CARGO_ENV:?}"
manifest=""
tgt=""
prev=""
for arg in "$@"; do
  if [ "${prev}" = "--manifest-path" ]; then
    manifest="${arg}"
  fi
  if [ "${prev}" = "--target" ]; then
    tgt="${arg}"
  fi
  prev="${arg}"
done
tree="$(dirname "${manifest}")"
if [ -n "${tgt}" ]; then
  out="${tree}/target/${tgt}/release"
else
  out="${tree}/target/release"
fi
mkdir -p "${out}"
: > "${out}/liblinkcell.so"
EOF
chmod +x "${work}/bin/git" "${work}/bin/rustc" "${work}/bin/cargo"

fail() {
  printf 'FAIL: %s\n' "$*" >&2
  if [ -f "${CARGO_LOG}" ]; then
    printf 'cargo args:\n' >&2
    cat "${CARGO_LOG}" >&2
  fi
  if [ -f "${CARGO_ENV}" ]; then
    printf 'cargo environment:\n' >&2
    cat "${CARGO_ENV}" >&2
  fi
  exit 1
}

# Is the pattern in the text? A pipe from printf would not do: grep -q
# leaves at the first match, printf gets SIGPIPE at the next line, and
# pipefail then counts a found text as missing.
has() {
  grep -q -- "$1" <<< "$2"
}

assert_args() {
  local want="$1"
  local got
  got="$(cat "${CARGO_LOG}")"
  if [ "${got}" != "${want}" ]; then
    fail "cargo args are [${got}], wanted [${want}]"
  fi
}

assert_env_line() {
  local want="$1"
  if ! grep -qx -F "${want}" "${CARGO_ENV}"; then
    fail "missing env line [${want}]"
  fi
}

export PATH="${work}/bin:${PATH}"
export RUNNER_TEMP="${work}"
export RUSTC="${work}/bin/rustc"
export CARGO_LOG="${work}/cargo.log"
export CARGO_ENV="${work}/cargo.env"
unset GITHUB_ENV
: > "${CARGO_LOG}"
: > "${CARGO_ENV}"

plain="build --manifest-path ${src}/Cargo.toml --release --locked --lib"
thread_args="${plain} --target x86_64-unknown-linux-gnu -Zbuild-std=std,panic_abort"
thread_flags="-Zsanitizer=thread -Zexternal-clangrt -C linker=clang -C link-arg=-fsanitize=thread"

run_lc() {
  : > "${CARGO_LOG}"
  : > "${CARGO_ENV}"
  bash "${build}"
}

# An unknown value fails before git or cargo.
unset RGPOT_LINKCELL_SANITIZE
export RGPOT_LINKCELL_SANITIZE=nope
set +e
unknown="$(bash "${build}" 2>&1)"
unknown_status=$?
set -e
if [ "${unknown_status}" -eq 0 ]; then
  fail "an unknown RGPOT_LINKCELL_SANITIZE succeeded"
fi
if ! has 'RGPOT_LINKCELL_SANITIZE=nope is not a known value' "${unknown}"; then
  fail "the unknown value was not named: ${unknown}"
fi
if ! has 'known values are an empty string and thread' "${unknown}"; then
  fail "the known values were not named: ${unknown}"
fi
if has 'git should not run' "${unknown}"; then
  fail "an unknown value fetched linkcell"
fi

# The default command is the release build, and a caller RUSTFLAGS is kept.
unset RGPOT_LINKCELL_SANITIZE
unset LINKCELL_OPENMP
unset CC
unset CXX
export RUSTFLAGS='-C debuginfo=2'
run_lc
assert_args "${plain}"
assert_env_line 'RUSTFLAGS=-C debuginfo=2'
assert_env_line 'LINKCELL_OPENMP_UNSET'
assert_env_line 'CC_UNSET'

unset RUSTFLAGS
run_lc
assert_args "${plain}"
assert_env_line 'RUSTFLAGS_UNSET'
assert_env_line 'LINKCELL_OPENMP_UNSET'

# thread adds the sanitizer flags and turns OpenMP off.
export RGPOT_LINKCELL_SANITIZE=thread
run_lc
assert_args "${thread_args}"
assert_env_line "RUSTFLAGS=${thread_flags}"
assert_env_line 'LINKCELL_OPENMP=0'
assert_env_line 'CC_UNSET'

# A chosen compiler, a caller rustflag, and a set LINKCELL_OPENMP stay.
export CC=clang-21
export RUSTFLAGS='-C debuginfo=2'
export LINKCELL_OPENMP=1
run_lc
assert_args "${thread_args}"
assert_env_line "RUSTFLAGS=-C debuginfo=2 ${thread_flags/-C linker=clang/-C linker=clang-21}"
assert_env_line 'LINKCELL_OPENMP=1'
assert_env_line 'CC=clang-21'

# A set but empty LINKCELL_OPENMP is the caller's choice, not forced to 0.
export LINKCELL_OPENMP=
unset RUSTFLAGS
unset CC
run_lc
assert_env_line 'LINKCELL_OPENMP='
assert_env_line "RUSTFLAGS=${thread_flags}"

# The reduced build still strips caller sanitizer flags.
# thread is forwarded. An unknown value fails.
stub="${work}/build-linkcell.sh"
report="${work}/seen.env"
lib="${work}/liblinkcell.so"
cat > "${stub}" << EOF
#!/bin/bash
: > '${lib}'
: > '${report}'
if [ -r /proc/self/environ ]; then
  while IFS= read -r -d '' entry || [ -n "\${entry}" ]; do
    name="\${entry%%=*}"
    case "\${name}" in
      CC|CFLAGS|CXXFLAGS|RUSTFLAGS|LINKCELL_OPENMP|RGPOT_LINKCELL_SANITIZE)
        printf '%s=%s\n' "\${name}" "\${entry#*=}" >> '${report}'
        ;;
    esac
  done < /proc/self/environ
fi
printf 'linkcell stub: %s\n' '${lib}'
EOF
chmod +x "${stub}"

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

export RGPOT_REDUCED_BUILD_FUNCTIONS_ONLY=1
# shellcheck disable=SC1090
source "${reduced}"

run_reduced() {
  : > "${report}"
  unset RGPOT_LINKCELL_LIBRARY
  ensure_runtime_library linkcell "${stub}" RGPOT_LINKCELL_LIBRARY
}

unset RGPOT_LINKCELL_SANITIZE
unset RGPOT_RUNTIME_CC
unset RGPOT_RUNTIME_CXX
unset LINKCELL_OPENMP
export CC=clang
export CFLAGS='-fsanitize=thread'
export CXXFLAGS='-fsanitize=thread'
export RUSTFLAGS='-Zsanitizer=thread'
run_reduced
assert_absent CC
assert_absent CFLAGS
assert_absent CXXFLAGS
assert_absent RUSTFLAGS
assert_absent RGPOT_LINKCELL_SANITIZE
if [ "${CC}" != clang ]; then
  fail "caller CC changed to [${CC}]"
fi

export RGPOT_LINKCELL_SANITIZE=thread
export RGPOT_RUNTIME_CC=clang-21
export CC=clang
export CFLAGS='-fsanitize=thread'
export RUSTFLAGS='-Zsanitizer=thread'
run_reduced
assert_exact CC clang-21
assert_exact RGPOT_LINKCELL_SANITIZE thread
assert_absent CFLAGS
assert_absent RUSTFLAGS
if [ "${CC}" != clang ]; then
  fail "caller CC changed to [${CC}]"
fi

set +e
(
  export RGPOT_LINKCELL_SANITIZE=nope
  unset RGPOT_LINKCELL_LIBRARY
  ensure_runtime_library linkcell "${stub}" RGPOT_LINKCELL_LIBRARY
)
reduced_status=$?
set -e
if [ "${reduced_status}" -eq 0 ]; then
  fail "the reduced build accepted an unknown RGPOT_LINKCELL_SANITIZE"
fi

workflow="${root}/.github/workflows/py-tsan.yml"
caller="${root}/.github/workflows/py-ci.yml"
if ! grep -q 'linkcell-sanitize:' "${workflow}"; then
  fail "py-tsan.yml has no linkcell-sanitize input"
fi
if ! grep -q 'default: ""' < <(grep -A12 -E '^[[:space:]]+linkcell-sanitize:' "${workflow}"); then
  fail "linkcell-sanitize does not default to empty"
fi
if ! grep -q 'linkcell-sanitize: thread' "${caller}"; then
  fail "the rgpot ThreadSanitizer caller does not set linkcell-sanitize to thread"
fi
if ! grep -F -q 'RGPOT_LINKCELL_SANITIZE:' "${workflow}"; then
  fail "the job does not export RGPOT_LINKCELL_SANITIZE"
fi
if ! grep -F -q 'inputs.linkcell-sanitize' "${workflow}"; then
  fail "the job does not read linkcell-sanitize"
fi
if ! grep -q -- '-e RGPOT_LINKCELL_SANITIZE' "${workflow}"; then
  fail "the container does not receive RGPOT_LINKCELL_SANITIZE"
fi
if ! grep -q 'halt_on_error=1' "${workflow}"; then
  fail "halt_on_error is not 1"
fi
if grep -q 'continue-on-error' "${workflow}"; then
  fail "the workflow sets continue-on-error"
fi
if ! grep -q 'apt.llvm.org' "${workflow}"; then
  fail "a mismatched clang is not installed from apt.llvm.org"
fi
if ! grep -q -- '-Zsanitizer=thread' "${build}"; then
  fail "the linkcell build does not pass -Zsanitizer=thread"
fi
if ! grep -q -- '-Zbuild-std=std,panic_abort' "${build}"; then
  fail "the linkcell build does not pass -Zbuild-std=std,panic_abort"
fi
if ! grep -q -- '-Zexternal-clangrt' "${build}"; then
  fail "the linkcell build does not pass -Zexternal-clangrt"
fi
if grep -q -- '-shared-libsan' "${build}"; then
  fail "the linkcell build passes -shared-libsan"
fi
if ! grep -q 'cargo_std\[@\]+' "${build}"; then
  fail "the linkcell build expands an empty cargo_std array unsafely"
fi
if has '-shared-libsan' "${thread_flags}"; then
  fail "the expected thread flags include -shared-libsan"
fi

printf 'ok\n'
