#!/bin/bash
# MIT License
# Copyright 2023--present rgpot developers
# Run the C++ tests that put every OpenMP region of librgpot which can
# take a team on several threads, under ThreadSanitizer.
# tests/python uses small systems, so most of those regions stay on one
# thread there. The six programs below were chosen by counting the regions
# that start a team: leaving one of them out loses at least one region.
# with_long_range is on because rgpot::lr has regions of its own and the
# reduced Python build does not compile it.
# Source or run this after rgpot_reduced_build.sh, which writes the native
# file and builds linkcell and minimage. CC, CXX and the sanitizer flags
# come from the caller, as do OMP_NUM_THREADS and OMP_TOOL_LIBRARIES.
set -euo pipefail

ROOT="${ROOT:-${GITHUB_WORKSPACE:-$(pwd)}}"
BUILD=/tmp/rgpot-tsan-native
TESTS=(
  stillinger_weber_pot_test
  long_range_slanted_test
  batch_spread_test
  neighbour_list_test
  lr_phys_test
  thread_team_test
)

if [ -z "${OMP_TOOL_LIBRARIES:-}" ]; then
  echo "OMP_TOOL_LIBRARIES is not set, so ThreadSanitizer would not know OpenMP's barriers" >&2
  exit 1
fi

cd "${ROOT}"
bash ci/gha/apt-install.sh catch2
rm -rf "${BUILD}"
meson setup "${BUILD}" \
  --native-file /tmp/rgpot-native.ini \
  -Dwith_tests=true \
  -Dwith_long_range=true \
  -Dwith_fortran_pots=enabled \
  -Dwith_python=false \
  -Dwith_metatomic=false \
  -Dwith_rpc=false \
  -Dwith_examples=false \
  -Dwith_dftd3=false \
  -Dwith_dftd4=false \
  -Dwith_expr=false \
  -Dwith_xckernel=false \
  -Dwith_cache=false \
  -Dwith_eigen=false \
  -Dwith_xtb=false \
  -Dwith_tblite=false \
  --buildtype=release \
  -Db_sanitize=thread -Db_lundef=false
meson compile -C "${BUILD}" "${TESTS[@]}"

# Every program runs, so one log names all the races. The timeout ends a
# deadlock.
failed=()
for name in "${TESTS[@]}"; do
  echo "== ${name}"
  start="${SECONDS}"
  log="/tmp/${name}.log"
  status=0
  ARCHER_OPTIONS=verbose=1 \
    TSAN_OPTIONS="halt_on_error=0 exitcode=66 allocator_may_return_null=1 suppressions=${ROOT}/CppCore/tests/tsan.supp" \
    timeout 1200 "${BUILD}/CppCore/${name}" > "${log}" 2>&1 || status=$?
  races="$(grep -ac 'WARNING: ThreadSanitizer' "${log}" || true)"
  echo "${name}: exit ${status}, ${races} ThreadSanitizer reports, $((SECONDS - start)) s"
  if ! grep -aq 'Archer detected OpenMP application with TSan' "${log}"; then
    echo "${name}: Archer did not load" >&2
    status=1
  fi
  if [ "${status}" -ne 0 ]; then
    cat "${log}"
    failed+=("${name}")
  fi
done
if [ "${#failed[@]}" -ne 0 ]; then
  echo "failed under ThreadSanitizer: ${failed[*]}" >&2
  exit 1
fi
