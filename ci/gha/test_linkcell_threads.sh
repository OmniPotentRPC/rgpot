#!/bin/bash
# MIT License
# Copyright 2023--present rgpot developers
# The loader turns RGPOT_LINKCELL_THREADS into one integer, and the
# ThreadSanitizer workflow passes that integer into the test container.
set -euo pipefail

root="$(cd "$(dirname "$0")/../.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "${work}"' EXIT

fail() {
  printf 'FAIL: %s\n' "$*" >&2
  exit 1
}

cat > "${work}/main.cc" << 'EOF'
#include "rgpot/nlist/LinkcellClient.hpp"

#include <iostream>
#include <string>

namespace {

int fail(const char *msg) {
  std::cerr << msg << '\n';
  return 1;
}

} // namespace

int main() {
  using rgpot::nlist::detail::parseLinkcellThreads;
  std::string why;
  auto width = parseLinkcellThreads(nullptr, why);
  if (width.has_value() || !why.empty()) {
    return fail("null");
  }
  width = parseLinkcellThreads("", why);
  if (width.has_value() || !why.empty()) {
    return fail("empty");
  }
  width = parseLinkcellThreads(" \t\n", why);
  if (width.has_value() || !why.empty()) {
    return fail("blank");
  }
  width = parseLinkcellThreads("1", why);
  if (!width.has_value() || *width != 1 || !why.empty()) {
    return fail("one");
  }
  width = parseLinkcellThreads("  -3 ", why);
  if (!width.has_value() || *width != -3 || !why.empty()) {
    return fail("negative");
  }
  width = parseLinkcellThreads("0", why);
  if (!width.has_value() || *width != 0 || !why.empty()) {
    return fail("zero");
  }
  width = parseLinkcellThreads("+2", why);
  if (!width.has_value() || *width != 2 || !why.empty()) {
    return fail("plus");
  }
  width = parseLinkcellThreads("1x", why);
  if (width.has_value() || why.empty()) {
    return fail("junk");
  }
  width = parseLinkcellThreads("999999999999", why);
  if (width.has_value() || why.empty()) {
    return fail("wide");
  }
  width = parseLinkcellThreads("-", why);
  if (width.has_value() || why.empty()) {
    return fail("sign");
  }
  std::cout << "ok\n";
  return 0;
}
EOF

if ! g++ -std=c++20 -Wall -Wextra -Werror \
  -I "${root}/CppCore" -I "${root}/third_party/linkcell" \
  -o "${work}/parse" "${work}/main.cc"; then
  fail "the thread-width parser did not compile"
fi
if ! "${work}/parse" > "${work}/parse.out"; then
  cat "${work}/parse.out" >&2 || true
  fail "the thread-width parser rejected a listed value"
fi
if ! grep -qx ok "${work}/parse.out"; then
  fail "the parser did not print ok"
fi

loader="${root}/CppCore/rgpot/nlist/LinkcellClient.cc"
if ! grep -q 'parseLinkcellThreads' "${loader}"; then
  fail "the loader does not parse RGPOT_LINKCELL_THREADS"
fi
if ! grep -q 'lc_set_threads' "${loader}"; then
  fail "the loader does not call lc_set_threads"
fi

workflow="${root}/.github/workflows/py-tsan.yml"
if ! grep -q 'linkcell-threads:' "${workflow}"; then
  fail "py-tsan.yml has no linkcell-threads input"
fi
if ! grep -q 'default: ""' < <(grep -A12 'linkcell-threads:' "${workflow}"); then
  fail "linkcell-threads does not default to blank"
fi
caller="${root}/.github/workflows/py-ci.yml"
if ! grep -q 'linkcell-threads: "1"' "${caller}"; then
  fail "the rgpot ThreadSanitizer caller does not set linkcell-threads to 1"
fi
if ! grep -F -q 'RGPOT_LINKCELL_THREADS:' "${workflow}"; then
  fail "the job does not export RGPOT_LINKCELL_THREADS"
fi
if ! grep -F -q 'inputs.linkcell-threads' "${workflow}"; then
  fail "the job does not read linkcell-threads"
fi
if ! grep -q -- '-e RGPOT_LINKCELL_THREADS' "${workflow}"; then
  fail "the container does not receive RGPOT_LINKCELL_THREADS"
fi
if ! grep -q 'halt_on_error=1' "${workflow}"; then
  fail "halt_on_error is not 1"
fi
if grep -q 'continue-on-error' "${workflow}"; then
  fail "the workflow sets continue-on-error"
fi

echo ok
