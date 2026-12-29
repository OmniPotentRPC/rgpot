#!/usr/bin/env bash
# MIT License
# Copyright 2023--present rgpot developers
#
# Stage the pinned C++ header for an offline CMake build. Point
# FETCHCONTENT_SOURCE_DIR_RGPOT_SCALAR at the directory supplied here.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
pin="$root/subprojects/rgsafemath.wrap"
revision=$(awk '/^revision = / {print $3}' "$pin")
hash=$(awk '/^# scalar_header_sha256 = / {print $4}' "$pin")
include=${1:?Supply the destination include directory}
url="https://raw.githubusercontent.com/OmniPotentRPC/rgsafemath/$revision/include/rgsafemath_scalar.hpp"
mkdir -p "$include"
curl -fsSL "$url" | python3 -c '
from hashlib import sha256
from pathlib import Path
import sys
header = sys.stdin.buffer.read()
if sha256(header).hexdigest() != sys.argv[1]:
    raise SystemExit("rgsafemath scalar header checksum mismatch")
(Path(sys.argv[2]) / "rgsafemath_scalar.hpp").write_bytes(header)
' "$hash" "$include"
