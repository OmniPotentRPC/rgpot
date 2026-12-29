#!/usr/bin/env bash
# MIT License
# Copyright 2023--present rgpot developers
#
# Stage both checked headers for an offline CMake build. Point
# FETCHCONTENT_SOURCE_DIR_RGPOT_SCALAR at the directory supplied here.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
pin="$root/subprojects/rgsafemath.wrap"
revision=$(awk '/^revision = / {print $3}' "$pin")
include=${1:?Supply the destination include directory}
mkdir -p "$include"
fetch_header() {
    local key=$1 name=$2 hash
    hash=$(awk -v key="${key}_header_sha256" '$2 == key {print $4}' "$pin")
    curl -fsSL "https://raw.githubusercontent.com/OmniPotentRPC/rgsafemath/$revision/include/$name" |
        python3 -c '
from hashlib import sha256
from pathlib import Path
import sys
header = sys.stdin.buffer.read()
if sha256(header).hexdigest() != sys.argv[1]:
    raise SystemExit(f"{sys.argv[2]} checksum mismatch")
Path(sys.argv[2]).write_bytes(header)
' "$hash" "$include/$name"
}
fetch_header scalar rgsafemath_scalar.hpp
fetch_header exp rgsafemath_exp.h
