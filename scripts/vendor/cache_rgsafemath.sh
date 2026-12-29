#!/usr/bin/env bash
# MIT License
# Copyright 2023--present rgpot developers
# Prepare an extracted Meson cache entry without shipping the Git checkout.
set -euo pipefail

cache=${1:?Supply a Meson package cache directory}
mkdir -p "$cache"
cache=$(cd "$cache" && pwd)
cd "$(dirname "$0")/../.."
pin=subprojects/rgsafemath.wrap
src=subprojects/rgsafemath
revision=$(awk '$1 == "revision" && $2 == "=" {print $3}' "$pin")
[[ $revision =~ ^[a-f0-9]{40}$ ]] || exit 1
if [[ -e "$cache/rgsafemath" ]]; then
    echo "Use a fresh cache entry. $cache/rgsafemath already exists." >&2
    exit 1
fi

meson subprojects download rgsafemath
if [[ $(git -C "$src" rev-parse HEAD) != "$revision" ]]; then
    echo "The rgsafemath checkout differs from $pin." >&2
    exit 1
fi
git -C "$src" diff --quiet --cached "$revision" --
git -C "$src" checkout-index --all --prefix="$cache/rgsafemath/"
test -s "$cache/rgsafemath/meson.build"
test ! -e "$cache/rgsafemath/.git"
