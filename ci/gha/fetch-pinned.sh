#!/usr/bin/env bash
# MIT License
# Copyright 2023--present rgpot developers
# Checks out one commit of a repository into DIR, without its history. A
# server that refuses or drops the request is asked again, five times in all,
# with a longer pause each time.
# Usage: ci/gha/fetch-pinned.sh DIR URL COMMIT
# Needs git.
set -euo pipefail
if [ "$#" -ne 3 ]; then
  echo "usage: fetch-pinned.sh DIR URL COMMIT" >&2
  exit 2
fi
dir="$1"
url="$2"
commit="$3"

mkdir -p "$dir"
git -C "$dir" init --quiet
for attempt in 1 2 3 4 5; do
  if git -C "$dir" fetch --quiet --depth 1 "$url" "$commit"; then
    git -C "$dir" checkout --quiet FETCH_HEAD
    exit 0
  fi
  echo "git fetch of $commit from $url failed (attempt $attempt)" >&2
  if [ "$attempt" -lt 5 ]; then
    sleep $((attempt * 8))
  fi
done
exit 1
