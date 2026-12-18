#!/usr/bin/env bash
set -euo pipefail

# Each cibuildwheel container or macOS runner has its own staging directory.
# Meson consumes these two paths in each Python build inside that runner.
destination=/tmp/rgpot-wheel-neighbours
mkdir -p "$destination"
unset CARGO_TARGET_DIR
for library in linkcell minimage; do
    export GITHUB_ENV="$destination/$library.env"
    : > "$GITHUB_ENV"
    bash "$(dirname "$0")/build-$library.sh"
    IFS='=' read -r variable file < "$GITHUB_ENV"
    test "$variable" = "RGPOT_$(printf '%s' "$library" | tr '[:lower:]' '[:upper:]')_LIBRARY"
    cp "$file" "$destination/"
done
