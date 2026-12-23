#!/bin/sh
# MIT License
# Copyright 2023--present rgpot developers
# Meson waits until the test's stdout and stderr pipes close.
# A finished program can still leave those pipes open. The suspected
# holder is wineserver. The program writes to two files. This script
# copies each file to its own pipe once wine has returned.
# SIGTERM is the path meson uses, and it keeps both streams.
# SIGINT reaches wine because wine resets the disposition. A plain
# child that keeps SIGINT ignored is not stopped by it.
set -eu
out=
err=
wine_pid=
status=0
copied=0

emit() {
  if [ "$copied" -eq 1 ]; then
    return 0
  fi
  copied=1
  if [ -n "$out" ] && [ -f "$out" ]; then
    cat "$out"
  fi
  if [ -n "$err" ] && [ -f "$err" ]; then
    cat "$err" >&2
  fi
  rm -f "$out" "$err"
}

# shellcheck disable=SC2317
on_signal() {
  sig=$1
  set +e
  if [ -n "$wine_pid" ]; then
    if [ "$sig" -eq 2 ]; then
      kill -INT "$wine_pid" 2>/dev/null
    else
      kill -TERM "$wine_pid" 2>/dev/null
    fi
    # dash prints "Terminated" on this wait. The captured streams are
    # the program's output, so that notice stays off the pipe.
    wait "$wine_pid" 2>/dev/null
  fi
  emit
  # The signal ended the run, so it is the status. The one of the wait
  # depends on the shell: bash returns 255 for a child it has reaped in
  # its SIGCHLD handler.
  exit "$((128 + sig))"
}

trap 'on_signal 15' TERM
trap 'on_signal 2' INT
trap emit EXIT

out=$(mktemp)
err=$(mktemp)
# RGPOT_WINE selects the program. The wine job leaves it unset.
wine_bin=${RGPOT_WINE:-/usr/bin/wine}
set +e
# The background child reads stdin from /dev/null.
"$wine_bin" "$@" >"$out" 2>"$err" &
wine_pid=$!
wait "$wine_pid" 2>/dev/null
status=$?
set -e
emit
exit "$status"
