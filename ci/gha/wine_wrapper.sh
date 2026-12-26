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
# Catch2 prints its summary and returns. Under wine the process can
# stay up after that line, and meson then kills the wrapper at the
# test timeout. Once the summary is the last line and has been quiet,
# this script stops the other processes in its group and returns the
# summary's result.
# Meson starts this script in its own session. The program and the
# processes it creates stay in this group after they are reparented
# to init. Do not start the program with setsid. That would move it
# out of the group meson signals on timeout.
# meson test --interactive and --gdb skip setsid, and meson setup runs
# this script as the exe_wrapper in meson's own group. When this shell
# does not lead its group, only its descendants are stopped.
set -eu
out=
err=
shell_log=
held=0
wine_pid=
status=0
copied=0
reaped=0
# A whole Catch2 success line. A quoted banner in a longer line is
# not a summary. Trailing whitespace covers a CR from wine.
success_re='^All tests passed \([0-9]+ assertions? in [0-9]+ test cases?\)[[:space:]]*$'

# dash writes "Terminated" to the shell's stderr when a background
# child dies between commands. Hold that stderr until the captured
# streams are copied, so the notice never joins the test's output.
hold_shell_err() {
  shell_log=$(mktemp)
  exec 3>&2
  exec 2>"$shell_log"
  held=1
}

restore_shell_err() {
  if [ "$held" -eq 1 ]; then
    exec 2>&3
    held=0
  fi
}

emit() {
  if [ "$copied" -eq 1 ]; then
    return 0
  fi
  copied=1
  restore_shell_err
  if [ -n "$out" ] && [ -f "$out" ]; then
    cat "$out"
  fi
  if [ -n "$err" ] && [ -f "$err" ]; then
    cat "$err" >&2
  fi
  rm -f "$out" "$err" "$shell_log"
}

# Living members of this process group, other than this shell, in
# $other_pids. Read /proc in the shell. A ps snapshot lists itself,
# and that pid is in this group, so the check would never go quiet.
# stat after the comm's closing paren is: state ppid pgrp ...
# Field splits stay in the function so "$@" for the program is kept.
stat_fields() {
  rest=${1##*)}
  rest=${rest# }
  stat_state=${rest%% *}
  rest=${rest#* }
  stat_ppid=${rest%% *}
  rest=${rest#* }
  stat_pgrp=${rest%% *}
}

collect_others() {
  other_pids=
  line=
  IFS= read -r line < /proc/$$/stat || return 0
  stat_fields "$line"
  pgid=$stat_pgrp
  [ -n "$pgid" ] || return 0
  if [ "$pgid" != "$$" ]; then
    collect_descendants
    return 0
  fi
  for dir in /proc/[0-9]*; do
    pid=${dir#/proc/}
    if [ "$pid" = "$$" ] || [ ! -r "$dir/stat" ]; then
      continue
    fi
    IFS= read -r line < "$dir/stat" || continue
    stat_fields "$line"
    if [ "$stat_pgrp" != "$pgid" ] || [ "$stat_state" = "Z" ]; then
      continue
    fi
    other_pids="$other_pids $pid"
  done
}

# Living descendants of this shell in $other_pids. The group also
# holds meson, or the shell that started it, so it is not signalled.
# A process already reparented to init is not found here.
collect_descendants() {
  tree=" $$ "
  grew=1
  while [ "$grew" -eq 1 ]; do
    grew=0
    for dir in /proc/[0-9]*; do
      pid=${dir#/proc/}
      case $tree in
        *" $pid "*) continue ;;
      esac
      IFS= read -r line < "$dir/stat" 2>/dev/null || continue
      stat_fields "$line"
      if [ "$stat_state" = "Z" ]; then
        continue
      fi
      case $tree in
        *" $stat_ppid "*)
          tree="$tree$pid "
          other_pids="$other_pids $pid"
          grew=1
          ;;
      esac
    done
  done
}

# One pid at a time. `kill -$sig $pid` works in dash and bash.
# `kill -TERM -- -$pgid` does not: dash rejects that form.
# shellcheck disable=SC2086
signal_others() {
  other_sig=$1
  collect_others
  for pid in $other_pids; do
    kill "-$other_sig" "$pid" 2>/dev/null || true
  done
}

others_alive() {
  collect_others
  [ -n "$other_pids" ]
}

# TERM, then KILL, every other member of this group. Meson's timeout
# signals the group from outside. This path is the quiet-summary stop,
# and the trap below, which have to do that themselves.
stop_members() {
  signal_others TERM
  i=0
  while [ "$i" -lt 10 ]; do
    if ! others_alive; then
      return 0
    fi
    i=$((i + 1))
    sleep 0.2
  done
  signal_others KILL
}

# shellcheck disable=SC2317
on_signal() {
  sig=$1
  set +e
  stop_members
  if [ -n "$wine_pid" ]; then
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

# The last non-empty line is the Catch2 summary. The success banner
# is the full counts line. A totals table ends on its assertions
# row, or on the test cases row when that row is the whole summary.
summary_ready() {
  if [ ! -f "$out" ]; then
    return 1
  fi
  last=$(awk '
    {
      gsub(/\r/, "")
      sub(/[[:space:]]+$/, "")
      if ($0 ~ /[^[:space:]]/) last = $0
    }
    END { printf "%s", last }
  ' "$out")
  if printf '%s\n' "$last" | grep -Eq "$success_re"; then
    return 0
  fi
  if printf '%s\n' "$last" | grep -Eq '^test cases:'; then
    return 0
  fi
  if printf '%s\n' "$last" | grep -Eq '^assertions:' \
    && grep -Eq '^test cases:' "$out"; then
    return 0
  fi
  return 1
}

# A non-zero failed column. "failed as expected" is a different
# column, and a zero does not count. Wine writes a trailing CR.
# Strip it before the match.
failure_re='^(test cases|assertions):.*\|[[:space:]]*[1-9][0-9]* failed([[:space:]]*\|[[:space:]]*|[[:space:]]*$)'

failure_reported() {
  [ -f "$out" ] || return 1
  tr -d '\r' < "$out" | grep -Eq "$failure_re"
}

cases_reported() {
  [ -f "$out" ] || return 1
  tr -d '\r' < "$out" | grep -Eq '^test cases:'
}

success_reported() {
  [ -f "$out" ] || return 1
  grep -Eq "$success_re" "$out"
}

trap 'on_signal 15' TERM
trap 'on_signal 2' INT
trap emit EXIT

out=$(mktemp)
err=$(mktemp)
hold_shell_err
# RGPOT_WINE selects the program. The wine job leaves it unset.
wine_bin=${RGPOT_WINE:-/usr/bin/wine}
# An unhandled page fault starts winedbg, and winedbg holds the test
# until meson kills it at the timeout. Leave the debugger unloaded so
# the crash returns at once.
case "${WINEDLLOVERRIDES:-}" in
  *winedbg*) ;;
  "") WINEDLLOVERRIDES='winedbg.exe=d' ;;
  *) WINEDLLOVERRIDES="${WINEDLLOVERRIDES};winedbg.exe=d" ;;
esac
export WINEDLLOVERRIDES
set +e
# stdin is /dev/null, and fd 3 is the saved shell stderr. A child that
# kept either one would hold the pipe meson is waiting on after this
# script returns.
"$wine_bin" "$@" </dev/null >"$out" 2>"$err" 3>&- &
wine_pid=$!
# Ten quiet polls of 0.2s is two seconds with the summary sitting still.
quiet=0
last_size=-1
while kill -0 "$wine_pid" 2>/dev/null; do
  size=$(wc -c < "$out" | tr -d '[:space:]')
  if summary_ready; then
    if [ "$size" = "$last_size" ]; then
      quiet=$((quiet + 1))
    else
      quiet=0
    fi
    if [ "$quiet" -ge 10 ]; then
      reaped=1
      stop_members
      break
    fi
  else
    quiet=0
  fi
  last_size=$size
  sleep 0.2
done
wait "$wine_pid" 2>/dev/null
status=$?
if [ "$reaped" -eq 1 ]; then
  # A non-zero failed column wins, even when the success banner is
  # also present. A test cases table without that column is a pass.
  # Passed, skipped, and failed as expected are that table.
  if failure_reported; then
    status=1
  elif success_reported; then
    status=0
  elif cases_reported; then
    status=0
  else
    status=1
  fi
  signal_others KILL
  # The status above is the summary's. Whatever the program would
  # have done after it is lost, so say so in the test log.
  printf 'wine_wrapper.sh: %s did not exit after its Catch2 summary and was stopped\n' \
    "${1:-the program}" >>"$err"
elif [ "$status" -eq 0 ] && failure_reported; then
  status=1
fi
set -e
emit
exit "$status"
