#!/usr/bin/env bash
# Debug only: repeat thread team cases under wine and take a backtrace
# of every thread when one runs past a minute.
set -u
build=build-mingw
triple=x86_64-w64-mingw32
winpath() { printf 'Z:%s' "${1//\//\\}"; }
gcclib=$(dirname "$("$triple-gcc-posix" -print-libgcc-file-name)")
export WINEPATH="$(winpath "$gcclib");$(winpath "/usr/$triple/lib")"
export WINEDEBUG=-all WINEDLLOVERRIDES='mscoree,mshtml='
wineserver --persistent || true
exe=$build/CppCore/thread_team_test.exe
for tag in suttonopen tersoff eam sutton; do
  for i in $(seq 1 15); do
    start=$SECONDS
    wine "$exe" "[$tag]" > out.txt 2>&1 < /dev/null &
    pid=$!
    done_=0
    for _ in $(seq 1 60); do
      if ! kill -0 "$pid" 2>/dev/null; then done_=1; break; fi
      sleep 1
    done
    if [ "$done_" = 1 ]; then
      wait "$pid"; echo "$tag run $i rc=$? $((SECONDS-start))s"
      continue
    fi
    echo "HANG $tag run $i"
    tail -n 20 out.txt
    winedbg --command "info proc" 2>&1 | tee procs.txt
    for w in $(awk '/thread_team_test/ {print $1}' procs.txt | sed 's/^[^0-9a-f]*//'); do
      echo "== winedbg bt all 0x$w"
      timeout 120 winedbg --command "bt all" "0x$w" 2>&1 | head -400
    done
    kill -9 "$pid" 2>/dev/null
    wineserver --kill; wineserver --persistent || true
  done
done
