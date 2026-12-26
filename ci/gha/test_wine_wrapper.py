#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""wine_wrapper.sh keeps both streams on a normal exit and on SIGTERM."""

from __future__ import annotations

import os
import signal
import stat
import subprocess
import sys
import tempfile
import time
from pathlib import Path

WRAPPER = Path(__file__).resolve().parent / "wine_wrapper.sh"


def write_standin(body: str) -> Path:
    fd, name = tempfile.mkstemp(prefix="rgpot-wine-standin-")
    os.close(fd)
    path = Path(name)
    path.write_text(body)
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


def main() -> int:
    normal = write_standin(
        "#!/bin/sh\n"
        "echo stdout-seven\n"
        "echo stderr-seven >&2\n"
        "exit 7\n"
    )
    try:
        got = subprocess.run(
            [str(WRAPPER)],
            env={**os.environ, "RGPOT_WINE": str(normal)},
            capture_output=True,
            timeout=5,
            check=False,
        )
    finally:
        normal.unlink()
    if got.returncode != 7 or got.stdout != b"stdout-seven\n" or got.stderr != b"stderr-seven\n":
        print(
            f"normal rc {got.returncode} stdout {got.stdout!r} stderr {got.stderr!r}",
            file=sys.stderr,
        )
        return 1

    # The second program leaves with 255 of its own. A shell that has
    # already reaped the program reports the same number.
    return run_until_term("") or run_until_term("trap 'exit 255' TERM\n")


def run_until_term(prologue: str) -> int:
    """SIGTERM is the status of the wrapper, whatever the program returns."""
    ready_fd, ready_name = tempfile.mkstemp(prefix="rgpot-wine-ready-")
    os.close(ready_fd)
    ready = Path(ready_name)
    ready.unlink()
    slow = write_standin(
        "#!/bin/sh\n"
        f"{prologue}"
        "echo stdout-term\n"
        "echo stderr-term >&2\n"
        # A shell runs its trap at once in `wait`, and only after a
        # command in the foreground.
        "sleep 30 &\n"
        # A redirection starts no process. SIGTERM could hit `touch` once
        # the file was there, and dash then prints "Terminated".
        ': >"$1"\n'
        "wait\n"
        "exit 0\n"
    )
    proc = subprocess.Popen(
        [str(WRAPPER), str(ready)],
        env={**os.environ, "RGPOT_WINE": str(slow)},
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        start_new_session=True,
    )
    try:
        deadline = time.monotonic() + 5
        while not ready.exists():
            if proc.poll() is not None or time.monotonic() > deadline:
                out, err = proc.communicate(timeout=2)
                print(
                    f"stand-in did not start rc {proc.returncode} "
                    f"stdout {out!r} stderr {err!r}",
                    file=sys.stderr,
                )
                return 1
            time.sleep(0.02)
        os.killpg(proc.pid, signal.SIGTERM)
        out, err = proc.communicate(timeout=5)
    finally:
        slow.unlink()
        if ready.exists():
            ready.unlink()
    if proc.returncode != 143 or out != b"stdout-term\n" or err != b"stderr-term\n":
        print(
            f"signal rc {proc.returncode} stdout {out!r} stderr {err!r}",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
