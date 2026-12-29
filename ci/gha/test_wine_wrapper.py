#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""wine_wrapper.sh keeps both streams on a normal exit and on SIGTERM.

Meson starts the wrapper with setsid, so these cases do too. A Catch2
summary is accepted only as the last line. A non-zero failed column
stays a failure. A skipped or failed-as-expected table does not. A
grandchild in the wrapper's group is gone when the wrapper returns.
"""

from __future__ import annotations

import os
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import time
from pathlib import Path

WRAPPER = Path(__file__).resolve().parent / "wine_wrapper.sh"
SUCCESS = "All tests passed (3 assertions in 1 test case)"
STOPPED = (
    b"wine_wrapper.sh: the program did not exit after its Catch2 summary "
    b"and was stopped\n"
)
FAIL_TABLE = (
    "test cases: 1 | 0 passed | 1 failed\n"
    "assertions: 1 | 0 passed | 1 failed\n"
)


def write_standin(body: str) -> Path:
    fd, name = tempfile.mkstemp(prefix="rgpot-wine-standin-")
    os.close(fd)
    path = Path(name)
    path.write_text(body)
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


def fail(msg: str) -> int:
    print(msg, file=sys.stderr)
    return 1


def lines_lf(rows: tuple[str, ...]) -> str:
    return "".join(f"printf '%s\\n' '{row}'\n" for row in rows)


def lines_crlf(rows: tuple[str, ...]) -> str:
    return "".join(f"printf '%s\\r\\n' '{row}'\n" for row in rows)


def expect_rc(
    body: str,
    rc: int,
    label: str,
    *,
    timeout: float = 15,
    min_elapsed: float = 0,
    max_elapsed: float = 12,
    needle: bytes | None = None,
    shell: list[str] | None = None,
) -> int:
    got, elapsed, _path = run_setsid(body, timeout, shell=shell)
    if (
        got.returncode != rc
        or elapsed < min_elapsed
        or elapsed >= max_elapsed
        or (needle is not None and needle not in got.stdout)
    ):
        return fail(
            f"{label} rc {got.returncode} elapsed {elapsed:.2f} "
            f"stdout {got.stdout!r} stderr {got.stderr!r}"
        )
    return 0


def run_setsid(
    body: str,
    timeout: float,
    shell: list[str] | None = None,
    extra_env: dict[str, str] | None = None,
    args: list[str] | None = None,
) -> tuple[subprocess.CompletedProcess[bytes], float, Path]:
    path = write_standin(body)
    env = {**os.environ, "RGPOT_WINE": str(path)}
    if extra_env:
        env.update(extra_env)
    cmd = ["setsid", *(shell or []), str(WRAPPER), *(args or [])]
    started = time.monotonic()
    try:
        got = subprocess.run(
            cmd,
            env=env,
            capture_output=True,
            timeout=timeout,
            check=False,
        )
    finally:
        path.unlink(missing_ok=True)
    return got, time.monotonic() - started, path


def group_members(pgid: str) -> list[str]:
    out = subprocess.check_output(
        ["ps", "-eo", "pid=,pgid=,stat=,args="], text=True
    )
    rows = []
    for line in out.splitlines():
        parts = line.split(None, 3)
        if len(parts) < 3 or parts[1] != pgid:
            continue
        if parts[2].startswith("Z"):
            continue
        rows.append(line.strip())
    return rows


def sleep60_lines() -> list[str]:
    out = subprocess.check_output(["ps", "-eo", "pid=,args="], text=True)
    return [line.strip() for line in out.splitlines() if "sleep 60" in line]


def main() -> int:
    got, _elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        "echo stdout-seven\n"
        "echo stderr-seven >&2\n"
        "exit 7\n",
        5,
    )
    if (
        got.returncode != 7
        or got.stdout != b"stdout-seven\n"
        or got.stderr != b"stderr-seven\n"
    ):
        return fail(
            f"normal rc {got.returncode} stdout {got.stdout!r} "
            f"stderr {got.stderr!r}"
        )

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
        ["setsid", str(WRAPPER), str(ready)],
        env={**os.environ, "RGPOT_WINE": str(slow)},
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    try:
        deadline = time.monotonic() + 5
        while not ready.exists():
            if proc.poll() is not None or time.monotonic() > deadline:
                out, err = proc.communicate(timeout=2)
                return fail(
                    f"stand-in did not start rc {proc.returncode} "
                    f"stdout {out!r} stderr {err!r}"
                )
            time.sleep(0.02)
        os.kill(proc.pid, signal.SIGTERM)
        out, err = proc.communicate(timeout=5)
    finally:
        slow.unlink(missing_ok=True)
        if ready.exists():
            ready.unlink()
    if proc.returncode != 143 or out != b"stdout-term\n" or err != b"stderr-term\n":
        return fail(
            f"signal rc {proc.returncode} stdout {out!r} stderr {err!r}"
        )
    # main() runs this twice, once per signal prologue. The suite does not
    # read the prologue, so only the first call continues into it.
    if prologue:
        return 0

    got, elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        f"echo '{SUCCESS}'\n"
        "echo stderr-passed >&2\n"
        "exec sleep 30\n",
        15,
    )
    if (
        got.returncode != 0
        or got.stdout != f"{SUCCESS}\n".encode()
        or got.stderr != b"stderr-passed\n" + STOPPED
        or elapsed >= 12
    ):
        return fail(
            f"passed-hang rc {got.returncode} elapsed {elapsed:.2f} "
            f"stdout {got.stdout!r} stderr {got.stderr!r}"
        )

    got, elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        f"echo '{SUCCESS}'\n"
        "sleep 5\n"
        "exit 5\n",
        15,
    )
    if (
        got.returncode != 0
        or got.stdout != f"{SUCCESS}\n".encode()
        or got.stderr != STOPPED
        or elapsed >= 4
    ):
        return fail(
            f"quiet-then-exit5 rc {got.returncode} elapsed {elapsed:.2f} "
            f"stdout {got.stdout!r}"
        )

    got, elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        f"echo '{SUCCESS}'\n"
        "exit 3\n",
        5,
    )
    if got.returncode != 3 or STOPPED in got.stderr or elapsed >= 1.5:
        return fail(
            f"banner-exit3 rc {got.returncode} elapsed {elapsed:.2f} "
            f"stdout {got.stdout!r}"
        )

    got, elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        f"echo '{SUCCESS}'\n"
        "sleep 0.4\n"
        "exit 1\n",
        5,
    )
    if got.returncode != 1 or elapsed >= 1.5:
        return fail(
            f"banner-exit1 rc {got.returncode} elapsed {elapsed:.2f}"
        )

    got, elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        "echo 'test cases: 1 | 0 passed | 1 failed'\n"
        "echo 'assertions: 1 | 0 passed | 1 failed'\n"
        "echo stderr-failed >&2\n"
        "exec sleep 30\n",
        15,
    )
    if (
        got.returncode != 1
        or got.stdout != FAIL_TABLE.encode()
        or got.stderr != b"stderr-failed\n" + STOPPED
        or elapsed >= 12
    ):
        return fail(
            f"failed-hang rc {got.returncode} elapsed {elapsed:.2f} "
            f"stdout {got.stdout!r} stderr {got.stderr!r}"
        )

    got, elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        f"echo '{SUCCESS}'\n"
        "echo 'test cases: 1 | 0 passed | 1 failed'\n"
        "echo 'assertions: 1 | 0 passed | 1 failed'\n"
        "exec sleep 30\n",
        15,
    )
    if got.returncode != 1 or elapsed >= 12 or b"test cases:" not in got.stdout:
        return fail(
            f"both-phrases rc {got.returncode} elapsed {elapsed:.2f} "
            f"stdout {got.stdout!r}"
        )

    got, _elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        f"echo '{SUCCESS}'\n"
        "echo 'test cases: 1 | 0 passed | 1 failed'\n"
        "echo 'assertions: 1 | 0 passed | 1 failed'\n"
        "exec sleep 30\n",
        15,
        shell=["bash"],
    )
    if got.returncode != 1 or b"test cases:" not in got.stdout:
        return fail(
            f"both-phrases-bash rc {got.returncode} stdout {got.stdout!r}"
        )

    got, elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        f"echo 'log {SUCCESS} is not the summary'\n"
        "sleep 3\n"
        "echo 'test cases: 1 | 0 passed | 1 failed'\n"
        "exit 1\n",
        15,
    )
    if (
        got.returncode != 1
        or b"test cases:" not in got.stdout
        or elapsed < 2.5
    ):
        return fail(
            f"embedded rc {got.returncode} elapsed {elapsed:.2f} "
            f"stdout {got.stdout!r}"
        )

    more = write_standin(
        "#!/bin/sh\n"
        f"echo '{SUCCESS}'\n"
        "echo 'still computing the neighbour pairs'\n"
        "exec sleep 30\n"
    )
    proc = subprocess.Popen(
        ["setsid", str(WRAPPER)],
        env={**os.environ, "RGPOT_WINE": str(more)},
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    try:
        try:
            out, err = proc.communicate(timeout=3.5)
        except subprocess.TimeoutExpired:
            os.kill(proc.pid, signal.SIGTERM)
            out, err = proc.communicate(timeout=5)
            if proc.returncode == 0 or b"still computing" not in out:
                return fail(
                    f"more-output rc {proc.returncode} stdout {out!r} "
                    f"stderr {err!r}"
                )
        else:
            return fail(
                f"more-output returned early rc {proc.returncode} "
                f"stdout {out!r}"
            )
    finally:
        more.unlink(missing_ok=True)

    suffix = write_standin(
        "#!/bin/sh\n"
        f"echo '{SUCCESS} extra'\n"
        "exec sleep 30\n"
    )
    proc = subprocess.Popen(
        ["setsid", str(WRAPPER)],
        env={**os.environ, "RGPOT_WINE": str(suffix)},
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    try:
        try:
            out, err = proc.communicate(timeout=3.5)
        except subprocess.TimeoutExpired:
            os.kill(proc.pid, signal.SIGTERM)
            out, err = proc.communicate(timeout=5)
        else:
            return fail(
                f"suffix returned early rc {proc.returncode} stdout {out!r} "
                f"stderr {err!r}"
            )
    finally:
        suffix.unlink(missing_ok=True)

    pgid_file = Path(tempfile.mkstemp(prefix="rgpot-wine-pgid-")[1])
    got, elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        f"echo '{SUCCESS}'\n"
        "(sleep 60 &)\n"
        "pgid=$(ps -o pgid= -p $$ | tr -d '[:space:]')\n"
        'printf "%s\\n" "$pgid" > "$RGPOT_PGID_FILE"\n'
        "exec sleep 30\n",
        15,
        extra_env={"RGPOT_PGID_FILE": str(pgid_file)},
    )
    pgid = pgid_file.read_text().strip() if pgid_file.exists() else ""
    pgid_file.unlink(missing_ok=True)
    if got.returncode != 0 or elapsed >= 12 or not pgid:
        return fail(
            f"grandchild rc {got.returncode} elapsed {elapsed:.2f} "
            f"pgid {pgid!r} stdout {got.stdout!r}"
        )
    left = group_members(pgid)
    sleeps = sleep60_lines()
    if left or sleeps:
        return fail(f"grandchild left pgid {pgid} {left} sleeps {sleeps}")

    got, _elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        f"echo '{SUCCESS}'\n"
        "(sleep 60 &)\n"
        "pgid=$(ps -o pgid= -p $$ | tr -d '[:space:]')\n"
        'printf "%s\\n" "$pgid" > "$RGPOT_PGID_FILE"\n'
        "exec sleep 30\n",
        15,
        shell=["bash"],
        extra_env={"RGPOT_PGID_FILE": str(pgid_file)},
    )
    # The file was unlinked above; recreate the env path for bash.
    # run_setsid already finished. Re-read if the stand-in recreated it.
    pgid = pgid_file.read_text().strip() if pgid_file.exists() else ""
    pgid_file.unlink(missing_ok=True)
    if got.returncode != 0 or not pgid or group_members(pgid) or sleep60_lines():
        return fail(
            f"grandchild-bash rc {got.returncode} pgid {pgid!r} "
            f"left {group_members(pgid) if pgid else []} "
            f"sleeps {sleep60_lines()}"
        )

    shared_rc = shared_group_cases()
    if shared_rc != 0:
        return shared_rc

    silent = write_standin("#!/bin/sh\nexec sleep 30\n")
    try:
        got = subprocess.run(
            [
                "timeout",
                "-s",
                "TERM",
                "--foreground",
                "3",
                "setsid",
                str(WRAPPER),
            ],
            env={**os.environ, "RGPOT_WINE": str(silent)},
            capture_output=True,
            check=False,
        )
    finally:
        silent.unlink(missing_ok=True)
    if got.returncode != 124:
        return fail(
            f"silent-timeout rc {got.returncode} stdout {got.stdout!r} "
            f"stderr {got.stderr!r}"
        )

    got, elapsed, _path = run_setsid(
        "#!/bin/sh\n"
        "printf 'All tests passed (3 assertions in 1 test case)\\r\\n'\n"
        "exec sleep 30\n",
        15,
    )
    if got.returncode != 0 or elapsed >= 12:
        return fail(
            f"crlf rc {got.returncode} elapsed {elapsed:.2f} "
            f"stdout {got.stdout!r}"
        )

    skip_rows = (
        "test cases: 2 | 1 passed | 1 skipped",
        "assertions: 1 | 1 passed",
    )
    fae_rows = (
        "test cases: 1 | 1 failed as expected",
        "assertions: 1 | 1 failed as expected",
    )
    real_rows = (
        "test cases: 1 | 1 failed",
        "assertions: 1 | 1 failed",
    )
    mixed_rows = (
        "test cases: 2 | 1 failed | 1 failed as expected",
        "assertions: 2 | 1 failed | 1 failed as expected",
    )
    aligned_fae_rows = (
        "test cases: 10 |  9 passed | 1 failed as expected",
        "assertions: 10 | 10 passed",
    )
    aligned_fail_rows = (
        "test cases: 10 |  9 passed |  1 failed",
        "assertions: 10 | 10 passed | 10 failed",
    )
    zero_rows = (
        "test cases: 2 | 0 failed | 1 skipped",
        "assertions: 1 | 1 passed",
    )
    # label, rows, crlf, tail, rc, min elapsed, max elapsed, needle, shell
    summary_cases = [
        ("skip-exit0", skip_rows, False, "exit 0\n", 0, 0, 1.5, b"1 skipped", None),
        (
            "skip-hang",
            skip_rows,
            False,
            "exec sleep 30\n",
            0,
            1.5,
            12,
            b"1 skipped",
            None,
        ),
        (
            "skip-hang-bash",
            skip_rows,
            False,
            "exec sleep 30\n",
            0,
            1.5,
            12,
            b"1 skipped",
            ["bash"],
        ),
        (
            "skip-exit0-crlf",
            skip_rows,
            True,
            "exit 0\n",
            0,
            0,
            1.5,
            b"1 skipped\r\n",
            None,
        ),
        (
            "skip-hang-crlf",
            skip_rows,
            True,
            "exec sleep 30\n",
            0,
            1.5,
            12,
            b"1 skipped\r\n",
            None,
        ),
        (
            "fae-exit0",
            fae_rows,
            False,
            "exit 0\n",
            0,
            0,
            1.5,
            b"failed as expected",
            None,
        ),
        (
            "fae-hang",
            fae_rows,
            False,
            "exec sleep 30\n",
            0,
            1.5,
            12,
            b"failed as expected",
            None,
        ),
        (
            "fae-exit0-crlf",
            fae_rows,
            True,
            "exit 0\n",
            0,
            0,
            1.5,
            b"failed as expected\r\n",
            None,
        ),
        (
            "fae-hang-crlf",
            fae_rows,
            True,
            "exec sleep 30\n",
            0,
            1.5,
            12,
            b"failed as expected\r\n",
            None,
        ),
        ("real-exit0", real_rows, False, "exit 0\n", 1, 0, 1.5, b"| 1 failed", None),
        (
            "real-hang",
            real_rows,
            False,
            "exec sleep 30\n",
            1,
            1.5,
            12,
            b"| 1 failed",
            None,
        ),
        ("real-exit42", real_rows, False, "exit 42\n", 42, 0, 1.5, b"| 1 failed", None),
        (
            "real-exit0-crlf",
            real_rows,
            True,
            "exit 0\n",
            1,
            0,
            1.5,
            b"| 1 failed\r\n",
            None,
        ),
        (
            "real-hang-crlf",
            real_rows,
            True,
            "exec sleep 30\n",
            1,
            1.5,
            12,
            b"| 1 failed\r\n",
            None,
        ),
        (
            "mixed-exit0",
            mixed_rows,
            False,
            "exit 0\n",
            1,
            0,
            1.5,
            b"| 1 failed |",
            None,
        ),
        (
            "aligned-fae-exit0",
            aligned_fae_rows,
            False,
            "exit 0\n",
            0,
            0,
            1.5,
            b"failed as expected",
            None,
        ),
        (
            "aligned-fail-exit0",
            aligned_fail_rows,
            False,
            "exit 0\n",
            1,
            0,
            1.5,
            b"1 failed",
            None,
        ),
        (
            "zero-failed-exit0",
            zero_rows,
            False,
            "exit 0\n",
            0,
            0,
            1.5,
            b"0 failed",
            None,
        ),
    ]
    for label, rows, crlf, tail, rc, lo, hi, needle, shell in summary_cases:
        body = "#!/bin/sh\n"
        body += lines_crlf(rows) if crlf else lines_lf(rows)
        body += tail
        if expect_rc(
            body,
            rc,
            label,
            min_elapsed=lo,
            max_elapsed=hi,
            needle=needle,
            shell=shell,
        ):
            return 1

    wine_rc = wine_cases()
    if wine_rc != 0:
        return wine_rc
    return 0


SHARED_PARENT = """\
import os, signal, subprocess, sys, time
os.setpgrp()
proc = subprocess.Popen(sys.argv[1:], stdout=subprocess.PIPE)
if os.environ.get("RGPOT_SHARED_TERM"):
    time.sleep(1)
    os.kill(proc.pid, signal.SIGTERM)
out, _ = proc.communicate(timeout=15)
sys.stdout.write(f"parent alive rc {proc.returncode}\\n")
"""


def shared_group_cases() -> int:
    # meson test --interactive and meson setup do not give the wrapper
    # its own group. The parent here shares it and has to survive.
    for label, shell, term, rc in (
        ("shared-summary", [], False, 0),
        ("shared-summary-bash", ["bash"], False, 0),
        ("shared-term", [], True, 143),
    ):
        standin = write_standin(
            "#!/bin/sh\n"
            f"echo '{SUCCESS}'\n"
            "exec sleep 37\n"
        )
        try:
            got = subprocess.run(
                [sys.executable, "-c", SHARED_PARENT, *shell, str(WRAPPER)],
                env={
                    **os.environ,
                    "RGPOT_WINE": str(standin),
                    **({"RGPOT_SHARED_TERM": "1"} if term else {}),
                },
                capture_output=True,
                timeout=20,
                check=False,
            )
        finally:
            standin.unlink(missing_ok=True)
        want = f"parent alive rc {rc}\n".encode()
        left = subprocess.run(
            ["pgrep", "-f", "sleep 37"], capture_output=True, check=False
        ).stdout
        if got.returncode != 0 or got.stdout != want or left:
            return fail(
                f"{label} rc {got.returncode} stdout {got.stdout!r} "
                f"stderr {got.stderr!r} left {left!r}"
            )
    return 0


WINESERVER = "/usr/lib/wine/wineserver64"


def mingw_cc() -> str | None:
    return shutil.which("x86_64-w64-mingw32-gcc-posix") or shutil.which(
        "x86_64-w64-mingw32-gcc"
    )


def _program_names(args: str) -> list[str]:
    names = []
    for token in args.replace("\\", "/").split():
        name = token.rsplit("/", 1)[-1].lower().strip("[]")
        if name.endswith(".exe"):
            name = name[:-4]
        names.append(name)
    return names


def wine_leaks(needles: tuple[str, ...]) -> list[str]:
    out = subprocess.check_output(["ps", "-eo", "pid=,args="], text=True)
    rows = []
    for line in out.splitlines():
        low = line.lower()
        if "test_wine_wrapper.py" in low:
            continue
        names = _program_names(low)
        if any(
            name == needle or name.startswith(needle + "-")
            for name in names
            for needle in needles
        ):
            rows.append(line.strip())
    return rows


def wine_env(prefix: Path, cc: str) -> dict[str, str]:
    libgcc = subprocess.check_output(
        [cc, "-print-libgcc-file-name"], text=True
    ).strip()
    gcclib = str(Path(libgcc).parent)
    mingw_lib = "/usr/x86_64-w64-mingw32/lib"

    def winpath(path: str) -> str:
        return "Z:" + path.replace("/", "\\")

    env = os.environ.copy()
    env.update(
        {
            "WINEPREFIX": str(prefix),
            "WINEDEBUG": "-all",
            "WINEDLLOVERRIDES": "mscoree,mshtml=",
            "WINEPATH": winpath(gcclib) + ";" + winpath(mingw_lib),
        }
    )
    env.pop("RGPOT_WINE", None)
    return env


def compile_exe(cc: str, src: Path, dest: Path) -> None:
    subprocess.run([cc, "-O2", "-o", str(dest), str(src)], check=True)


def wine_cases() -> int:
    cc = mingw_cc()
    wine = shutil.which("wine")
    if cc is None or wine is None:
        print("wine cases skipped", file=sys.stderr)
        return 0
    work = Path(tempfile.mkdtemp(prefix="rgpot-wine-case-"))
    prefix = Path(tempfile.mkdtemp(prefix="rgpot-wineprefix-", dir=str(Path.home())))
    env = wine_env(prefix, cc)
    try:
        # wine 9.0 stops a new prefix at "could not load kernel32.dll"
        # when WINEPATH holds the mingw lib directory. That directory's
        # zlib1.dll is the file that does it. Boot without WINEPATH.
        boot_env = {k: v for k, v in env.items() if k != "WINEPATH"}
        subprocess.run(
            [wine, "wineboot", "-i"],
            env=boot_env,
            capture_output=True,
            timeout=120,
            check=False,
        )
        subprocess.run(
            [WINESERVER, "-w"], env=boot_env, timeout=60, check=False
        )
        (work / "ping.c").write_text(
            "#include <windows.h>\n"
            "int main(void) { Sleep(60000); return 0; }\n"
        )
        (work / "child.c").write_text(
            "#include <windows.h>\n"
            "#include <stdio.h>\n"
            "int main(void) {\n"
            "  STARTUPINFOA si;\n"
            "  PROCESS_INFORMATION pi;\n"
            "  char cmd[] = \"ping -n 30 127.0.0.1\";\n"
            "  ZeroMemory(&si, sizeof si);\n"
            "  si.cb = sizeof si;\n"
            "  ZeroMemory(&pi, sizeof pi);\n"
            "  printf(\"All tests passed (4 assertions in 1 test case)\\n\");\n"
            "  fflush(stdout);\n"
            "  if (!CreateProcessA(NULL, cmd, NULL, NULL, FALSE, 0, NULL, NULL, &si, &pi)) {\n"
            "    fprintf(stderr, \"CreateProcess failed %lu\\n\", GetLastError());\n"
            "    return 2;\n"
            "  }\n"
            "  CloseHandle(pi.hProcess);\n"
            "  CloseHandle(pi.hThread);\n"
            "  Sleep(60000);\n"
            "  return 0;\n"
            "}\n"
        )
        (work / "work.c").write_text(
            "#include <stdio.h>\n"
            "#include <windows.h>\n"
            "int main(void) {\n"
            "  int i;\n"
            "  printf(\"All tests passed (3 assertions in 1 test case)\\n\");\n"
            "  fflush(stdout);\n"
            "  for (i = 0; i < 8; i++) {\n"
            "    printf(\"still computing the neighbour pairs %d\\n\", i);\n"
            "    fflush(stdout);\n"
            "    Sleep(400);\n"
            "  }\n"
            "  return 3;\n"
            "}\n"
        )
        compile_exe(cc, work / "ping.c", work / "ping.exe")
        compile_exe(cc, work / "child.c", work / "child.exe")
        compile_exe(cc, work / "work.c", work / "work-exit3.exe")

        started = time.monotonic()
        got = subprocess.run(
            ["setsid", str(WRAPPER), str(work / "child.exe")],
            env=env,
            cwd=work,
            capture_output=True,
            timeout=90,
            check=False,
        )
        elapsed = time.monotonic() - started
        if got.returncode != 0 or b"All tests passed (4 assertions" not in got.stdout:
            return fail(
                f"wine-ping rc {got.returncode} elapsed {elapsed:.2f} "
                f"stdout {got.stdout!r} stderr {got.stderr!r}"
            )
        time.sleep(3)
        leaks = wine_leaks(("wineserver", "winedevice", "wine64", "ping"))
        if leaks:
            return fail("wine-ping leftovers: " + " | ".join(leaks))

        started = time.monotonic()
        got = subprocess.run(
            ["setsid", str(WRAPPER), str(work / "work-exit3.exe")],
            env=env,
            cwd=work,
            capture_output=True,
            timeout=90,
            check=False,
        )
        elapsed = time.monotonic() - started
        if (
            got.returncode != 3
            or b"still computing the neighbour pairs" not in got.stdout
        ):
            return fail(
                f"wine-exit3 rc {got.returncode} elapsed {elapsed:.2f} "
                f"stdout {got.stdout!r} stderr {got.stderr!r}"
            )
        time.sleep(3)
        leaks = wine_leaks(
            ("wineserver", "winedevice", "wine64", "work-exit3")
        )
        if leaks:
            return fail("wine-exit3 leftovers: " + " | ".join(leaks))
    finally:
        subprocess.run(
            [WINESERVER, "-k"],
            env=env,
            check=False,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        shutil.rmtree(work, ignore_errors=True)
        shutil.rmtree(prefix, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
