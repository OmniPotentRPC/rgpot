#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""Print the host path of a library named by an environment variable.

The linkcell and minimage build scripts prefix the library with
``Z:`` only when ``uname -s`` is Linux and the target matches
``*windows*``. That windows-target match is necessary for the prefix
and not sufficient: ``uname -s`` must also be Linux. Wine maps ``Z:``
to the POSIX root by default, and ``files()`` resolves the path on
the machine running Meson. This script rewrites a path only when
``native_windows`` is false, the path is longer than two characters,
and the path starts with ``Z:`` or ``z:``. ``native_windows`` defaults
to ``os.name == "nt"``. An MSYS2 MSYS Python reports ``posix`` on
Windows, so the rewrite would run there too, though there ``/`` is
the MSYS2 root and not the ``Z:`` drive. When ``os.name`` is ``nt``
the script keeps the path it was given, including a real ``Z:`` drive.
"""

from __future__ import annotations

import os
import sys


def host_library_path(path: str, *, native_windows: bool | None = None) -> str:
    """Return ``path`` as the host should open it.

    ``native_windows`` defaults to ``os.name == "nt"``. A path longer
    than two characters that starts with ``Z:`` or ``z:`` is rewritten
    only when ``native_windows`` is false.
    """
    if native_windows is None:
        native_windows = os.name == "nt"
    if (
        not native_windows
        and len(path) > 2
        and path[1] == ":"
        and path[0] in "Zz"
    ):
        rest = path[2:].replace("\\", "/")
        if not rest.startswith("/"):
            rest = "/" + rest
        return rest
    return path


def main(argv: list[str]) -> None:
    if len(argv) != 2:
        sys.stderr.write("usage: host_library_path.py ENV_NAME\n")
        raise SystemExit(2)
    sys.stdout.write(host_library_path(os.environ.get(argv[1], "")))


if __name__ == "__main__":
    main(sys.argv)
