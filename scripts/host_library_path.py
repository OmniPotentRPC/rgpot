#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""Print the host path of a library named by an environment variable.

A Linux cross build of a Windows target exports the Wine path of the
DLL, ``Z:\\...``. ``files()`` looks that path up on the host, where the
``Z:`` drive is the Unix root. A native Windows build keeps the path it
was given, including a real ``Z:`` drive.
"""

from __future__ import annotations

import os
import sys


def host_library_path(path: str, *, native_windows: bool | None = None) -> str:
    """Return ``path`` as the host should open it.

    ``native_windows`` defaults to ``os.name == "nt"``. Only a Wine
    ``Z:`` path on a non-Windows host is rewritten.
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
