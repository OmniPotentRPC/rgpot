"""Make the programs of a repaired rgpot wheel start after pip installs it.

Usage: python scripts/rgpot_wheel_commands.py WHEEL

pip copies the files of .data/scripts to the environment's bin folder, and from
there a program has no fixed relative path to librgpot in site-packages.
auditwheel moves the programs to rgpot.scripts and puts a launcher in their
place, but the search path it writes names a folder without librgpot. delocate
leaves the programs where they are. This script runs after either tool: it gives
the macOS wheel the layout of auditwheel, and it points each program at
.rgpot.mesonpy.libs beside rgpot.scripts.
"""

from __future__ import annotations

import base64
import hashlib
import re
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

FOLDER = "rgpot.scripts"
LIBS = ".rgpot.mesonpy.libs"
ELF = b"\x7fELF"
MACHO = b"\xcf\xfa\xed\xfe"
LAUNCHER = """#!python
import os
import sys
import sysconfig


if __name__ == "__main__":
    os.execv(
        os.path.join(sysconfig.get_path("platlib"), {path!r}),
        sys.argv,
    )
"""


def unpack(wheel: Path, root: Path) -> None:
    """Extract `wheel` and keep the file modes, which zipfile drops."""
    with zipfile.ZipFile(wheel) as zf:
        for info in zf.infolist():
            path = Path(zf.extract(info, root))
            mode = (info.external_attr >> 16) & 0o777
            if mode and path.is_file():
                path.chmod(mode)


def pack(root: Path, wheel: Path) -> None:
    """Write RECORD anew and zip `root` into `wheel`."""
    files = sorted(p for p in root.rglob("*") if p.is_file())
    (record,) = root.glob("*.dist-info/RECORD")
    lines = []
    for path in files:
        name = path.relative_to(root).as_posix()
        if path == record:
            lines.append(f"{name},,")
            continue
        data = path.read_bytes()
        digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest())
        lines.append(f"{name},sha256={digest.rstrip(b'=').decode()},{len(data)}")
    record.write_text("\n".join(lines) + "\n")
    partial = wheel.with_suffix(".whl.tmp")
    with zipfile.ZipFile(partial, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for path in files:
            zf.write(path, path.relative_to(root).as_posix())
    partial.replace(wheel)


def magic(path: Path) -> bytes:
    with path.open("rb") as f:
        return f.read(4)


def point_at_libs(program: Path) -> None:
    """Make `program`, which lies in rgpot.scripts, search LIBS."""
    if magic(program) == ELF:
        rpath = f"$ORIGIN/../{LIBS}:$ORIGIN/../rgpot.libs"
        subprocess.run(
            ["patchelf", "--force-rpath", "--set-rpath", rpath, program], check=True
        )
        return
    linked = subprocess.run(
        ["otool", "-L", program], check=True, capture_output=True, text=True
    ).stdout
    for old in re.findall(rf"^\s+(\S*{re.escape(LIBS)}/\S+)", linked, re.MULTILINE):
        new = f"@loader_path/../{LIBS}/{old.rsplit('/', 1)[1]}"
        subprocess.run(["install_name_tool", "-change", old, new, program], check=True)
    # The edit breaks the signature, and arm64 starts no program without one.
    subprocess.run(["codesign", "--force", "--sign", "-", program], check=True)


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    wheel = Path(argv[1])
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        unpack(wheel, root)
        folder = root / FOLDER
        for script in root.glob("*.data/scripts/*"):
            if magic(script) == MACHO:
                folder.mkdir(exist_ok=True)
                script.rename(folder / script.name)
                script.write_text(LAUNCHER.format(path=f"{FOLDER}/{script.name}"))
            script.chmod(0o755)
        programs = sorted(folder.iterdir()) if folder.is_dir() else []
        for program in programs:
            point_at_libs(program)
            program.chmod(0o755)
        pack(root, wheel)
    print(f"{wheel.name}: programs {', '.join(p.name for p in programs) or 'none'}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
