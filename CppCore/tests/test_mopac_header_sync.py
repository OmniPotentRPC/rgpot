#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""Verify vendored mopac_c_abi.h matches the mopacc v0.2.2 archive."""

from __future__ import annotations

import argparse
import configparser
import difflib
import hashlib
import os
import sys
import urllib.error
import urllib.request
from pathlib import Path

# sha256 of include/mopacc.h inside the v0.2.2 archive.
EXPECTED_SHA256 = (
    "2a7881e6169cbc6612d34f0ffae968a9fc9786132162c9af4eebeae40dd87e42"
)
EXPECTED_URL = (
    "https://github.com/OmniPotentRPC/mopacc/archive/refs/tags/v0.2.2.tar.gz"
)
# sha256 of that archive.
EXPECTED_SOURCE_HASH = (
    "d6dbeb56c1263826ac8ca00fb5a3af9543e8a626a098cd86fd0769c5067ad906"
)


def read_wrap(wrap_path: Path) -> tuple[str, str, str]:
    cp = configparser.ConfigParser(interpolation=None)
    cp.read(wrap_path, encoding="utf-8")
    sec = cp["wrap-file"]
    return (
        sec["source_url"].strip(),
        sec["source_hash"].strip(),
        sec["directory"].strip(),
    )


def fetch_archive_header(url: str, source_hash: str, directory: str) -> bytes:
    """Download the release archive, check its sha256, and return the header."""
    import io
    import tarfile

    try:
        with urllib.request.urlopen(url, timeout=60) as resp:
            blob = resp.read()
    except (OSError, urllib.error.URLError) as exc:
        raise AssertionError(f"unable to fetch {url}: {exc}") from exc
    digest = hashlib.sha256(blob).hexdigest()
    if digest != source_hash:
        raise AssertionError(
            f"archive sha256 {digest} != wrap source_hash {source_hash}"
        )
    member = f"{directory}/include/mopacc.h"
    with tarfile.open(fileobj=io.BytesIO(blob), mode="r:gz") as archive:
        extracted = archive.extractfile(member)
        if extracted is None:
            raise AssertionError(f"{url} has no {member}")
        return extracted.read()


def load_upstream(
    root: Path,
    url: str,
    source_hash: str,
    directory: str,
    require_fetch: bool,
) -> tuple[bytes | None, str]:
    env_hdr = os.environ.get("RGPOT_MOPACC_HEADER", "").strip()
    if env_hdr:
        p = Path(env_hdr)
        return p.read_bytes(), str(p)

    env_dir = os.environ.get("RGPOT_MOPACC_DIR", "").strip()
    if env_dir:
        p = Path(env_dir) / "include" / "mopacc.h"
        return p.read_bytes(), str(p)

    pinned = root / "subprojects" / directory / "include" / "mopacc.h"
    if pinned.is_file():
        return pinned.read_bytes(), str(pinned)
    generic = root / "subprojects" / "mopacc" / "include" / "mopacc.h"
    if generic.is_file():
        return generic.read_bytes(), str(generic)

    if not require_fetch:
        return None, "pinned digest (no local archive; --fetch to diff)"

    data = fetch_archive_header(url, source_hash, directory)
    return data, f"{url}#{directory}/include/mopacc.h"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", default=".")
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args(argv)

    root = Path(args.root).resolve()
    vendored_path = root / "CppCore" / "rgpot" / "MOPACPot" / "mopac_c_abi.h"
    wrap_path = root / "subprojects" / "mopacc.wrap"

    url, source_hash, directory = read_wrap(wrap_path)
    if url != EXPECTED_URL or source_hash != EXPECTED_SOURCE_HASH:
        raise AssertionError(
            "subprojects/mopacc.wrap must fetch "
            f"{EXPECTED_URL} with source_hash {EXPECTED_SOURCE_HASH}"
        )
    vendored = vendored_path.read_bytes()
    actual_sha = hashlib.sha256(vendored).hexdigest()

    upstream, source = load_upstream(
        root, url, source_hash, directory, args.fetch
    )
    if upstream is not None:
        if vendored != upstream:
            diff = "\n".join(
                difflib.unified_diff(
                    upstream.decode("utf-8", errors="replace").splitlines(),
                    vendored.decode("utf-8", errors="replace").splitlines(),
                    fromfile=source,
                    tofile=str(vendored_path.relative_to(root)),
                    lineterm="",
                )
            )
            print(diff, file=sys.stderr)
            raise AssertionError(
                "vendored mopac_c_abi.h diverges from pinned mopacc header"
            )
    if actual_sha != EXPECTED_SHA256:
        raise AssertionError(
            f"vendored mopac_c_abi.h sha256 {actual_sha} != {EXPECTED_SHA256}"
        )
    print(f"ok: mopac_c_abi.h matches {source} ({actual_sha[:12]})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
