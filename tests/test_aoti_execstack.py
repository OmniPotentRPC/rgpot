"""PT_GNU_STACK PF_X clearer for Elja AOTI wrapper.so."""

from __future__ import annotations

import struct
import sys
import zipfile
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
from aoti_execstack import (  # noqa: E402
    clear_elf_gnu_stack,
    clear_pt2_execstack,
    elf_needs_gnu_stack_clear,
    prepared_pt2,
)


def _elf64_with_gnu_stack(flags: int) -> bytes:
    data = bytearray(120)
    data[0:4] = b"\x7fELF"
    data[4] = 2
    data[5] = 1
    data[6] = 1
    struct.pack_into("<HHI", data, 16, 3, 62, 1)
    struct.pack_into("<Q", data, 32, 64)
    struct.pack_into("<H", data, 52, 64)
    struct.pack_into("<HH", data, 54, 56, 1)
    struct.pack_into("<II", data, 64, 0x6474E551, flags)
    return bytes(data)


def test_clear_elf_drops_pf_x():
    raw = _elf64_with_gnu_stack(7)
    assert elf_needs_gnu_stack_clear(raw)
    out = clear_elf_gnu_stack(raw)
    assert not elf_needs_gnu_stack_clear(out)
    assert struct.unpack_from("<I", out, 68)[0] == 6


def test_clear_elf_idempotent_on_rw():
    raw = _elf64_with_gnu_stack(6)
    assert clear_elf_gnu_stack(raw) == raw
    assert not elf_needs_gnu_stack_clear(raw)


def test_clear_pt2_rewrites_stored_wrapper(tmp_path: Path):
    pt2 = tmp_path / "elja.pt2"
    so = _elf64_with_gnu_stack(7)
    with zipfile.ZipFile(pt2, "w") as z:
        info = zipfile.ZipInfo("model/foo.wrapper.so")
        info.compress_type = zipfile.ZIP_STORED
        z.writestr(info, so)
        z.writestr("model/data.pkl", b"meta")
    assert clear_pt2_execstack(pt2) is True
    assert clear_pt2_execstack(pt2) is False
    with zipfile.ZipFile(pt2) as z:
        blob = z.read("model/foo.wrapper.so")
    assert not elf_needs_gnu_stack_clear(blob)
    assert struct.unpack_from("<I", blob, 68)[0] == 6


@pytest.mark.parametrize("compression", [zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED])
def test_prepared_package_preserves_the_archive(tmp_path: Path, compression: int):
    source = tmp_path / "compiled.pt2"
    weights = bytes(range(256)) * 8192
    with zipfile.ZipFile(source, "w", compression=compression) as archive:
        archive.comment = b"package"
        archive.writestr("model/wrapper.so", _elf64_with_gnu_stack(7))
        archive.writestr("model/other.so", _elf64_with_gnu_stack(6))
        info = zipfile.ZipInfo("model/weights", date_time=(2024, 12, 6, 19, 2, 4))
        info.external_attr = 0o100640 << 16
        info.comment = b"parameters"
        info.compress_type = compression
        archive.writestr(info, weights)
    original = source.read_bytes()
    source.chmod(0o444)

    with prepared_pt2(source, directory=tmp_path) as ready:
        assert ready != source
        assert ready.name == source.name
        assert source.read_bytes() == original
        with zipfile.ZipFile(source) as before, zipfile.ZipFile(ready) as after:
            assert after.comment == before.comment
            assert after.namelist() == before.namelist()
            for name in before.namelist():
                old, new = before.getinfo(name), after.getinfo(name)
                assert new.date_time == old.date_time
                assert new.comment == old.comment
                assert new.external_attr == old.external_attr
                assert new.compress_type == old.compress_type
                if name == "model/wrapper.so":
                    assert after.read(name) == _elf64_with_gnu_stack(6)
                else:
                    assert after.read(name) == before.read(name)
        with prepared_pt2(ready) as clean:
            assert clean == ready
        # An overlapping reader owns a separate directory and can fail independently.
        with pytest.raises(RuntimeError, match="load failed"):
            with prepared_pt2(source, directory=tmp_path) as other:
                assert other != ready
                assert other.read_bytes() == ready.read_bytes()
                raise RuntimeError("load failed")
        assert not other.parent.exists()
        assert ready.exists()
    assert not ready.parent.exists()
    assert source.read_bytes() == original
    assert list(tmp_path.iterdir()) == [source]


def test_clear_elf_checks_the_whole_table_before_editing():
    multi = bytearray(_elf64_with_gnu_stack(7))
    multi.extend(multi[64:])
    struct.pack_into("<H", multi, 56, 2)
    struct.pack_into("<I", multi, 124, 0x80000007)
    raw = bytes(multi)
    assert clear_elf_gnu_stack(raw[:-1]) == raw[:-1]
    assert not elf_needs_gnu_stack_clear(raw[:-1])
    multi[68] = multi[124] = 6
    assert clear_elf_gnu_stack(raw) == bytes(multi)
