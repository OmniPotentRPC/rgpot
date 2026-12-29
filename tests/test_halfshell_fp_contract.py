# Copyright 2023--present rgpot developers
"""The halfshell contraction check reads compile_commands.json."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import check_halfshell_fp_contract as check


def _entry(source: str, *flags: str) -> dict:
    return {
        "directory": "/build",
        "file": f"/src/{source}",
        "arguments": ["g++", "-O3", "-march=x86-64-v3", *flags, "-c", source],
    }


def _all(*flags: str) -> list[dict]:
    return [_entry(src, *flags) for src in check.HALFSHELL]


def test_missing_flag_fails():
    errors = check.problems(_all())
    assert len(errors) == len(check.HALFSHELL)
    assert any("NeighbourList.cc" in error and "0 times" in error for error in errors)
    assert any("Neighbours.cc" in error for error in errors)
    assert any("MinimageWrap.cc" in error for error in errors)


def test_flag_once_passes():
    assert check.problems(_all("-ffp-contract=off")) == []


def test_flag_twice_fails():
    errors = check.problems(_all("-ffp-contract=off", "-ffp-contract=off"))
    assert len(errors) == len(check.HALFSHELL)
    assert all("2 times" in error for error in errors)


def test_clang_cl_override_once_passes():
    assert check.problems(_all("/fp:precise", "/clang:-ffp-contract=off")) == []


def test_both_off_forms_fail():
    errors = check.problems(
        _all("-ffp-contract=off", "/clang:-ffp-contract=off")
    )
    assert errors and all("2 times" in error for error in errors)


def test_absent_source_fails():
    commands = [
        entry
        for entry in _all("-ffp-contract=off")
        if not entry["file"].endswith("/MinimageWrap.cc")
    ]
    errors = check.problems(commands)
    assert errors == [
        "CppCore/rgpot/nlist/MinimageWrap.cc: not in compile_commands.json"
    ]


def test_other_sources_are_ignored():
    commands = _all("-ffp-contract=off")
    commands.append(_entry("CppCore/rgpot/nlist/MinimumImage.cpp"))
    assert check.problems(commands) == []


def test_each_compilation_is_checked():
    once = _entry(check.HALFSHELL[0], "-ffp-contract=off")
    twice = _entry(check.HALFSHELL[0], "-ffp-contract=off", "-ffp-contract=off")
    rest = [
        _entry(src, "-ffp-contract=off")
        for src in check.HALFSHELL
        if src != check.HALFSHELL[0]
    ]
    errors = check.problems([once, twice, *rest])
    assert len(errors) == 1
    assert "compile 2" in errors[0]
    assert "2 times" in errors[0]


def test_main_on_a_database(tmp_path: Path):
    path = tmp_path / "compile_commands.json"
    path.write_text(json.dumps(_all()), encoding="utf-8")
    assert check.main([str(path)]) == 1
    path.write_text(json.dumps(_all("-ffp-contract=off")), encoding="utf-8")
    assert check.main([str(path)]) == 0


def _cl_entry(source: str, *flags: str, compiler: str = "cl.exe") -> dict:
    return {
        "directory": "/build",
        "file": f"/src/{source}",
        "arguments": [compiler, "/c", "/O2", *flags, source],
    }


def _cl_all(*flags: str, compiler: str = "cl.exe") -> list[dict]:
    return [_cl_entry(src, *flags, compiler=compiler) for src in check.HALFSHELL]


def _one_line(capsys) -> str:
    err = capsys.readouterr().err.splitlines()
    assert len(err) == 1
    assert "Traceback" not in err[0]
    return err[0]


def test_cl_fp_precise_once_passes():
    assert check.problems(_cl_all("/fp:precise")) == []


def test_cl_basename_once_passes():
    assert check.problems(_cl_all("/fp:precise", compiler="cl")) == []


def test_cl_compiler_case_once_passes():
    assert check.problems(_cl_all("/fp:precise", compiler="CL.EXE")) == []


def test_cl_fp_strict_once_passes():
    assert check.problems(_cl_all("/fp:strict")) == []


def test_cl_windows_path_precise_once_passes():
    compiler = (
        "C:\\Program Files\\Microsoft Visual Studio\\2022\\BuildTools"
        "\\VC\\Tools\\MSVC\\14.40\\bin\\Hostx64\\x64\\cl.exe"
    )
    assert check.problems(_cl_all("/fp:precise", compiler=compiler)) == []


def test_windows_file_path_matches():
    commands = _cl_all("/fp:precise")
    commands[0]["file"] = "C:\\src\\" + check.HALFSHELL[0].replace("/", "\\")
    assert check.problems(commands) == []


def test_cl_command_string_precise_once_passes():
    commands = []
    for src in check.HALFSHELL:
        commands.append(
            {
                "directory": "/build",
                "file": f"/src/{src}",
                "command": f"cl.exe /c /O2 /fp:precise {src}",
            }
        )
    assert check.problems(commands) == []


def test_cl_fp_precise_twice_fails():
    errors = check.problems(_cl_all("/fp:precise", "/fp:precise"))
    assert len(errors) == len(check.HALFSHELL)
    assert all("2 times" in error for error in errors)


def test_cl_precise_and_strict_fails():
    errors = check.problems(_cl_all("/fp:precise", "/fp:strict"))
    assert errors and all("2 times" in error for error in errors)


def test_cl_precise_plus_gcc_flag_fails():
    errors = check.problems(_cl_all("/fp:precise", "-ffp-contract=off"))
    assert errors and all("2 times" in error for error in errors)


def test_cl_fp_fast_does_not_count():
    errors = check.problems(_cl_all("/fp:fast"))
    assert len(errors) == len(check.HALFSHELL)
    assert all("0 times" in error for error in errors)


def test_gxx_fp_precise_does_not_count():
    errors = check.problems(_all("/fp:precise"))
    assert len(errors) == len(check.HALFSHELL)
    assert all("0 times" in error for error in errors)


def test_clang_cl_precise_alone_fails():
    errors = check.problems(_cl_all("/fp:precise", compiler="clang-cl"))
    assert len(errors) == len(check.HALFSHELL)
    assert all("0 times" in error for error in errors)


def test_clang_cl_strict_alone_fails():
    errors = check.problems(_cl_all("/fp:strict", compiler="clang-cl.exe"))
    assert len(errors) == len(check.HALFSHELL)
    assert all("0 times" in error for error in errors)


def test_clang_cl_override_with_cl_compiler_once():
    commands = _cl_all(
        "/fp:precise",
        "/clang:-ffp-contract=off",
        compiler="clang-cl.exe",
    )
    assert check.problems(commands) == []


def test_missing_database_is_one_line(tmp_path: Path, capsys):
    missing = tmp_path / "compile_commands.json"
    assert check.main([str(missing)]) == 1
    line = _one_line(capsys)
    assert str(missing) in line


def test_bad_json_is_one_line(tmp_path: Path, capsys):
    path = tmp_path / "compile_commands.json"
    path.write_text("{", encoding="utf-8")
    assert check.main([str(path)]) == 1
    line = _one_line(capsys)
    assert "invalid JSON" in line


def test_json_object_is_one_line(tmp_path: Path, capsys):
    path = tmp_path / "compile_commands.json"
    path.write_text("{}", encoding="utf-8")
    assert check.main([str(path)]) == 1
    line = _one_line(capsys)
    assert "not a list" in line


def test_entry_without_file_is_one_line(tmp_path: Path, capsys):
    path = tmp_path / "compile_commands.json"
    path.write_text(
        json.dumps([{"arguments": ["g++", "-c", "x.cc"]}]),
        encoding="utf-8",
    )
    assert check.main([str(path)]) == 1
    line = _one_line(capsys)
    assert "no file" in line


def test_entry_without_arguments_is_one_line(tmp_path: Path, capsys):
    path = tmp_path / "compile_commands.json"
    commands = _all("-ffp-contract=off")
    commands[0] = {"directory": "/build", "file": commands[0]["file"]}
    path.write_text(json.dumps(commands), encoding="utf-8")
    assert check.main([str(path)]) == 1
    line = _one_line(capsys)
    assert "neither arguments nor command" in line
