#!/usr/bin/env python3
"""Clear obsolete executable stack requests in AOTInductor packages."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "aoti" / "src"))
from rgpot_aoti import (  # noqa: E402
    clear_elf_gnu_stack,
    clear_pt2_execstack,
    elf_needs_gnu_stack_clear,
    load_aoti,
    main,
    prepared_pt2,
)

__all__ = [
    "clear_elf_gnu_stack",
    "clear_pt2_execstack",
    "elf_needs_gnu_stack_clear",
    "load_aoti",
    "main",
    "prepared_pt2",
]

if __name__ == "__main__":
    sys.exit(main())
