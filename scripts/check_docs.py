#!/usr/bin/env python3
"""Verify that every documented OPENQC_* env var and CLI flag in docs/ENVIRONMENT_VARIABLES.md exists in crates/."""

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def collect_code_corpus(root: Path) -> str:
    parts: list[str] = []
    for path in sorted((root / "crates").rglob("*.rs")):
        parts.append(path.read_text(encoding="utf-8", errors="ignore"))
    return "\n".join(parts)


def check_docs(root: Path) -> list[str]:
    doc_path = root / "docs" / "ENVIRONMENT_VARIABLES.md"
    if not doc_path.is_file():
        return [f"Missing {doc_path.relative_to(root)}"]
    text = doc_path.read_text(encoding="utf-8")
    corpus = collect_code_corpus(root)
    errors: list[str] = []

    env_vars = sorted(set(re.findall(r"`(OPENQC_[A-Z0-9_]+)`", text)))
    for var in env_vars:
        if var not in corpus:
            errors.append(f"docs/ENVIRONMENT_VARIABLES.md documents env var `{var}` not found in crates/")

    flags = sorted(set(re.findall(r"`(--[a-z][a-z0-9-]*)`", text)))
    for flag in flags:
        if f'"{flag}"' not in corpus:
            errors.append(f"docs/ENVIRONMENT_VARIABLES.md documents CLI flag `{flag}` not found in crates/")

    return errors


def main() -> int:
    errors = check_docs(ROOT)
    if errors:
        for err in errors:
            print(f"ERROR: {err}", file=sys.stderr)
        return 1
    print("Docs env/flag verification passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
