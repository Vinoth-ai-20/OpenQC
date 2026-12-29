#!/usr/bin/env python3
"""Verify that every documented OPENQC_* env var and CLI flag in docs/ENVIRONMENT_VARIABLES.md exists in crates/."""

from __future__ import annotations

import json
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


def check_basis_notice(root: Path) -> list[str]:
    notice_path = root / "crates" / "basis-sets" / "NOTICE"
    data_dir = root / "crates" / "basis-sets" / "data"
    if not notice_path.is_file():
        return [f"Missing {notice_path.relative_to(root)}"]
    notice_text = notice_path.read_text(encoding="utf-8", errors="ignore")
    errors: list[str] = []
    for json_path in sorted(data_dir.glob("*.json")):
        try:
            payload = json.loads(json_path.read_text(encoding="utf-8"))
        except Exception as exc:
            errors.append(f"Invalid JSON in {json_path.relative_to(root)}: {exc}")
            continue
        meta = payload.get("openqc_metadata")
        if not isinstance(meta, dict):
            continue
        canon = meta.get("canonical_name")
        if not canon:
            errors.append(f"{json_path.name} has openqc_metadata without canonical_name")
            continue
        expected_header = f"### {canon} (data/{json_path.name})"
        if expected_header not in notice_text:
            errors.append(
                f"crates/basis-sets/NOTICE is missing header '{expected_header}' for {json_path.name}"
            )
    return errors


def main() -> int:
    errors = check_docs(ROOT) + check_basis_notice(ROOT)
    if errors:
        for err in errors:
            print(f"ERROR: {err}", file=sys.stderr)
        return 1
    ref_dir = ROOT / "validation" / "reference"
    if ref_dir.is_dir():
        non_json = [
            p.name
            for p in sorted(ref_dir.iterdir())
            if p.is_file() and p.suffix.lower() != ".json"
        ]
        if non_json:
            print(f"ERROR: non-JSON file(s) in validation/reference/: {non_json}")
            return 1
    print("Docs env/flag, basis NOTICE, and validation/reference verification passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
