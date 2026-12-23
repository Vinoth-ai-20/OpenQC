#!/usr/bin/env python3
"""Pure-Python Markdown standard checker (S2).

Checks:
- Final newline
- No trailing spaces
- No literal tabs
- At most one H1 heading per file (outside code fences)
- Fenced code blocks specify a language
- Consistent '-' unordered list markers
- Tables have equal column counts on every row (unescaped '|' delimiters)
- Blank lines around headings and fenced code blocks
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXCLUDE_PARTS = {"target", ".git", "node_modules"}


def count_table_columns(line: str) -> int:
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|") and not s.endswith(r"\|"):
        s = s[:-1]
    # Count unescaped '|' separators
    cols = 1
    i = 0
    while i < len(s):
        if s[i] == "\\" and i + 1 < len(s):
            i += 2
            continue
        if s[i] == "|":
            cols += 1
        i += 1
    return cols


def is_table_line(line: str) -> bool:
    s = line.strip()
    return s.startswith("|") and s.endswith("|") and len(s) >= 3


def check_markdown_text(text: str, label: str) -> list[str]:
    issues: list[str] = []
    if "\r" in text:
        issues.append(f"{label}: contains CR (CRLF) line endings; use LF")
    if text and not text.endswith("\n"):
        issues.append(f"{label}: missing final newline")

    lines = text.splitlines()
    in_fence = False
    h1_count = 0
    table_cols: int | None = None

    for idx, line in enumerate(lines, start=1):
        stripped = line.lstrip()
        if stripped.startswith("```"):
            if not in_fence:
                if idx > 1 and lines[idx - 2].strip() != "":
                    issues.append(f"{label}:{idx}: missing blank line before code fence")
                lang = stripped[3:].strip()
                if not lang:
                    issues.append(f"{label}:{idx}: fenced code block missing language")
                in_fence = True
            else:
                in_fence = False
                if idx < len(lines) and lines[idx].strip() != "":
                    issues.append(f"{label}:{idx}: missing blank line after code fence")
            continue

        if in_fence:
            continue

        if line.endswith(" ") or line.endswith("\t"):
            issues.append(f"{label}:{idx}: trailing whitespace")
        if "\t" in line:
            issues.append(f"{label}:{idx}: literal tab character")

        if re.match(r"^# ", line):
            h1_count += 1
        if re.match(r"^#{1,6} ", line):
            if idx > 1 and lines[idx - 2].strip() != "":
                issues.append(f"{label}:{idx}: missing blank line before heading")
            if idx < len(lines) and lines[idx].strip() != "":
                issues.append(f"{label}:{idx}: missing blank line after heading")

        if re.match(r"^(\s*)[*+]\s+", line):
            issues.append(f"{label}:{idx}: use '-' for unordered list markers")

        if is_table_line(line):
            cols = count_table_columns(line)
            if table_cols is None:
                table_cols = cols
            elif cols != table_cols:
                issues.append(
                    f"{label}:{idx}: table row has {cols} columns, expected {table_cols}"
                )
        else:
            table_cols = None

    if h1_count > 1:
        issues.append(f"{label}: found {h1_count} H1 headings (expected at most 1)")
    return issues


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check Markdown files against OpenQC S2 rules.")
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("files", nargs="*", type=Path)
    args = parser.parse_args(argv)

    targets: list[Path]
    if args.files:
        targets = args.files
    else:
        targets = [
            p
            for p in sorted(args.root.rglob("*.md"))
            if not any(part in EXCLUDE_PARTS for part in p.parts)
        ]

    all_issues: list[str] = []
    for path in targets:
        try:
            rel = path.relative_to(args.root)
        except ValueError:
            rel = path
        text = path.read_bytes().decode("utf-8")
        all_issues.extend(check_markdown_text(text, str(rel)))

    if all_issues:
        for issue in all_issues:
            print(issue, file=sys.stderr)
        print(f"\nFound {len(all_issues)} Markdown issue(s) across {len(targets)} file(s).", file=sys.stderr)
        return 1
    print(f"Markdown check passed across {len(targets)} file(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
