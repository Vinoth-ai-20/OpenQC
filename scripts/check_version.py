#!/usr/bin/env python3
"""Verify that OpenQC version strings agree across Cargo.toml, Cargo.lock, docs, and CHANGELOG.md."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE_VERSION_RE = re.compile(
    r'(\[workspace\.package\][^\[]*?\bversion\s*=\s*")(\d+\.\d+\.\d+)(")',
    re.DOTALL,
)
INTERNAL_DEP_RE = re.compile(
    r'\{\s*path\s*=\s*"crates/([^"]+)"\s*,\s*version\s*=\s*"(\d+\.\d+\.\d+)"'
)
LOCK_PKG_RE = re.compile(
    r'\[\[package\]\]\s*\nname\s*=\s*"([^"]+)"\s*\nversion\s*=\s*"(\d+\.\d+\.\d+)"',
)
DOC_MARKER_RE = re.compile(
    r"(?<!`)<!--\s*version\s*-->(.*?)<!--\s*/version\s*-->",
    re.DOTALL,
)
CHANGELOG_VER_RE = re.compile(r"^## \[(\d+\.\d+\.\d+)\]\s*-\s*\d{4}-\d{2}-\d{2}", re.MULTILINE)


def check_repo(root: Path) -> list[str]:
    errors: list[str] = []
    cargo_path = root / "Cargo.toml"
    if not cargo_path.is_file():
        return [f"Missing {cargo_path}"]
    cargo_text = cargo_path.read_text(encoding="utf-8")
    m = WORKSPACE_VERSION_RE.search(cargo_text)
    if not m:
        return ["Could not find [workspace.package] version in Cargo.toml"]
    ws_ver = m.group(2)

    # Check internal dependency versions in Cargo.toml
    internal_crates: set[str] = set()
    for crate_dir, dep_ver in INTERNAL_DEP_RE.findall(cargo_text):
        internal_crates.add(crate_dir)
        if dep_ver != ws_ver:
            errors.append(f"Cargo.toml dep crates/{crate_dir}: version {dep_ver} != {ws_ver}")

    # Check member Cargo.toml files inherit workspace version
    crates_dir = root / "crates"
    if crates_dir.is_dir():
        for ct in sorted(crates_dir.glob("*/Cargo.toml")):
            text = ct.read_text(encoding="utf-8")
            if re.search(r'^version\s*=\s*"\d+\.\d+\.\d+"', text, flags=re.MULTILINE):
                errors.append(f"{ct.relative_to(root)}: hard-coded version (must use version.workspace = true)")

    # Check Cargo.lock entries for internal workspace crates
    lock_path = root / "Cargo.lock"
    if lock_path.is_file() and crates_dir.is_dir():
        pkg_names = set()
        for ct in sorted(crates_dir.glob("*/Cargo.toml")):
            nm = re.search(r'^name\s*=\s*"([^"]+)"', ct.read_text(encoding="utf-8"), flags=re.MULTILINE)
            if nm:
                pkg_names.add(nm.group(1))
        lock_text = lock_path.read_text(encoding="utf-8")
        for pkg_name, pkg_ver in LOCK_PKG_RE.findall(lock_text):
            if pkg_name in pkg_names and pkg_ver != ws_ver:
                errors.append(f"Cargo.lock {pkg_name}: version {pkg_ver} != {ws_ver}")

    # Check CHANGELOG.md top section matches current version
    cl_path = root / "CHANGELOG.md"
    if not cl_path.is_file():
        errors.append("Missing CHANGELOG.md")
    else:
        cl_text = cl_path.read_text(encoding="utf-8")
        cm = CHANGELOG_VER_RE.search(cl_text)
        if not cm:
            errors.append("CHANGELOG.md missing '## [X.Y.Z] - YYYY-MM-DD' heading")
        elif cm.group(1) != ws_ver:
            errors.append(f"CHANGELOG.md top version {cm.group(1)} != {ws_ver}")

    # Check <!-- version -->...<!-- /version --> markers in markdown files
    for md_path in sorted(root.rglob("*.md")):
        if any(part in {"target", ".git", "node_modules"} for part in md_path.parts):
            continue
        text = md_path.read_text(encoding="utf-8")
        for inner in DOC_MARKER_RE.findall(text):
            found = re.findall(r"\d+\.\d+\.\d+", inner)
            if not found or any(v != ws_ver for v in found):
                errors.append(
                    f"{md_path.relative_to(root)}: <!-- version --> marker has {found!r} != {ws_ver}"
                )

    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Verify OpenQC version consistency.")
    parser.add_argument("--root", type=Path, default=ROOT, help="Repository root.")
    args = parser.parse_args(argv)
    errors = check_repo(args.root)
    if errors:
        for err in errors:
            print(f"ERROR: {err}", file=sys.stderr)
        return 1
    print("Version consistency check passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
