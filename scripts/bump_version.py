#!/usr/bin/env python3
"""Bump OpenQC's version (0.2.N -> 0.2.(N+1)) across workspace files and CHANGELOG.md.

Usage:
    python scripts/bump_version.py --note "Short one-line summary" [--section Changed] [--dry-run]
"""

from __future__ import annotations

import argparse
import datetime as dt
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE_VERSION_RE = re.compile(
    r'(\[workspace\.package\][^\[]*?\bversion\s*=\s*")(\d+\.\d+\.\d+)(")',
    re.DOTALL,
)
INTERNAL_DEP_RE = re.compile(
    r'(\{\s*path\s*=\s*"crates/[^"]+"\s*,\s*version\s*=\s*")(\d+\.\d+\.\d+)(")',
)
DOC_MARKER_RE = re.compile(
    r"(?<!`)(<!--\s*version\s*-->)([^<]*?)(<!--\s*/version\s*-->)",
)
PLIST_RE = re.compile(
    r"(<key>CFBundle(?:ShortVersionString|Version)</key>\s*<string>)(\d+\.\d+\.\d+)(</string>)"
)
DESKTOP_RE = re.compile(r"^(Version=)(\d+\.\d+\.\d+)$", re.MULTILINE)
DEB_FALLBACK_RE = re.compile(r"(VERSION=[\"']?|\bdeb_version:\s*[\"']?)(\d+\.\d+\.\d+)([\"']?)")


def parse_version(ver: str) -> tuple[int, int, int]:
    parts = ver.strip().split(".")
    if len(parts) != 3 or not all(p.isdigit() for p in parts):
        raise ValueError(f"Expected X.Y.Z version, got {ver!r}")
    return int(parts[0]), int(parts[1]), int(parts[2])


def next_patch_version(ver: str) -> str:
    major, minor, patch = parse_version(ver)
    return f"{major}.{minor}.{patch + 1}"


def next_minor_version(ver: str) -> str:
    major, minor, _ = parse_version(ver)
    return f"{major}.{minor + 1}.0"


def find_workspace_version(cargo_toml: str) -> str:
    m = WORKSPACE_VERSION_RE.search(cargo_toml)
    if not m:
        raise ValueError("Could not find [workspace.package] version in Cargo.toml")
    return m.group(2)


def update_cargo_toml(content: str, new_ver: str) -> str:
    out, count = WORKSPACE_VERSION_RE.subn(rf"\g<1>{new_ver}\g<3>", content, count=1)
    if count != 1:
        raise ValueError("Failed to update [workspace.package] version in Cargo.toml")
    out = INTERNAL_DEP_RE.sub(rf"\g<1>{new_ver}\g<3>", out)
    return out


def update_doc_markers(content: str, new_ver: str) -> tuple[str, int]:
    def _repl(match: re.Match[str]) -> str:
        prefix, inner, suffix = match.group(1), match.group(2), match.group(3)
        replaced = re.sub(r"\d+\.\d+\.\d+", new_ver, inner)
        if replaced == inner:
            replaced = new_ver
        return f"{prefix}{replaced}{suffix}"

    return DOC_MARKER_RE.subn(_repl, content)


def update_changelog(content: str, new_ver: str, note: str, section: str, date_str: str) -> str:
    header = f"## [{new_ver}] - {date_str}"
    if header in content:
        return content
    entry = f"{header}\n\n### {section}\n\n- {note.strip()}\n"
    m = re.search(r"^## \[", content, flags=re.MULTILINE)
    if m:
        return content[: m.start()] + entry + "\n" + content[m.start() :]
    return content.rstrip() + "\n\n" + entry


def compute_updates(root: Path, note: str, section: str = "Changed", date_str: str | None = None, target_ver: str | None = None, bump_minor: bool = False) -> tuple[str, str, list[tuple[Path, str]]]:
    if date_str is None:
        date_str = dt.date.today().isoformat()
    cargo_path = root / "Cargo.toml"
    cargo_text = cargo_path.read_text(encoding="utf-8")
    old_ver = find_workspace_version(cargo_text)
    if target_ver is not None:
        parse_version(target_ver)
        new_ver = target_ver
    elif bump_minor:
        new_ver = next_minor_version(old_ver)
    else:
        new_ver = next_patch_version(old_ver)

    updates: list[tuple[Path, str]] = []
    new_cargo = update_cargo_toml(cargo_text, new_ver)
    if new_cargo != cargo_text:
        updates.append((cargo_path, new_cargo))

    changelog_path = root / "CHANGELOG.md"
    if changelog_path.is_file():
        cl_text = changelog_path.read_text(encoding="utf-8")
        new_cl = update_changelog(cl_text, new_ver, note, section, date_str)
        if new_cl != cl_text:
            updates.append((changelog_path, new_cl))

    # Update <!-- version -->...<!-- /version --> markers in markdown files
    for md_path in sorted(root.rglob("*.md")):
        if any(part in {"target", ".git", "node_modules"} for part in md_path.parts):
            continue
        text = md_path.read_text(encoding="utf-8")
        if "<!-- version -->" not in text:
            continue
        new_text, n_repl = update_doc_markers(text, new_ver)
        if n_repl > 0 and new_text != text:
            updates.append((md_path, new_text))

    # Optional packaging files if present
    for plist in sorted(root.rglob("Info.plist")):
        if any(part in {"target", ".git"} for part in plist.parts):
            continue
        text = plist.read_text(encoding="utf-8")
        new_text = PLIST_RE.sub(rf"\g<1>{new_ver}\g<3>", text)
        if new_text != text:
            updates.append((plist, new_text))

    for desktop in sorted(root.rglob("*.desktop")):
        if any(part in {"target", ".git"} for part in desktop.parts):
            continue
        text = desktop.read_text(encoding="utf-8")
        new_text = DESKTOP_RE.sub(rf"\g<1>{new_ver}", text)
        if new_text != text:
            updates.append((desktop, new_text))

    wf_dir = root / ".github" / "workflows"
    if wf_dir.is_dir():
        for wf in sorted(wf_dir.glob("*.yml")):
            text = wf.read_text(encoding="utf-8")
            new_text = DEB_FALLBACK_RE.sub(rf"\g<1>{new_ver}\g<3>", text)
            if new_text != text:
                updates.append((wf, new_text))

    return old_ver, new_ver, updates


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Bump OpenQC patch version (0.2.N).")
    parser.add_argument("--note", required=True, help="One-line CHANGELOG entry note.")
    parser.add_argument(
        "--section",
        default="Changed",
        choices=["Added", "Changed", "Fixed", "Breaking"],
        help="CHANGELOG subsection heading.",
    )
    parser.add_argument("--date", default=None, help="Override ISO date (YYYY-MM-DD).")
    parser.add_argument("--minor", action="store_true", help="Bump minor version (X.Y.Z -> X.(Y+1).0).")
    parser.add_argument("--to", default=None, help="Explicit target X.Y.Z version (overrides patch/minor increment).")
    parser.add_argument("--dry-run", action="store_true", help="Print changes without writing.")
    parser.add_argument("--skip-cargo-lock", action="store_true", help="Skip cargo check --offline.")
    parser.add_argument("--root", type=Path, default=ROOT, help="Repository root.")
    args = parser.parse_args(argv)

    old_ver, new_ver, updates = compute_updates(args.root, args.note, args.section, args.date, args.to, args.minor)
    print(f"Version bump: {old_ver} -> {new_ver} ({len(updates)} file(s) to update)")
    for path, _ in updates:
        rel = path.relative_to(args.root)
        print(f"  {'[dry-run] ' if args.dry_run else ''}update {rel}")
    if args.dry_run:
        return 0

    for path, new_text in updates:
        path.write_text(new_text, encoding="utf-8", newline="\n")

    if not args.skip_cargo_lock and (args.root / "Cargo.lock").is_file():
        res = subprocess.run(
            ["cargo", "check", "--workspace", "--offline"],
            cwd=args.root,
            check=False,
        )
        if res.returncode != 0:
            print("WARNING: cargo check --workspace --offline failed; refresh Cargo.lock manually.", file=sys.stderr)
            return res.returncode

    print(f"Commit subject prefix: [v{new_ver}]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
