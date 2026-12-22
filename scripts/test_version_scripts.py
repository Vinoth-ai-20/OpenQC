#!/usr/bin/env python3
"""Unit tests for scripts/bump_version.py and scripts/check_version.py."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bump_version
import check_version


def make_fixture_repo(td: Path, version: str = "0.2.0") -> None:
    (td / "crates" / "foo").mkdir(parents=True)
    (td / "Cargo.toml").write_text(
        f"""[workspace]
members = ["crates/foo"]

[workspace.package]
version = "{version}"
edition = "2024"

[workspace.dependencies]
foo = {{ path = "crates/foo", version = "{version}" }}
""",
        encoding="utf-8",
    )
    (td / "crates" / "foo" / "Cargo.toml").write_text(
        """[package]
name = "foo"
version.workspace = true
edition.workspace = true
""",
        encoding="utf-8",
    )
    (td / "Cargo.lock").write_text(
        f"""[[package]]
name = "foo"
version = "{version}"
""",
        encoding="utf-8",
    )
    (td / "CHANGELOG.md").write_text(
        f"""# Changelog

## [{version}] - 2026-12-22

### Changed

- Initial entry.
""",
        encoding="utf-8",
    )
    (td / "README.md").write_text(
        f"# Test\n\nVersion: <!-- version -->{version}<!-- /version -->\n",
        encoding="utf-8",
    )


class TestVersionScripts(unittest.TestCase):
    def test_check_passes_on_consistent_repo(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            make_fixture_repo(root, "0.2.0")
            self.assertEqual(check_version.check_repo(root), [])

    def test_bump_dry_run_is_idempotent(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            make_fixture_repo(root, "0.2.0")
            before = (root / "Cargo.toml").read_text(encoding="utf-8")
            rc = bump_version.main(
                ["--root", str(root), "--note", "Test bump", "--dry-run", "--skip-cargo-lock"]
            )
            self.assertEqual(rc, 0)
            self.assertEqual((root / "Cargo.toml").read_text(encoding="utf-8"), before)

    def test_bump_updates_all_files_and_check_detects_lock_mismatch(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            make_fixture_repo(root, "0.2.0")
            rc = bump_version.main(
                [
                    "--root",
                    str(root),
                    "--note",
                    "Added feature",
                    "--section",
                    "Added",
                    "--date",
                    "2026-12-23",
                    "--skip-cargo-lock",
                ]
            )
            self.assertEqual(rc, 0)
            self.assertIn('version = "0.2.1"', (root / "Cargo.toml").read_text(encoding="utf-8"))
            self.assertIn("## [0.2.1] - 2026-12-23", (root / "CHANGELOG.md").read_text(encoding="utf-8"))
            self.assertIn("<!-- version -->0.2.1<!-- /version -->", (root / "README.md").read_text(encoding="utf-8"))
            # Cargo.lock wasn't refreshed because --skip-cargo-lock was passed
            errs = check_version.check_repo(root)
            self.assertTrue(any("Cargo.lock foo" in e for e in errs))
            # Updating Cargo.lock makes check pass
            (root / "Cargo.lock").write_text(
                '[[package]]\nname = "foo"\nversion = "0.2.1"\n', encoding="utf-8"
            )
            self.assertEqual(check_version.check_repo(root), [])


if __name__ == "__main__":
    unittest.main()
