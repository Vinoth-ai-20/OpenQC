# Development Guide and Standing Rules

This document defines the standing engineering rules (`S1`–`S4`) that govern all OpenQC commits, builds, tests, and documentation.

## Program Rules

- Follow the milestone plan in [PROGRAM.md](PROGRAM.md), [ROADMAP_COVERAGE.md](ROADMAP_COVERAGE.md), and [NMR_DESIGN.md](NMR_DESIGN.md) in order; record progress and remaining items in [WORKLOG.md](WORKLOG.md) at the end of every milestone.
- Breaking changes are allowed: the first breaking commit bumps to `0.3.0` (`python scripts/bump_version.py --minor`), subsequent commits bump the patch, `CHANGELOG.md` includes a `### Breaking` section with migration notes, and results schema `1` stays available via `--results-schema 1`.
- Every milestone ends green (`fmt`, `clippy -D warnings`, workspace tests, validation runner, release builds of `openqc` and `openqc-gui`, and all check scripts).
- Unfinished code stays behind a Cargo feature flag or environment switch.
- Stop cleanly at the end of a milestone (or when budget runs out) with `docs/WORKLOG.md` updated so the next session can continue without guesswork.
- Never loosen a tolerance or edit a committed reference JSON to make a row pass.
- Never make unrequested numerical changes during validation or triage steps.
- Never label an approximation or unvalidated method as validated; keep unvalidated features in `EXPERIMENTAL_METHODS` until external reference rows pass and are promoted through `validation-runner --promote`.
- Reference values come only from open-source programs. Optional LGPL/MPL libraries (`s-dftd3`, `s-dftd4`, `libxc`) are loaded at runtime from the user's installation and are never linked or shipped.
- All new validation properties must reject missing, empty, non-finite, or length-mismatched values as errors (never fold to zero) and include unit tests using fabricated inputs.
- Commit locally with `[vX.Y.Z]` after bumping the version via `scripts/bump_version.py`; never push or tag automatically.

## Standing Rules

### S1. Version Per Commit (`0.2.N`)

- The workspace version is `0.2.N`. Every commit increments `N` by one.
- Run `python scripts/bump_version.py --note "<one line>" --section Added|Changed|Fixed` before committing.
- The bump script updates `[workspace.package]` version and internal dependency versions in `Cargo.toml`, refreshes `Cargo.lock` offline (`cargo check --workspace --offline`), updates `CHANGELOG.md` (adds a new `## [0.2.N] - YYYY-MM-DD` section without editing older sections), updates any `<!-- version -->...<!-- /version -->` doc markers, and updates packaging files (`Info.plist`, `.desktop`, DEB fallbacks) when present.
- All member crates inherit `version.workspace = true`.
- Commit subjects start with `[v0.2.N]`. Never bump twice in one commit.
- Binaries print `<name> 0.2.N (git <short-hash>[+dirty])` via `build.rs`.
- `RELEASE_NOTES.md` stays version-neutral.
- CI runs `scripts/check_version.py` and `scripts/test_version_scripts.py`.

### S2. Markdown Standard

- All `.md` files follow `markdownlint` defaults with line length (`MD013`) disabled:
  - One H1 heading per file.
  - Blank lines around headings, lists, tables, and fenced code blocks.
  - Language identifier on every fenced code block.
  - Consistent `-` unordered list markers.
  - No trailing spaces, no literal tabs, LF line endings (`\n`), final newline.
  - Equal column count on every row of a table, escaping any literal pipe inside a cell as `\|`.
- Configuration lives in `.markdownlint-cli2.jsonc`.
- CI runs both `markdownlint-cli2` and `scripts/check_markdown.py`.

### S3. Always Build Both Binaries

- Every verification run builds both `openqc` and `openqc-gui` in release mode (`cargo build --release --locked --bin openqc --bin openqc-gui`) and smoke-tests:
  - `openqc --version`
  - `openqc-gui --version`
- `cargo test -p openqc-gui` runs with the workspace tests.
- CI includes a `build-gui` job (Linux with desktop dependencies, and Windows) running `cargo build --release --locked --workspace`.

### S4. Numerical Integrity & Hard Rules

- All 41 validation rows in `validation/matrix.toml` must pass.
- No row's measured difference may shift by more than `1e-9`.
- Never loosen a tolerance or edit a committed reference JSON.
- The CPU execution path is the reference implementation; GPU acceleration is optional.
- No C dependencies or custom allocator crates.
- `unsafe` is restricted to architecture dispatch wrappers and MXCSR setup, each with a `// SAFETY:` comment.
- One logical change per commit. Never push or tag automatically. Report anything not run.
- Benchmark comparisons require passing the calibration guard in `benchmarks/generate_report.py`.

## Copying Reference Artifacts

Use `scripts/copy_references.ps1` to safely unpack GitHub Actions validation artifacts:

```powershell
powershell -ExecutionPolicy Bypass -File scripts/copy_references.ps1 -Zip path\to\artifact.zip
```

By default, it extracts to a temporary folder, skips non-`.json` files, scans logs for `Traceback` or `Error:`, and copies **only** new reference files without overwriting existing ones. Do not overwrite existing references with re-runs: runner microarchitecture changes (`x86_64_v3` vs `x86_64_v4`) cause ULP-level noise up to `2e-8`. Pass `-Overwrite` only when intentionally regenerating references after a script or dependency fix.

## Verification Commands

```bash
cargo fmt --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace --locked
cargo build --release --locked --bin openqc --bin openqc-gui
./target/release/openqc --version
./target/release/openqc-gui --version
cargo run --release --locked -p validation-runner -- --slow
python3 scripts/check_version.py
python3 scripts/check_docs.py
python3 scripts/check_markdown.py
python3 benchmarks/run_benchmarks.py --quick   # before every performance commit
```

## CI Jobs (`.github/workflows/ci.yml`)

| Job | Purpose |
|---|---|
| `rust-check` | `fmt`, `clippy -D warnings`, full workspace tests, release build of `openqc` and `openqc-gui` (`ubuntu-latest`, `windows-latest`; macOS paused until `v1.0.0`, see `docs/PLATFORMS.md`) |
| `validation-matrix` | Python reference-conversion tests and release `validation-runner` fast matrix |
| `deny-audit` | `cargo-deny` license, ban, and source audit |
| `generic-no-avx2-tests` | `molecular-integrals` and `dft-core` tests with `OPENQC_NO_AVX2=1` |
| `aarch64-check` | Cross-compilation `cargo check` for `aarch64-unknown-linux-gnu` |
| `build-gui` | Full workspace release build + `--version` smoke tests on Linux and Windows |
| `checks-python-and-docs` | `check_version.py`, `test_version_scripts.py`, `check_docs.py`, `check_markdown.py` |
| `markdownlint` | `markdownlint-cli2` over all `.md` files |
