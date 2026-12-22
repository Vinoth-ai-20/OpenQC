# Contributing to OpenQC

Thank you for contributing to OpenQC. All contributors must follow the standing rules (`S1`–`S4`) documented in [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md).

## Quick Checklist

- Read [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md) for version-per-commit (`S1`), Markdown formatting (`S2`), dual-binary verification (`S3`), and numerical integrity (`S4`).
- Use `python3 scripts/bump_version.py --note "<one line>"` for each commit and prefix the commit subject with `[v0.2.N]`.
- Keep changes independent and grounded in published quantum chemistry literature (never copy proprietary binaries, PDFs, or reference values).
- Run formatting, lint, tests, release smoke tests, and Python checks before opening a pull request.
