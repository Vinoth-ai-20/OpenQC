# Contributing to OpenQC

## 1. Independence & Open-Source Discipline

- Place any personal real-world output files for local testing inside `tests/local-fixtures/` (gitignored; automated tests skip cleanly when absent).

1. **No Proprietary Code or Assets:** Never copy, extract, or commit proprietary Gaussian binaries, Basis tables, or decompiled code into this repository.
2. **Permissive Dependency Hygiene:** Every crate added to `Cargo.toml` must pass `deny.toml` (`MIT`, `Apache-2.0`, `BSD`, `ISC`, `Zlib`, `Unlicense`). Copyleft (`GPL`/`LGPL`/`AGPL`) crates are prohibited.
3. **Published Theory & Open Basis Data:** Implement scientific methods from peer-reviewed literature and BSD-3-Clause MolSSI Basis Set Exchange snapshots.

## 2. Verification Requirements

Every contribution touching integrals, SCF, DFT, gradients, geometry optimization, frequencies, post-HF/excited states, solvation, or backends must pass:

1. `cargo clippy --workspace --all-targets -- -D warnings`
2. `cargo test --workspace`
3. Finite-difference derivative verification and `python scripts/validate_against_pyscf.py` parity checks where applicable.
4. Honest updates to [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md).
