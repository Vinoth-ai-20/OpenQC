# Dependency and Open-Source Licence Audit

**Goal:** Ensure `OpenQC-RS` can be cleanly published as a permissive open-source project (`MIT` or `Apache-2.0`) without accidental GPL/AGPL contamination or proprietary asset leakage.

---

## 1. Evaluated Dependencies & Verified Licences

| Library / Crate | Role | Verified Licence | Copyleft Risk? | Integration Strategy |
|---|---|---|---|---|
| **`faer`** / `faer-ext` | Pure-Rust dense linear algebra, eigensolvers, Cholesky | **MIT** | None (Permissive) | **Core default** linear algebra engine |
| **`nalgebra`** | Small fixed-size 3D vectors/matrices (geometry, $B$-matrix) | **Apache-2.0** | None (Permissive) | Core geometry math |
| **`pulp`** | Safe Rust runtime SIMD dispatch (`AVX2`, `AVX-512`, `NEON`) | **MIT** | None (Permissive) | Pure-Rust integral & grid SIMD |
| **`rayon`** | Work-stealing CPU thread parallelism | **MIT OR Apache-2.0** | None (Permissive) | Core CPU parallelism |
| **`serde` / `serde_json`** | Checkpoint, BSE JSON, JSON-RPC 2.0 serialization | **MIT OR Apache-2.0** | None (Permissive) | Core I/O & RPC |
| **`tracing` / `tracing-subscriber`** | Structured diagnostics & SCF telemetry | **MIT** | None (Permissive) | Core logging |
| **`thiserror`** | Typed library errors | **MIT OR Apache-2.0** | None (Permissive) | Core error hierarchy |
| **`criterion`** | Statistical micro-benchmarking (`dev-dependency`) | **MIT OR Apache-2.0** | None (Permissive) | Dev/CI benchmarks |
| **`Basis Set Exchange` (BSE JSON)** | Standard GTO basis set library | **BSD-3-Clause** | None (Permissive; retain copyright notice) | Bundle vetted JSON snapshots w/ NOTICE |
| **`libcint`** (C) / `libcint` Rust FFI | Analytical 1e-/2e- GTO integrals (used by PySCF) | **Apache-2.0** *(recent releases; check exact version tag — older versions were BSD-2-Clause)* | None (Permissive) | Optional or Phase 2 accelerated integral backend; verify exact tag `LICENSE` file before vendoring |
| **`libecpint`** (C++) | Effective Core Potential (ECP) integrals | **MIT** | None (Permissive) | Phase 4c ECP support (optional C++ FFI or clean-room Rust port) |
| **`libxc`** (C) | 600+ DFT exchange-correlation functionals | **MPL-2.0** (Weak file-level copyleft) | **Low** (dynamic linking or unmodified files OK; modifications to `libxc` source files must stay MPL-2.0) | Feature-gated `--features libxc` (or dynamic load); write pure-Rust LDA/PBE/BLYP/B3LYP for zero-C default build |
| **`simple-dftd3`** (Fortran/C) | Grimme D3/D3BJ dispersion | **LGPL-3.0-or-later** | **Medium** (requires dynamic linking or source-relinkability for proprietary downstream users; incompatible with static-only pure-MIT distribution unless dynamically linked or cleanly separated) | **Avoid static linking** in permissive core; either implement clean-room Rust D3 from Grimme's published equations/parameters or load dynamically behind optional feature flag |
| **`openblas-src`** | Optional external BLAS/LAPACK | **BSD-3-Clause** | None (Permissive) | Optional `--features system-blas` |
| **`cudarc` / `wgpu` / `ash` / `cubecl`** | GPU compute backends | **MIT OR Apache-2.0** | None (Permissive) | Phase 5 GPU backends |
| **`rustint-qc`** | Pure-Rust `libcint` port on crates.io | *Check repo LICENSE manually* | **Unverified** (SPDX field missing on crates.io summary) | **Do not adopt** unless upstream LICENSE file is explicitly verified |
| **PySCF / Psi4** | Reference validation suites | `Apache-2.0` / `LGPL-3.0` | **Test-only external tools** (not linked into Rust binary!) | External CI validation scripts only |

---

## 2. Recommended Project Licence for `OpenQC-RS`

- **Recommendation:** **Dual-licensed `MIT OR Apache-2.0`** (matching standard Rust ecosystem crates like `rayon`/`serde`/`cudarc`, and compatible with `GaussView-OSS`'s `MIT` licence!).
- **Why not GPL-3.0?** Many universities, national labs, and downstream molecular workbenches (`GaussView-OSS` is `MIT`) prefer permissive licensing so the library crate (`openqc-core`) can be embedded freely without forcing viral copyleft across the entire desktop app.
- **Compliance Discipline:** Run `cargo deny check licenses` (via `deny.toml`, just as `GaussView-OSS` does!) in CI on every PR to block accidental GPL/LGPL/unlicensed crate pulls.
- **Clean IP Boundary:** Zero files, binaries, constants tables extracted from `Setup.exe`, or Gaussian/GaussView assets may ever enter the repository.
