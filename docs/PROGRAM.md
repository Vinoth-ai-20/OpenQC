# OpenQC Engineering Program

This document persists the multi-milestone engineering plan for OpenQC so any session can continue directly from [WORKLOG.md](WORKLOG.md).

## Program Rules

- Breaking changes are allowed. The first breaking commit bumps to `0.3.0` (`python scripts/bump_version.py --minor`); subsequent commits bump the patch.
- Breaking commits include a `### Breaking` section in `CHANGELOG.md` with migration notes. Results schema `1` stays available via `--results-schema 1`.
- Every milestone ends green: `cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, workspace tests, validation runner, release builds of `openqc` and `openqc-gui`, and all Python/docs/markdown checks.
- Unfinished code stays behind a Cargo feature flag or environment switch.
- Update [WORKLOG.md](WORKLOG.md) whenever a milestone ends or budget runs out.
- New capabilities get `pending_ref` validation rows and `EXPERIMENTAL` banners; features leave `EXPERIMENTAL_METHODS` only through `validation-runner --promote`.
- Reference values come strictly from open-source programs (`PySCF`, `Psi4`, `dftd3-python`, `dftd4-python`, `geomeTRIC`, etc.); never edit references or loosen tolerances.
- Optional LGPL or MPL libraries (`s-dftd3`, `s-dftd4`, `libxc`) are loaded at runtime from the user's installation and are never linked or shipped.

## Pre-Regeneration Items

| ID | Scope | Status |
| :--- | :--- | :--- |
| **P1** | Replace `h2o_b3lyp_d3bj_grad` with dispersion-contribution gradient rows (`OpenQC D3 - OpenQC plain` vs `dftd3-python`, `1e-9 Eh/bohr`) for water and benzene; keep plain B3LYP gradient rows; document PySCF `grid_response=False` `~7e-7` translational-sum residual. | Done (`v0.2.53`) |
| **P2** | Closed-shell DFT GIAO NMR `pending_ref` rows (`pyscf.prop.nmr.rks.NMR`, unpruned `(99,590)`, original Becke): `B3LYP`/`PBE` × 7 mols × `def2-SVP`/`def2-TZVP`; `SVWN5`/`BLYP`/`PBE0` × `H2O`/`CH4` × `def2-SVP` (`0.05 ppm` iso, `0.1 ppm` eigenvalues); export informational `dia()`/`para()`. | Done (`v0.2.54`, awaiting Actions regen) |
| **P3** | Enrich `openqc --capabilities` / `capabilities --json` (version, schema versions, methods, functionals with source, basis sets with element ranges, features with status/guard reasons, optional library status), `docs/CAPABILITIES.md`, and sync test. | Done (`v0.2.55`) |

## Milestones

| ID | Scope | Status |
| :--- | :--- | :--- |
| **M2** | **Density Fitting:** Auxiliary sets from Basis Set Exchange (`def2-universal-JKFIT`, `def2-SVP-RIFIT`, `def2-TZVP-RIFIT`, `def2-TZVPP-RIFIT`, `H-Kr`; `NOTICE` entries); `RI-J`, `RI-JK`, pure-DFT `RI-J`, `RI-MP2`; explicit keyword; `Force`/`Opt`/`Freq`/`NMR`/open-shell/RSH guarded with `UnsupportedFeature`; convergence/fit-quality tests; `pending_ref` rows vs PySCF `density_fit` (`1e-7`). | Implemented (`v0.2.60`, awaiting Actions `PySCF-DF` refs) |
| **M3** | **Functionals & Dispersion:** `XcFunctional` trait wrapping built-ins; runtime `libxc` backend (`OPENQC_LIBXC_LIB`); names for `SCAN`, `r2SCAN`, `CAM-B3LYP`, `wB97X`, `revPBE`, `M06-L`, and `libxc:<name>`; cross-check built-ins vs `libxc` (`1e-10` tables, `1e-9 Eh`); runtime `s-dftd4` backend (`D4`); published `wB97X-D` damped `C6/R^6` pair term verified against two open sources + Psi4 total-energy rows. | Planned |
| **M4** | **Validate Experimental Methods:** `CIS`, `TDA`, `TDDFT` singlets vs PySCF `tdscf` (`1e-6 Eh`, oscillator strengths `1e-4`), `CCSD(T)` and `CASSCF` breadth, `Opt` vs `geomeTRIC`, `TS`/`IRC` checks, RRHO thermochemistry vs PySCF. | Planned |
| **M5** | **Point-Group Symmetry:** Detection (common groups + linear), reorientation, tolerance keywords, symmetrized geometry, orbital irrep labels in `.log` and `results.json`; tests on `H2O`, `NH3`, `CH4`, `C6H6`, `CO2`, `SF6`, and a chiral molecule. | Planned |
| **M6** | **Interfaces:** Results schema `2` (QCSchema-aligned default from `0.3.0`; schema `1` via `--results-schema 1`); `openqc run --qcschema in.json out.json`; Molden and cube CLI writers; `crates/openqc-capi` (`cdylib`) and `python/openqc` (`ctypes` wrapper + tests). | Planned |
| **M7** | **NMR Completion:** TMS referencing (stored per method/basis), chemical shifts in output, NMR in solvent, documented open-shell decision. | Planned |
| **M8** | **Docs & Packaging:** `mdBook` manual in `docs/book` with tutorials, GitHub Pages workflow, `CITATION.cff`, `CODE_OF_CONDUCT.md`, issue/PR templates, Linux CLI `Dockerfile`, conda recipe draft in `packaging/conda`, regenerated README feature table. | Planned |

## Out of Scope (Tracked with Estimates in `docs/ROADMAP_COVERAGE.md`)

- `g` basis functions
- `d` and `f` valence ECPs and elements beyond Kr
- `QZ` basis sets
- Analytic solvent and DFT grid-weight derivatives
- DF nuclear gradients
- XC evaluation speed work
- GPU acceleration & MPI
