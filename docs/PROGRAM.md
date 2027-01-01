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
| **M2** | **Density Fitting:** Auxiliary sets from Basis Set Exchange (`def2-universal-JKFIT`, `def2-SVP-RIFIT`, `def2-TZVP-RIFIT`, `def2-TZVPP-RIFIT`, `H-Kr`; `NOTICE` entries); `RI-J`, `RI-JK`, pure-DFT `RI-J`, `RI-MP2`; explicit keyword; `Force`/`Opt`/`Freq`/`NMR`/open-shell/RSH guarded with `UnsupportedFeature`; convergence/fit-quality tests; `6/6` validated vs PySCF `density_fit` (`3.8e-12`–`1.2e-10 Eh`). | Done (`v0.2.62`) |
| **M3** | **Functionals & Dispersion:** `XcFunctionalSpec` trait wrapping built-ins; runtime `libxc` backend (`OPENQC_LIBXC_LIB`, `7.2.2`, `711` functionals; `12/12` rows validated vs PySCF `2.15.1`); runtime `dftd4` (`4.3.1`) backend (`D4`/`D4(2B)`/`D4S`; `7/7` rows validated vs `dftd4-python 4.3.1`); `wB97X-D` damped `C6/R^6` dispersion implemented (`crates/dft-core/src/wb97xd_disp.rs`, zero-diff vs Psi4 & NWChem `Z=1..54`, behind `OPENQC_WB97XD_DISP=1` until 3 Psi4 total-energy `known_mismatch` rows pass). | Done (code & 19/19 refs; 3 Psi4 `wB97X-D` rows `known_mismatch`) |
| **M4** | **Validate Experimental Methods:** `17/19` M4 rows validated & promoted (`10/10` singlet `CIS`/`TDA`/`TDDFT`, `2/2` `CCSD(T)`, `2/2` `CASSCF`, `2/3` `Opt` vs `geomeTRIC`, `1/1` RRHO `ZPE`); `CCSD(T)`, `CASSCF`, and `Excited states (CIS/TD-DFT)` promoted out of `EXPERIMENTAL_METHODS`. Remaining: `c2h6_hf_sto3g_opt_geom` (`+3.998e-6 Eh` convergence threshold vs `geomeTRIC`), `hcn_hnc_ts_hf_sto3g` (reference generated at HCN minimum), and 3 Psi4 `wB97X-D` rows (`-1.01e-8` / `+3.41e-8` / `+3.48e-7 Eh` independent-grid diffs; exporter extended to dump `psi4_dispersion_energy_ha`). | Partial (`200/205` validated) |
| **M5** | **Point-Group Symmetry:** `crates/molecule-model/src/symmetry.rs` (common groups + linear + spherical tops, `Symmetry=Off\|Loose\|Standard\|Tight\|Reorient\|Symmetrize`, `NoSymm`, additive schema-1 `symmetry` field in `results.json`, log report, tests on `H2O`, `NH3`, `CH4`, `C6H6`, `CO2`, `SF6`, chiral `CHBrClF`). Full AO-level irrep projection beyond principal label remains open. | Implemented (`v0.2.65`) |
| **L** | **Large-System Scaling:** Glycine clusters (`4, 8, 12` monomers, `4.5 Å`); **B1** heartbeats & throttled ETA (`v0.2.70`); **B2** hardware-calibrated `openqc estimate` + `OPENQC_MAX_EST_HOURS` (`v0.2.71`, `EST5` within `±22.3%` on `h2o`/`benzene`/`glycine`/`4-mer`); **B3** density-weighted Schwarz (`J`/`K`), streaming pair-row direct SCF, incremental Fock (`v0.2.72`, `< 1e-9 Eh` parity verified); **B4** neighbor-limited Becke (`18 Bohr`, `1.22e-9 Eh`), SSF auto `> 60` atoms (`13.6x` grid speedup), `SuperFine` grid, AO spatial index (`v0.2.73`); **B5** `N=1000–1500` `symmetric_eigh` & DGEMM + memory table (`v0.2.76`); **B6** `USER_GUIDE.md` "Large molecules"; **B7** real `DNA-AGTC_2.gjf` estimate recorded (`137` atoms, `1,382` basis, `SP ~14.1 h`, `Opt ~171.6 h` at `6T`). | Done (`v0.2.77`) |
| **M6** | **Interfaces:** Results schema `2` (QCSchema v1 `AtomicResult` default from `0.3.0`; schema `1` via `--results-schema 1` / `OPENQC_RESULTS_SCHEMA=1`); `openqc run --qcschema in.json out.json`; Molden (`.molden`) writer & `--molden`/`--cube` flags (`2` `pending_ref` rows); CLI subcommand consolidation with deprecated aliases; `crates/openqc-capi` (`cdylib`) & zero-dependency `python/openqc` (`ctypes` wrapper + tests); updated `INTEGRATION_OPENQB.md` & `examples/` schema 1/2 fixtures. | Done (`v0.3.5`) |
| **M7** | **NMR Completion:** Idealized $T_d$ TMS referencing (`NMR=(GIAO, Reference=TMS)`, cached per method/basis/convention/grid, `reference`/`shifts_ppm` in `results.json`, self-zero & additivity tests); experimental `SCRF + GIAO NMR` using solvated SCF orbitals/Fock (`eps=1` matches gas `< 1e-4 ppm`, monotone dielectric shift). Open-shell NMR deferred past `v1.x`. | Done (`v0.3.7`) |
| **M8** | **Docs & Packaging:** `mdBook` manual in `docs/book` with tutorials, GitHub Pages workflow, `CITATION.cff`, `CODE_OF_CONDUCT.md`, issue/PR templates, Linux CLI `Dockerfile`, conda recipe draft in `packaging/conda`, regenerated README feature table. | Planned |

## Out of Scope (Tracked with Estimates in `docs/ROADMAP_COVERAGE.md`)

- `g` basis functions
- `d` and `f` valence ECPs and elements beyond Kr
- `QZ` basis sets
- Analytic solvent and DFT grid-weight derivatives
- DF nuclear gradients
- XC evaluation speed work
- GPU acceleration & MPI
