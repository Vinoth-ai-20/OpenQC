# OpenQC Architecture

## Workspace Crate Map

| Crate | Responsibility |
|---|---|
| `quantum-types` | Shared types, error enum, cancellation flags, `StageTimers` |
| `molecule-model` | Atoms, coordinates, nuclear repulsion, symmetry helpers |
| `basis-sets` | MolSSI BSE built-in basis sets, `Gen`/`GenECP` parser, spherical transforms |
| `linear-algebra` | `Matrix64`, symmetric eigensolvers, `matmul_slice_seq` / `matmul_at_b_slice_seq` |
| `compute-backend` | CPU reference backend, optional CUDA runtime loader, OS RAM detection |
| `molecular-integrals` | 1e integrals, Boys function, Schwarz screening, ERI kernels, `InCoreEriCache`, ECP, 2e gradients |
| `scf-core` | `RHF`, `UHF`, `ROHF`, DIIS, SAD initial guess, overlap-projected orbital reuse |
| `dft-core` | Grids (Treutler-Ahlrichs M4, Becke 1988, Lebedev), AO precompute/recompute, LDA/GGA/mGGA/RSH XC, XC gradients |
| `gradients` | Analytical nuclear gradient assembly |
| `geometry-optimizer` | Trust-radius BFGS, `Opt=ML`, `Opt=TS`, `QST2`/`QST3`, `Scan`, `IRC` |
| `vibrations` | Semi-numerical Hessians, harmonic frequencies, thermochemistry |
| `correlation-methods` | `MP2`, `UMP2`, `CCSD`, `CCSD(T)`, `CASSCF`, `CIS`, `TD-DFT` |
| `solvation` | SwiG cavity PCM (`C-PCM`, `IEF-PCM`, `COSMO`, `SMD`) |
| `input-parser` | Gaussian-style `.gjf`/`.com` parser and `EXPERIMENTAL_METHODS` registry |
| `output-writer` | `.log`, `.fchk`, `.ochk`, and `.cube` writers |
| `job-runner` | Execution orchestration, `RuntimeResourceBudget`, thread pool cache, subprocess-free telemetry |
| `engine-cli` | `openqc` CLI, JSON-RPC 2.0 stdio server, `--runtime-probe` |
| `openqc-gui` | `eframe`/`egui` desktop workbench (`openqc-gui`) |
| `validation-fixtures` | Shared validation helpers |
| `validation-runner` | Validation matrix runner, report/README table generator, sync gates |

## SCF Execution Flow

1. Parse input deck (`input-parser`) and build `RuntimeResourceBudget` (`job-runner`).
2. Compute 1e integrals (`S`, `T`, `V`, optional `V_ecp`) and orthogonalizer `X`.
3. Compute Schwarz bounds and (when within budget) build `InCoreEriCache`.
4. For DFT, build unpruned `(99, 590)` Becke-Treutler-Lebedev grid and `PrecomputedGridAo` (cached or recompute fallback).
5. Form initial guess (`SAD` or overlap-projected occupied orbitals from prior geometry).
6. Iterate Fock build (`contract_j`, `contract_jk`, or `contract_jk_spin_pair` for cached path; direct J/K on fallback), DIIS extrapolation, and diagonalization until convergence criteria are met.

## ERI and AO Caches

- **`InCoreEriCache`:** Stores Schwarz-screened unique 8-fold shell-quartet blocks. Off-diagonal blocks use branch-free, pre-scaled density gathers and unit-stride `d` inner loops with half-symmetric accumulation symmetrized once per cycle. Pure functionals call `contract_j` (no `K`); `UHF`, `UKS`, and `ROHF` call `contract_jk_spin_pair` in a single pass.
- **`PrecomputedGridAo`:** Stores Morton-ordered compact grid batches with radial screening (`1e-12`). Uses `PrecompShell` precomputed normalization constants and straight-line `s`/`p`/`d` fast paths shared by both cached precompute and recompute fallback.

## AVX2+FMA Runtime Dispatch

Hot kernels in `molecular-integrals` (`two_electron.rs`) and `dft-core` (`ks.rs`, `grad.rs`) dispatch to `#[target_feature(enable = "avx2,fma")]` wrappers guarded by `is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma")`. Set `OPENQC_NO_AVX2=1` to force generic fallback kernels.

## Split Convergence Criteria

- **Energy-only single points (`RHF`, `UHF`, `ROHF`, `RKS`, `UKS`):** `|dE| < 1e-9 Eh` and `max|[F,D]| < 1e-5`.
- **`Force`, `Opt`, `Freq`, `IRC`, `Scan`, `NMR`, and post-SCF methods:** `RMS(dP) < 1e-8` and `max|[F,D]| < 1e-6`.
