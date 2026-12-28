# Coverage Roadmap

This document tracks staged engineering plans for expanding method and property coverage in OpenQC.

## NMR Shielding (GIAO)

Detailed design, equations, memory/cost estimates, angular-momentum analysis, invariant tests, and PySCF validation matrix are documented in [docs/NMR_DESIGN.md](NMR_DESIGN.md).

| Stage | Scope | Prerequisite | Estimate | Status |
| :--- | :--- | :--- | :--- | :--- |
| **Stage 1A** | One-electron GIAO integrals (`S^B`, `T^B`, `V^B`, `dia_GIAO`, shells up to `f`, Cartesian & spherical) | `crates/molecular-integrals/src/giao.rs` | Done (`v0.2.43`) | **Done** |
| **Stage 1B–D** | Two-electron `G^B[P]`, direct iterative PCG CPHF solver, HF GIAO shielding assembly, invariant/symmetry/Lamb tests | Stage 1A | Done (`v0.2.45`) | **Done (pending PySCF validation)** |
| **Stage 2** | Closed-shell DFT GIAO for GGA and hybrid functionals (hybrid $c_x$ scaling, XC response kernel, grid derivatives) | Stage 1 + magnetic XC terms in `dft-core` | 2–3 weeks | Planned |
| **Stage 3** | TMS chemical shift referencing ($\delta = \sigma_{\text{TMS}} - \sigma$); ROHF/UHF open-shell NMR deferred past `v1.x` | Stage 1/2 | 1 week | Planned |
| **Stage 4** | Continuum solvent effects (`SCRF` + GIAO NMR) | Validated solvation module ([SOLVATION_AUDIT.md](SOLVATION_AUDIT.md)) | 1 week | Planned |
