# Coverage Roadmap

This document tracks staged engineering plans for expanding method and property coverage in OpenQC.

## NMR Shielding (GIAO)

Detailed design, equations, memory/cost estimates, angular-momentum analysis, invariant tests, and PySCF validation matrix are documented in [docs/NMR_DESIGN.md](NMR_DESIGN.md).

| Stage | Scope | Prerequisite | Estimate | Status |
| :--- | :--- | :--- | :--- | :--- |
| **Stage 1A** | One-electron GIAO integrals (`S^B`, `T^B`, `V^B`, `dia_GIAO`, shells up to `f`, Cartesian & spherical) | `crates/molecular-integrals/src/giao.rs` | Done (`v0.2.43`) | **Done** |
| **Stage 1B–D** | Two-electron `G^B[P]`, direct iterative PCG CPHF solver, HF GIAO shielding assembly, invariant/symmetry/Lamb tests | Stage 1A | Done (`v0.2.45`) | **Done (pending PySCF validation)** |
| **Stage 2** | Closed-shell DFT GIAO for LDA, GGA, and global hybrid functionals (`SVWN5`, `PBE`, `BLYP`, `B3LYP`, `PBE0`; London-phase $\tilde{V}^{\text{xc}, B_\beta}$ + hybrid $c_x$ scaling; meta-GGA & RSH guarded) | Stage 1 + `crates/dft-core/src/nmr_giao.rs` | Done (`v0.2.48`) | **Done (pending PySCF validation)** |
| **Stage 3** | TMS chemical shift referencing ($\delta = \sigma_{\text{TMS}} - \sigma$); ROHF/UHF open-shell NMR deferred past `v1.x` | Stage 1/2 | 1 week | Planned |
| **Stage 4** | Continuum solvent effects (`SCRF` + GIAO NMR) | Validated solvation module ([SOLVATION_AUDIT.md](SOLVATION_AUDIT.md)) | 1 week | Planned |
