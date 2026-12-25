# Coverage Roadmap

This document tracks staged engineering plans for expanding method and property coverage in OpenQC.

## NMR Shielding (GIAO)

Detailed design, equations, memory/cost estimates, angular-momentum analysis, invariant tests, and PySCF validation matrix are documented in [docs/NMR_DESIGN.md](NMR_DESIGN.md).

| Stage | Scope | Prerequisite | Estimate | Status |
| :--- | :--- | :--- | :--- | :--- |
| **Stage 1** | Closed-shell HF GIAO (`S^B`, `T^B`, `V^B`, `G^B[P]`, `dia_GIAO`, direct iterative CPHF, PySCF validation across 7 molecules × 4 bases, tol `0.05 ppm`) | `crates/molecular-integrals/src/giao.rs` | 3–4 weeks | Designed |
| **Stage 2** | Closed-shell DFT GIAO for GGA and hybrid functionals (hybrid $c_x$ scaling, XC response kernel, grid derivatives) | Stage 1 + magnetic XC terms in `dft-core` | 2–3 weeks | Planned |
| **Stage 3** | TMS chemical shift referencing ($\delta = \sigma_{\text{TMS}} - \sigma$); ROHF/UHF open-shell NMR deferred past `v1.x` | Stage 1/2 | 1 week | Planned |
| **Stage 4** | Continuum solvent effects (`SCRF` + GIAO NMR) | Validated solvation module ([SOLVATION_AUDIT.md](SOLVATION_AUDIT.md)) | 1 week | Planned |
