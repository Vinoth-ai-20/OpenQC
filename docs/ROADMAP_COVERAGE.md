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

## Out-of-Scope Items (Estimates)

Tracked per [PROGRAM.md](PROGRAM.md):

| Item | Effort Estimate | Notes |
| :--- | :--- | :--- |
| `g` basis functions | 3–4 weeks | Requires higher-order McMurchie–Davidson/OS recurrences, Boys order up to 16, spherical `9g` transforms |
| `d`/`f` valence ECPs and elements beyond Kr | 3–5 weeks | Relativistic/scalar-ECP basis coverage, higher angular projector quadrature, validation suite |
| `QZ` basis sets | 1–2 weeks | Depends on `g` functions for `cc-pVQZ`/`def2-QZVP` |
| Analytic solvent (PCM/SwiG) nuclear gradients | 2–3 weeks | Cavity-area and switching-function derivatives (`docs/SOLVATION_AUDIT.md` section E2) |
| Analytic DFT grid-weight (Becke) derivatives | 1–2 weeks | Eliminates `~7e-7 Eh/bohr` residual (`docs/DFT_GRID_RESPONSE.md`) |
| Density-fitting nuclear gradients | 2–3 weeks | Design complete: [DF_GRADIENT_DESIGN.md](DF_GRADIENT_DESIGN.md) (4-stage plan; 2c/3c derivatives, no CPHF) |
| Semi-numerical exchange (COSX / `sgx`) | 4.5–6.5 weeks | Design complete: [COSX_DESIGN.md](COSX_DESIGN.md) (4.5 weeks energy-only, +2 weeks gradients; PySCF `sgx` validation) |
| XC evaluation speed optimization | 2–3 weeks | SIMD/batching overhaul for `xc_evaluation` and `gradient_xc` |
| GPU acceleration (CUDA/ROCm/Vulkan) | 4–8 weeks | Optional backend; CPU stays reference |
| Multi-node MPI parallelism | 4–6 weeks | Distributed ERI/DF and grid reductions |
