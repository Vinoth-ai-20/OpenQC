# Algorithm Dependency Map & Cargo Workspace Architecture

This document defines the strict Directed Acyclic Graph (DAG) of algorithms and proposed Rust crates for `OpenQC-RS`. Rather than blindly creating 35 empty crates upfront, we group responsibilities into **clean, well-bounded crates** added progressively by phase.

---

## 1. Algorithmic Data-Flow Graph

```mermaid
flowchart TD
    Input["Input (.gjf / .com / JSON-RPC)"] --> Parser["input-parser (Link0, Route AST, Geometry, Charge/Mult)"]
    Parser --> Mol["molecule-model (Atoms in Bohr, Units, Symmetry)"]
    Parser --> Basis["basis-sets (BSE JSON, Shell Contractions, Norm)"]
    Mol --> OneE["one-electron-integrals (S, T, V_ne, Dipole)"]
    Basis --> OneE
    Mol --> TwoE["two-electron-integrals (Schwarz, ERIs, RI-DF)"]
    Basis --> TwoE
    OneE --> LinAlg["linear-algebra (faer / BLAS / Eigensolver)"]
    LinAlg --> Ortho["S^-1/2 Orthogonalization & Initial Guess"]
    Ortho --> SCF["scf-core (DIIS, Damping, Level-Shift, Convergence)"]
    TwoE --> Fock["Fock Builder (CPU Rayon / GPU Backend)"]
    SCF --> Fock
    Fock --> HF["hartree-fock (RHF / UHF / ROHF)"]
    Fock --> DFT["dft-core (Becke-Lebedev Grids + XC Functionals + D3)"]
    HF --> Props["molecular-properties (Charges, Dipole, Cubes)"]
    DFT --> Props
    HF --> Corr["correlation-methods (MP2, CCSD) & excited-states (CIS, TD-DFT)"]
    DFT --> Corr
    HF --> Grad["gradients (Analytical dE/dR)"]
    DFT --> Grad
    Grad --> Opt["geometry-optimizer (Redundant Internals, BFGS/RFO)"]
    Opt --> SCF
    Grad --> Hess["hessian & vibrations (Frequencies, IR, RRHO Thermo)"]
    Props --> Out["output-writer (.log, .fchk, .cub, JSON events)"]
    SCF --> Chk["checkpoint (Native JSON/Binary + .fchk export)"]
```

---

## 2. Proposed Crate Layout (Phased Creation — No Premature Boilerplate)

### Tier 1: Foundation & Phase 2–3 MVP Crates (Create First)
| Crate | Responsibility | Key Dependencies |
|---|---|---|
| `quantum-types` | Units (`Bohr`, `Angstrom`, `Hartree`), physical constants (CODATA), `Element`, spin/charge types, `EngineError` | `thiserror`, `serde` |
| `molecule-model` | `Molecule`, `Atom`, nuclear repulsion, center-of-mass, Z-matrix → Cartesian conversion | `quantum-types` |
| `basis-sets` | Contracted shell model (`Shell`, `BasisSet`), BSE JSON loader, Cartesian/Spherical normalization, `Gen` parser | `quantum-types`, `serde_json` |
| `linear-algebra` | Pure-Rust `faer` matrix wrapper, symmetric/canonical $S^{-1/2}$, eigensolver, Cholesky, optional BLAS trait | `faer`, `rayon` |
| `molecular-integrals` | Unified 1e- ($S, T, V_{ne}$, dipole) and 2e- ERI traits + Schwarz bounds; hosts pure-Rust OS/HGP and optional `libcint` FFI feature | `quantum-types`, `basis-sets`, `rayon` |
| `compute-backend` | Hardware discovery (`BackendCapabilities`), `ComputeBackend` trait, CPU reference backend (Phase 2), GPU dispatch router (Phase 5) | `linear-algebra`, `molecular-integrals` |
| `scf-core` | RHF/UHF SCF driver, `Hcore` & SAD guess, Pulay DIIS, damping, level-shifting, convergence checks, Mulliken/dipole | `compute-backend`, `linear-algebra` |
| `input-parser` | Gaussian `.gjf`/`.com` Link 0 + Route + Molecule + `ModRedundant`/`Gen` parser with strict unsupported-keyword errors | `quantum-types`, `molecule-model` |
| `output-writer` | OpenQC-RS `.log` text writer, `.fchk` ASCII exporter, `.cub` volumetric writer, native checkpoint serializer | `scf-core`, `serde_json` |
| `engine-cli` / `engine-api` | CLI binary (`openqc`), JSON-RPC 2.0 stdio server (`openqc --rpc`), job lifecycle & cancellation | `input-parser`, `scf-core`, `output-writer`, `tracing` |

### Tier 2: Phase 4 Scientific Expansion Crates (Add When Phase 3 Validates)
- `dft-core`: Becke-Lebedev numerical grid generator, XC evaluation trait (`libxc` / native Rust), Grimme D3/D3BJ.
- `gradients` & `geometry-optimizer`: Analytical 1e-/2e-/XC nuclear gradients, Wilson $B$-matrix redundant internals, L-BFGS / RFO / TS / IRC.
- `vibrations`: Hessian assembly, Eckart projection, normal modes, IR intensities, RRHO thermochemistry.
- `correlation-methods` & `excited-states`: MP2 / RI-MP2, CIS / TD-DFT (Davidson), CCSD.
- `solvent-models`: IEF-PCM / CPCM / SMD smooth surface tessellation.

### Tier 3: Phase 5 Hardware Acceleration Crates (Add After CPU Reference)
- `gpu-cuda` (`cudarc` + custom CUDA kernels / cuBLAS)
- `gpu-vulkan` (`ash` SPIR-V compute with explicit `shaderFloat64` check)
- `gpu-metal` (`metal` / `objc2-metal` for Apple Silicon FP32/CPU-hybrid workflows)
- `gpu-hip` (ROCm/HIP FFI for AMD Instinct/Radeon Linux/Windows)

---

## 3. Architectural Isolation Guarantees

1. **Zero UI coupling:** None of the core crates depend on `egui`, `wgpu` rendering, or `GaussView-OSS` UI crates.
2. **Zero GPU leakage into math:** `scf-core` and `dft-core` call abstract `ComputeBackend` operations (`build_fock`, `eval_xc_grid`, `symmetric_eigh`), never raw CUDA pointers.
3. **Strict error propagation:** Unsupported route keywords, basis sets, or precision fallbacks return typed errors (`UnsupportedFeature`, `ConvergenceFailed`, `CapabilityMismatch`)—never silent wrong numbers.
