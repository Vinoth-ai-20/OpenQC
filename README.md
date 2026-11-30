# OpenQC-RS

**Independent, Open-Source, Pure-Rust Quantum Chemistry Computational Engine (`MIT OR Apache-2.0`)**

OpenQC-RS is an independently developed computational chemistry engine inspired by documented electronic structure workflows and validated against PySCF 2.15.1 and official Gaussian reference format samples. It provides a modular Rust library suite, a headless CLI (`openqc`), a JSON-RPC 2.0 streaming daemon (`openqc --rpc`), a Gaussian-16W-style desktop control & batch GUI (`openqc-gui`), and first-class integration with `Molecular-Workbench` (`GaussView-OSS`).

> **Disclaimer:** OpenQC-RS is an independent open-source project and is **not** affiliated with, derived from, or an official product of Gaussian, Inc.

---

## Key Capabilities

- **Electronic Structure (`scf-core`, `dft-core`):** `RHF`, `UHF`, `ROHF`, Kohn-Sham DFT (`SVWN5`, `PBE`, `BLYP`, `B3LYP`, `PBE0`; `RKS` & `UKS` on Becke-Treutler-Lebedev `(99,590)` UltraFine grids), clean-room Grimme `D3(BJ)` dispersion + analytical gradients.
- **Correlation & Excited States (`correlation-methods`):** $O(N^5)$ Restricted `MP2`, singlet `CIS`, and singlet `TD-DFT` (`TDA` & Casida `FullRpa`).
- **Derivatives, Optimization & Vibrations (`gradients`, `geometry-optimizer`, `vibrations`):** Exact analytical 1e-/2e-/DFT nuclear gradients (`Force`), projected trust-radius BFGS & online ML-Kriging surrogate optimization (`Opt`, `Opt=ML`, `Opt=Tight`, `Opt=Loose`, `MlPotentialProvider` MLIP hook), semi-numerical Hessians, Eckart projection, harmonic frequencies, IR intensities, RRHO thermochemistry (`Freq`, `Opt Freq`, `FreqChk`), and `--Link1--` multi-step workflows.
- **Continuum Solvation (`solvation`):** SwiG cavity tessellation (`C-PCM`, `IEF-PCM`, `COSMO`) via `SCRF=(CPCM|IEFPCM|COSMO,Solvent=...,Eps=...)`.
- **Basis Sets & Integrals (`basis-sets`, `molecular-integrals`):** MolSSI BSE (`BSD-3-Clause`) `STO-3G`, `3-21G`, `6-31G`, `6-31G(d)`, `def2-SVP` (H, He, C, N, O, F), general Racah spherical harmonics ($L \le 20$), Schwarz-screened direct SCF, and exact analytical Electrostatic Potential (`Potential=SCF`) cubes.
- **GPU Acceleration (`compute-backend`):** Runtime OS driver discovery (`CpuReference`, NVIDIA `CUDA` PTX 7.0 JIT IEEE-754 FP64 `dgemm_tiled16_f64` / `dgemm_at_b_tiled16_f64` / `row_dot_f64` with persistent VRAM pool, DFT quadrature offload, live telemetry, and `--backend cuda-required` GPU Mandatory enforcement, plus `Vulkan` device probe).
- **Desktop GUI & CLI (`openqc-gui`, `openqc`):** Full G09W-workflow desktop workbench with brief hover tooltips + `"More details & tutorial"` links (`F1`), Structured `--Link1--` Job Entry, `Pause` / `Pause @Next Link` / `Resume` / `Kill`, `Utilities` (`Edit Batch List`, `NewZMat`, `CubeGen`, `CubMan`, `FreqChk`, `FormChk`, `UnFchk`, `ChkChk`, `C8609`), and interactive 3D Results Graphs (3D Molecule/Forces/Dipole/Normal Modes + IR, 3D Opt Landscape, 3D Orbital/ESP Isosurface, 3D SCF/MO Levels).

---

## Quick Start

```bash
# Build CLI and Desktop GUI
cargo build --release --bin openqc --bin openqc-gui --offline

# Run a calculation via CLI
./target/release/openqc run water.gjf --backend auto --fchk water.fchk --ochk water.ochk

# Launch the Gaussian-16W-style Desktop Job & Queue GUI
./target/release/openqc-gui

# Probe hardware backends & verify CPU vs CUDA FP64 DGEMM parity
./target/release/openqc capabilities
./target/release/openqc benchmark --size 512

# Run full workspace test suite & PySCF cross-validation
cargo test --workspace --offline
python scripts/validate_against_pyscf.py
```
