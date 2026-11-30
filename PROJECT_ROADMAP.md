# Project Roadmap & Recommended Development Order

This roadmap translates Phases 0–8 into verifiable engineering milestones. **Phase 2 begins only after explicit user approval of this Phase 0/1 architecture.**

---

## Recommended Development Order (Question L)

```mermaid
flowchart LR
    P01["Phase 0-1: Audit & Architecture (DONE)"] --> P2["Phase 2: Cargo Workspace, Mol Model, Basis & 1e/2e Integrals"]
    P2 --> P3["Phase 3: Verified RHF MVP + .fchk + JSON-RPC"]
    P3 --> P4["Phase 4: UHF, DFT, Gradients, Opt, Freq, MP2, PCM"]
    P4 --> P5["Phase 5: GPU Acceleration (CUDA -> Vulkan/HIP)"]
    P5 --> P6["Phase 6: Molecular-Workbench Integration"]
    P6 --> P7["Phase 7: GaussView Interop Testing"]
    P7 --> P8["Phase 8: Research-Grade v1.0 Release"]
```

*(Note: Phase 6 basic CLI/JSON-RPC integration with `Molecular-Workbench` can also be tested early right after Phase 3 so the user can visualize RHF molecules/orbitals immediately!)*

---

## Detailed Phase Breakdown & Gates

### Phase 2: Core Numerical Infrastructure *(COMPLETE — 2026-11-30)*
- Initialized Cargo workspace (`quantum-types`, `molecule-model`, `basis-sets`, `linear-algebra`, `compute-backend`, `molecular-integrals`, `validation-fixtures`).
- Bundled MolSSI Basis Set Exchange (BSD-3-Clause) JSON snapshots (`STO-3G`, `3-21G`, `6-31G`, `6-31G(d)`, `def2-SVP` for H, He, C, N, O, F).
- Implemented pure-Rust IEEE-754 `f64` `faer` linear algebra wrapper, canonical/symmetric $S^{-1/2}$ orthogonalizer, cancellation-free Boys function $F_m(T)$, McMurchie-Davidson 1e- ($S, T, V_{ne}$, dipole) and 2e- ERIs (Cartesian & spherical $5d/7f$), Schwarz screening, and parallel `build_jk_direct`.
- **Verification:** `cargo clippy --workspace --all-targets --offline -- -D warnings` exited 0; `cargo test --workspace --offline` passed **13/13** tests (closed-form 1s-1s analytical parity $< 10^{-14}$, $5d/7f$ spherical orthonormality $< 10^{-13}$, Schwarz inequality & `build_jk_direct` parity on `STO-3G`, `6-31G(d)`, `def2-SVP`, 8-fold ERI symmetry, rotational invariance of generalized $H_{\text{core}}$ eigenvalues).
- **Remaining Gate Before Phase 3 Comparison:** Run [scripts/validate_against_pyscf.py](file:///D:/Projects/Gaussian16-OSS/scripts/validate_against_pyscf.py) in an environment with `pyscf` installed (not installed in local Python 3.15.2).

### Phase 3: First Working Computational Engine (MVP — Question J) *(COMPLETE — 2026-11-30)*
- Implemented `scf-core` (`run_rhf` with `InitialGuess::Sad` atomic-shell-averaged density guess & `InitialGuess::Core`, Pulay DIIS extrapolation, SCF cycle telemetry, cancellation flag, Mulliken charges, dipole moments, virial ratio).
- Implemented `input-parser` (`.gjf`/`.com` Link 0, `#`/`#P`/`#T`/`#N` route parsing, `RHF`/`HF`, `5D`/`6D`/`7F`/`10F`, `SCF=(Tight,MaxCycle=N,Conver=N)`, `Guess=(Sad,Core)`, `Pop=...`, strict fail-fast on unsupported keywords).
- Implemented `output-writer` (`.log` report, `.fchk` formatted checkpoint with Gaussian AO permutation, `rayon`-parallel `.cub` density/MO volumetric writer, lossless `.ochk` checkpoint).
- Implemented `engine-cli` (`openqc` binary with `run`, `cube`, `capabilities`, and `--rpc` JSON-RPC 2.0 NDJSON stdio server).
- Upgraded `molecular-integrals/src/spherical.rs` to general Racah real solid harmonics for **arbitrary $L \le 20$** (tested $s, p, d, f, g, h, i$ through $L=6$ to $< 10^{-12}$).
- **Verification:** `cargo clippy --workspace --all-targets --offline -- -D warnings` (0 warnings); `cargo test --workspace --offline` (**16/16** tests passed); `python scripts/validate_against_pyscf.py` against **PySCF 2.15.1** (**15/15** systems passed with $|\Delta E_{\text{RHF}}| \le 1.34 \times 10^{-12}\ E_h$ and $\max|\Delta \varepsilon_i| \le 2.64 \times 10^{-9}\ E_h$, plus JSON-RPC 2.0 streaming check).

### Phase 4: UHF, Kohn-Sham DFT, Gradients, Opt, Freq, MP2 & CIS *(CORE COMPLETE — 2026-11-30)*
- **4a (`scf-core`):** Implemented `UHF` (`run_uhf`), $\langle S^2 \rangle$ spin contamination expectation, Mulliken spin densities, `Guess=Mix` HOMO-LUMO spin-symmetry breaking, and Alpha/Beta `.fchk` & `.log` output.
- **4b (`dft-core`):** Implemented pure-Rust Kohn-Sham DFT (`run_rks`, `run_uks`) with Becke Voronoi + Treutler-Ahlrichs M4 radial + Lebedev angular grids (`Coarse`, `Medium`, `Fine`, `UltraFine` `(99,590)`), `SVWN5`, `PBE`, `BLYP`, `B3LYP` (Gaussian/Libxc VWN3/RPA convention), `B3LYP5`, and `PBE0`.
- **4c (`molecular-integrals`, `gradients`, `geometry-optimizer`):** Implemented exact analytical 1e-/2e- nuclear integral derivatives, DFT XC + Becke grid-weight derivatives, analytical nuclear gradients (`rhf_gradient`, `uhf_gradient`, `dft_gradient`, `Force`), and projected Cartesian trust-radius BFGS geometry optimization (`Opt`, `Opt=Tight`, `Opt=Loose`).
- **4d (`vibrations`, `correlation-methods`):** Implemented semi-numerical Hessian, Eckart translational/rotational mass-weighted projection, harmonic frequencies ($\text{cm}^{-1}$), IR intensities, and RRHO thermochemistry (`Freq`, `Opt Freq`), plus $O(N^5)$ Restricted `MP2` and Singlet `CIS` excited states (`CIS(NStates=K)`).
- **Deferred Beyond Phase 4 Core:** `ROHF`, Grimme `D3BJ`, meta-GGA/range-separated functionals (`TPSS`, `M06-2X`, `wB97X-D`), `TD-DFT`, `Gen`/`GenECP`, `PCM`/`SMD`, and `IRC`.
- **Verification:** `cargo clippy --workspace --all-targets --offline -- -D warnings` (0 warnings); `cargo test --workspace --offline` (**24/24** tests passed at Phase 4 Core completion); `python scripts/validate_against_pyscf.py` against **PySCF 2.15.1** passed all SCF (`25/25`, $|\Delta E_{\text{SCF}}| \le 2.757 \times 10^{-12}\ E_h$), analytical gradients (`7/7`, HF $\le 1.19 \times 10^{-10}\ E_h/a_0$, DFT $\le 8.47 \times 10^{-7}\ E_h/a_0$), `Opt` (`2/2`, $|\Delta E| \le 5.12 \times 10^{-13}\ E_h$), `MP2` (`3/3`, $|\Delta E_{\text{corr}}| \le 3.57 \times 10^{-11}\ E_h$), `CIS` (`2/2`, $|\Delta E| \le 7.88 \times 10^{-10}\ E_h$, $|\Delta f| \le 2.64 \times 10^{-8}$), and `Opt+Freq` (`1/1`, $\max|\Delta \tilde{\nu}| = 0.048\ \text{cm}^{-1}$, $|\Delta \text{ZPE}| = 5.39 \times 10^{-8}\ E_h$).

### Phase 4 Extended: ROHF, Grimme D3(BJ), TD-DFT & SwiG PCM *(COMPLETE — 2026-11-30)*
- **`ROHF` (`scf-core`):** Implemented Guest-Saunders / Roothaan effective Fock operator with DIIS convergence and exact spin eigenstate expectation $\langle S^2 \rangle = S(S+1)$. Verified against PySCF 2.15.1 across `O2/6-31G(d)`, `CH3_rad/STO-3G`, and `H2O_cat/6-31G(d)` ($|\Delta E| \le 1.421 \times 10^{-13}\ E_h$).
- **Grimme `D3(BJ)` (`dft-core`):** Implemented clean-room pure-Rust Becke-Johnson damped dispersion energy and exact analytical nuclear gradient (including $\partial \text{CN}/\partial \mathbf{R}$ chain rule) for `B3LYP`, `PBE`, `BLYP`, and `PBE0` (`-D3`, `-D3BJ`, `EmpiricalDispersion=GD3BJ`). Analytical gradient verified against central finite differences to $< 10^{-9}\ E_h/a_0$.
- **`TD-DFT` (`dft-core`, `correlation-methods`):** Implemented singlet Tamm-Dancoff (`TDA`) and full Casida `RPA` (`TD`) excited states using relative-step spin-channel $f_{\text{xc}}$ functional derivatives on molecular quadrature grids. Verified against PySCF 2.15.1 across `TD-SVWN5(TDA)`, `TD-B3LYP(TDA)`, `TD-B3LYP(RPA)`, and `TD-PBE0(RPA)` ($\max|\Delta E| \le 1.371 \times 10^{-10}\ E_h$, $\max|\Delta f| \le 1.279 \times 10^{-7}$).
- **SwiG Continuum Solvation (`solvation`):** Implemented Lebedev 302-point / modified Bondi SwiG surface tessellation (`C-PCM`, `IEF-PCM`, `COSMO`) and `ExternalPotential` SCF coupling (`SCRF=(CPCM|IEFPCM|COSMO,Solvent=...,Eps=...)`). Verified against PySCF 2.15.1 on `H2O/6-31G(d)` RHF `C-PCM`, RHF `IEF-PCM`, and B3LYP `C-PCM` ($|\Delta E| \le 1.563 \times 10^{-12}\ E_h$).
- **Still Deferred Beyond Phase 4 Extended:** Meta-GGA and range-separated functionals (`TPSS`, `M06-2X`, `wB97X-D`), `UMP2` / MP2 analytical gradients, `SMD` non-electrostatic terms, `Gen`/`GenECP`, redundant internal `ModRedundant` constraints, and `IRC`.

### Phase 5: GPU Acceleration *(COMPLETE — 2026-11-30)*
- **5a Hardware Discovery & Parity (`compute-backend`):** Implemented runtime OS dynamic library probing (`LoadLibraryA`/`GetProcAddress` on Windows, `dlopen`/`dlsym` on Unix — zero external crate dependencies) via `openqc capabilities`: enumerates `CpuReference` (`x86_64`, 12 threads, FP64), `Cuda` (`nvcuda.dll`), and `Vulkan` (`vulkan-1.dll`, enumerating discrete and integrated GPUs plus `shaderFloat64`).
- **5b Live NVIDIA CUDA PTX JIT FP64 Backend (`compute-backend`):** Implemented runtime PTX 7.0 JIT compilation via CUDA Driver API (`cuModuleLoadDataEx`) with a shared-memory $16\times 16$ tiled IEEE-754 FP64 `dgemm_tiled16_f64` kernel, integrated into `SCF` via `--backend auto|cpu|cuda` and JSON-RPC `backend` selection.
- **5c Hardware Reality & Gate Verification:** Verified live on host hardware (**NVIDIA GeForce RTX 3050 Laptop GPU**, `sm_86`, 16 SMs, `4095 MiB` VRAM, FP64 supported; **AMD Radeon(TM) Graphics**, Vulkan 1.3.260, `FP64: false`):
  - **DGEMM Parity (`openqc benchmark --size 512`):** `max|C_gpu - C_cpu| = 0.000e0`.
  - **SCF Parity (`H2O/6-31G(d)` RHF & B3LYP):** CUDA vs CPU $|\Delta E| = 5.684 \times 10^{-14}\ E_h$.
  - **Honest Performance Reporting:** On Ampere GA107 consumer silicon (1:64 FP64:FP32 hardware throughput cap), single-GPU FP64 `512x512` DGEMM measured `10.12 ms` vs. `2.21 ms` on AVX2 `faer` CPU. Real FP64 wall-clock speedup requires uncapped FP64 server GPUs (`A100`, `H100`, `MI250`) and multi-kernel CUDA ERI/XC offload in future optimization passes.
- **Verification:** `cargo clippy --workspace --all-targets --offline -- -D warnings` (0 warnings); `cargo test --workspace --offline` (**28/28** unit & integration tests passed across the workspace); `python scripts/validate_against_pyscf.py` passed all **53/53** checks (`25` SCF, `1` JSON-RPC 13-frame check, `7` `Force`, `2` `Opt`, `3` `MP2`, `2` `CIS`, `1` `Opt+Freq`, `3` `ROHF`, `4` `TD-DFT`, `3` `PCM`, and `2` CUDA-vs-CPU parity checks, with 0 failures).

### Phase 6: `Molecular-Workbench` Connection *(COMPLETE — 2026-11-30)*
- **`OpenQC-RS` Workbench Compatibility (`output-writer`, `engine-cli`):**
  - Updated `.log` writer (`Input orientation:`, `Standard orientation:`, `Mulliken charges:`, `Dipole moment (field-independent basis, Debye):`, `Maximum Force` / `RMS     Force`, and Gaussian 3-column `Harmonic frequencies (cm**-1)` with normal-mode Cartesian displacements) so every `RHF`, `UHF`, `ROHF`, `DFT`, `Opt`, `Freq`, `CIS`, and `TD-DFT` `.log` parses directly into `GaussView-OSS`.
  - Updated `.fchk` writer (`format_fchk_rohf`, `append_fchk_freq_section` emitting `Cartesian Force Constants`, `Vib-E2`, `Vib-Modes`) and `.ochk` checkpoints (`from_uhf`, `from_rohf`, `from_dft`, plus `CubeKind::SpinDensity`) so MO diagrams, density/spin/orbital cubes, and isotopologue Hessian re-diagonalization work across all electronic structure methods.
  - Factored `engine-cli/src/runner.rs` cleanly so `openqc --rpc` executes every method/job/backend, streams real-time `event.scf_cycle` + `event.opt_step` notifications, writes `.log`/`.fchk`/`.ochk`, and serves `cube.generate`.
- **`GaussView-OSS` (`D:\Projects\GaussView-OSS`) Workbench Integration:**
  - Added `openqc_executable` and `openqc_backend` (`serde(default)`) in `preferences`.
  - Implemented `OpenQcEngine` (`ComputationalEngine`), `discover_openqc_executable()`, `run_openqc_capabilities()`, and `run_openqc_cube()` in `external-engine-adapter`, keeping graceful `NotConfigured` / `MissingExecutable` fallback when `openqc` is absent.
  - Implemented live non-blocking JSON-RPC 2.0 streaming (`JobManager::submit_openqc_rpc`) and cooperative cancellation (`job.cancel` + `kill_process_tree`) in `job-manager`.
  - Wired `"OpenQC-RS (.gjf)"` Quick Launch, Auto-Detect, Backend (`auto`/`cpu`/`cuda`) selector, `"Probe Backends"`, `"OpenQC-RS Native Cube Bridge"`, and `"Open .fchk"` / `"Cube..."` job actions into `app-shell`.
- **Verification:** Clean `clippy -D warnings` on both workspaces, full `OpenQC-RS` tests + **53/53** `validate_against_pyscf.py` checks (extended with live `B3LYP Opt` + `cube.generate` RPC streaming), and `GaussView-OSS` `openqc_phase6_e2e` live round-trip test (`Opt+Freq` `.log`/`.fchk` + D2O isotopologue Hessian shift + `.ochk -> .cub` `VolumetricGrid`).

### Phase 7: GaussView Interoperability *(COMPLETE — 2026-11-30)*
- Added Phase 7 format conformance upgrades in `OpenQC-RS`: `.fchk` `Pure/Cartesian d shells` & `Pure/Cartesian f shells`, `Integer atomic weights`, `Cartesian Gradient`, `Number of Normal Modes`, `Vib-AtMass`, Gaussian-width `14 * n_modes` `Vib-E2`, and comma-delimited Gaussian route tokenization outside parentheses.
- Verified automated round-trips against official Gaussian reference artifacts (`Sample Files/test0000.gjf`, `methanols0.fchk`, `test0257-ref.cube`, `anisoles0.out`, `test0000.log.gz`), `phase7_interop`, and `GaussView-OSS::openqc_phase6_e2e`.
- Explicitly documented verified vs. unverified paths (including live licensed GaussView 6 GUI execution, skipped outside workspace sandbox boundaries) in [PHASE7_INTEROP_REPORT.md](file:///D:/Projects/Gaussian16-OSS/PHASE7_INTEROP_REPORT.md).

### Phase 8: Research-Grade Release & Desktop Control GUI *(COMPLETE — 2026-11-30)*
- **Release Governance & Security:** Added dual licensing ([LICENSE-MIT](file:///D:/Projects/Gaussian16-OSS/LICENSE-MIT), [LICENSE-APACHE](file:///D:/Projects/Gaussian16-OSS/LICENSE-APACHE)), [deny.toml](file:///D:/Projects/Gaussian16-OSS/deny.toml), [SECURITY.md](file:///D:/Projects/Gaussian16-OSS/SECURITY.md), [CONTRIBUTING.md](file:///D:/Projects/Gaussian16-OSS/CONTRIBUTING.md), [README.md](file:///D:/Projects/Gaussian16-OSS/README.md), and [.github/workflows/ci.yml](file:///D:/Projects/Gaussian16-OSS/.github/workflows/ci.yml). Verified 0 mandatory copyleft/unspecified crates across all `450` external transitive dependencies via `cargo metadata --offline` (`r-efi` and `self_cell` satisfy permissive disjunctive `MIT`/`Apache-2.0` branches; `cargo-deny` CLI not installed locally).
- **Shared Runner & Standalone Desktop GUI (`job-runner`, `openqc-gui`):** Extracted shared calculation pipeline into `crates/job-runner` and built `target/release/openqc-gui.exe` (`eframe` `0.37.0` / `egui_plot` `0.38.0` / `rfd` `0.18.0`) with a Gaussian-16W-inspired workflow: Route & Link 0 Builder, live `.gjf` syntax/spin/basis diagnostics, multi-job Batch Queue, real-time SCF/Opt output stream & convergence plot, Compute Backend selector (`Auto`/`CPU`/`CUDA`), native `.fchk`/`.cub` utilities, and 1-click launch into `Molecular-Workbench`.
- **Reproducible Benchmarks:** Published [BENCHMARK_REPORT.md](file:///D:/Projects/Gaussian16-OSS/BENCHMARK_REPORT.md) with measured CPU (`1.46 ms` / `0.49 ms` / `2.84 ms`) vs. CUDA (`0.84 ms` / `2.04 ms` / `10.71 ms`, `max|C_gpu-C_cpu| = 0.000e0`) DGEMM timings (`128`/`256`/`512`) and end-to-end SCF/DFT/`Opt` job wall-clock timings.

### Phase 9: Clean-Room G09W Workflow Parity, Mandatory CUDA DFT/Kernels, Hover Tutorials, 3D Visualizer & `Opt=ML` *(COMPLETE — 2026-11-30)*
- **Clean-Room Boundary:** Implemented strictly from public computational chemistry algorithms and the 14 user-provided UI workflow screenshots without accessing or decompiling proprietary `C:\G09W` binaries.
- **Mandatory CUDA Compute (`compute-backend`, `dft-core`, `job-runner`, `engine-cli`):** Added `BackendRequest::CudaRequired` (`--backend cuda-required`), `GpuTelemetry`, persistent CUDA VRAM scratch buffers, PTX 7.0 IEEE-754 FP64 kernels (`dgemm_at_b_tiled16_f64`, `row_dot_f64`), and `PrecomputedGridAo` batched quadrature offloading in `dft-core` (`evaluate_vxc_*_pre`) with full `53/53` PySCF 2.15.1 parity preserved (`|dE| <= 5.684e-14 Eh` CUDA vs. CPU on `H2O/6-31G(d)`).
- **Multi-Step `--Link1--`, Execution Control & Classical Utilities (`input-parser`, `molecule-model`, `molecular-integrals`, `vibrations`, `output-writer`):** Added `parse_multi_step_gjf` (`--Link1--`, `Geom=Check`/`AllCheck`, `Guess=Read`, `Opt=ML`), `ExecutionControl` (`Pause`, `Pause @Next Link`, `Resume`, `Kill`, `End Batch`, `Kill Batch`), `NewZMat` internal/Cartesian/XYZ/PDB conversions, exact analytical ESP cube (`evaluate_esp_at_points`, `CubeKind::PotentialScf`), `CubMan` (`cubman_operate`), and `FreqChk` isotope/`FreqConfig::scale_factor`/T/P RRHO reanalysis + `inspect_fchk`.
- **Interactive Help, 3D Visualizer & ML Optimization (`geometry-optimizer`, `openqc-gui`):** Built G09W-workflow menus/toolbar/5-tab `Preferences` & `Utilities` dialogs and `Structured (G09W)` multi-step Job Entry in `openqc-gui` (`eframe` `0.37.0`), brief hover tooltips with clickable `"More details & tutorial ->"` links opening an `F1` filterable Tutorial & Function Reference drawer, an interactive 3D viewport (`StructureAndModes`, `OptLandscape3D`, `VolumetricIsosurface3D`, `ScfLandscape3D`), and online `GradientEnhancedKriging` (`Opt=ML`) plus the `MlPotentialProvider` trait for future MLIPs.
