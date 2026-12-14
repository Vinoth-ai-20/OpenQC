# Known Limitations, Solutions, and Unresolved Questions

---

## 1. Current Asset, Hardware & Method Status

| Area | Current Status / Remaining Limitation | Implemented Solution & Mitigation |
|---|---|---|
| **Local CUDA / CMake** | `nvcc` and `cmake` are not required on `PATH`. | `compute-backend` loads `nvcuda.dll` / `vulkan-1.dll` dynamically at runtime via native OS APIs and JIT-compiles PTX 7.0 FP64 kernels (`dgemm_tiled16_f64`, `dgemm_at_b_tiled16_f64`, `row_dot_f64`) directly via `cuModuleLoadDataEx`. |
| **Windows WDDM TDR Watchdog** | Long-running CUDA kernels (> 2 s) on Windows desktop GPUs can trigger driver resets. | **Resolved:** `CudaComputeBackend::dgemm_row_major` automatically chunks matrices exceeding `64M` multiply-adds into WDDM-safe row-bands with `cuCtxSynchronize` between bands (< 200 ms per launch). |
| **Local GPU FP64 Throttling** | Consumer GPUs (e.g., RTX 3050 Laptop `sm_86`) have a 1:64 FP64:FP32 hardware throughput cap (`10.12 ms` CUDA vs `2.21 ms` CPU at `512x512` FP64 DGEMM). 2e ERI & DFT quadrature remain CPU `rayon`-parallelized. | Live CUDA PTX JIT FP64 executes with `0.000e0` DGEMM error and `~1e-14 Eh` SCF parity; `rayon` parallelizes Schwarz-screened direct $J/K$, analytical gradients, ECPs, and 4-index MO ERI transformations across all CPU cores. Datacenter GPUs (`A100`, `H100`, `MI250`) provide full-rate FP64 speedups. |
| **Local PySCF / Psi4 References** | PySCF and Psi4 do not run natively on Windows without WSL/Linux. | `validation/generate_references.py` generates `validation/reference/*.json` in WSL/Linux or via `.github/workflows/regenerate-validation.yml`. |
| **SCF Convergence & Near-Degeneracies** | Near-degenerate HOMO-LUMO gaps or diffuse basis linear dependencies ($\kappa(S) > 10^6$) can oscillate under pure DIIS. | **Resolved:** `scf-core` (`RhfConfig` / `UhfConfig`) now supports `level_shift_ha` + `adaptive_stabilization` (automatic temporary virtual-orbital level shifting of `0.25 Eh` and `0.35` density damping when SCF oscillates, tapering back to `0.0` near convergence), alongside canonical orthogonalization (`overlap_threshold`). |
| **Method, Basis & Property Coverage** | Supports `RHF`, `UHF`, `ROHF`, `SVWN5`, `PBE`, `BLYP`, `B3LYP`, `B3LYP5`, `PBE0`, `TPSS`, `M06-2X`, `wB97X-D`, `MP2`, `UMP2`, `RMP2` analytical gradients, `CCSD`, `CCSD(T)`, `CASSCF` (up to 12 active orbitals), `CIS`, `TD-DFT` (`TDA`/`RPA`), `PCM`/`IEF-PCM`/`COSMO`/`SMD`, `ModRedundant`, `Scan`, `Opt=(TS,QST2,QST3,ML)`, `IRC`, `Freq` (IR, Raman, anharmonic), HF `NMR` (common gauge origin, not GIAO), `CHELPG`, `NBO`-style in-house population, `Gen`/`GenECP`, and `ECP`. **Disabled in this release:** `D3(BJ)` dispersion and `DFT NMR` (both return `UnsupportedFeature`). | Pure-Rust 2e integrals support $s, p, d, f$ shells; very large active spaces (> 12 orbitals in bitstring CASCI) and $g+$ angular momentum shells remain future extensions. Methods without full external-reference validation print an `EXPERIMENTAL:` header banner. |
| **Containment & Output Labels** | 1. **DFT NMR:** `scf-core/src/nmr.rs` uses RHF exchange; DFT NMR returns `UnsupportedFeature`.<br>2. **HF NMR:** Uses a common gauge origin (not GIAO); `NMR=GIAO` is accepted with a log note stating GIAO is not implemented.<br>3. **D3(BJ):** `dft-core/src/d3bj.rs`, parser keywords (`EmpiricalDispersion=GD3BJ`, `-D3`, `-D3BJ`), and GUI presets return `UnsupportedFeature("D3(BJ) is not available in this release")`.<br>4. **NBO-style:** Labeled `"NBO-style in-house population analysis; not output of the NBO program"`.<br>5. **Orientation:** Coordinates are not reoriented; printed as `"Final orientation (input frame; not reoriented)"`. | Central `EXPERIMENTAL_METHODS` registry in `input-parser` emits `EXPERIMENTAL: ... not yet validated against external references` in `.log` headers and `EXPERIMENTAL` badges in `openqc-gui` for: `CCSD(T)`, `CASSCF`, `SMD`, `Anharmonic`, `Raman`, `IRC`, `QST2/QST3`, `ECP/GenECP`, `Excited states (CIS/TD-DFT)`, `HF NMR`, and `NBO-style`. |

---

## 2. Scientific, Engineering & Licensing Guardrails

1. **Scientific Correctness:**
   - *Basis Ordering & Normalization:* Spherical `5d 7f` vs. Cartesian `6d 10f` defaults (`6-31G(d)` uses `6d`, `def2-SVP` uses `5d`) and Gaussian `.fchk` MO coefficient ordering are cross-validated in `tests/phase7_interop.rs` and `validation/matrix.toml`.
   - *DFT Grid Sensitivity & Functional Conventions:* Becke-Treutler-Lebedev `(99,590)` UltraFine grids are used by default; same-grid DFT functionals (`B3LYP`, `PBE`, `BLYP`, `PBE0`, `SVWN5`, `M06-2X`, `TPSS`, `wB97X-D`) match PySCF/LibXC to `~1e-13`–`4e-11 Eh`. TPSS uses $\mu = 0.21951$ as published in Tao, Perdew, Staroverov & Scuseria (PRL 91, 146401, 2003); programs using the unrounded $\beta\pi^2/3 \approx 0.21951497...$ differ by about `4e-6 Eh`.
2. **Engineering & Cross-Platform:**
   - *Apple Silicon FP64 Gap:* Metal compute shaders lack native FP64; OpenQC keeps Apple Silicon on `CpuReference` SIMD `faer` rather than silently degrading to FP32.
3. **Licensing & Independence Policy:**
   - *Zero Copyleft Contamination:* Strictly `MIT OR Apache-2.0` (`cargo-deny` enforced in CI via `deny.toml`).
   - *Zero Proprietary Contamination:* No decompiled routines, proprietary `.chk` parsers, or proprietary parameter tables.
