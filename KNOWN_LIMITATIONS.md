# Known Limitations, Risks, and Unresolved Questions

---

## 1. Current Asset & Tooling Limitations (Phase 0/1)

| Area | Limitation / Unverified Gap | Impact & Mitigation |
|---|---|---|
| **`Setup.exe` Identity** | Cannot determine whether `Setup.exe` is Gaussian 16 (A.03/B.01/C.01/C.02) or Gaussian 09 without extracting/executing it (prohibited in Phase 0/1). Unsigned, no `VERSIONINFO`, NSIS v2.46 stub, `2016-12-04` timestamp matching `rel_notes_g09_d01.pdf`. | Obtain explicit user confirmation of license & product origin before any extraction; keep engine 100% independent of `Setup.exe`. |
| **Ghidra Not Configured** | REA MCP reports `ghidra` provider `not_configured` (`GHIDRA_INSTALL_DIR is not set`; requires Ghidra `>=12.2`). | Target-free REA PE/artifact inspection worked for `Setup.exe` and `where.exe`. Ghidra is unnecessary unless authorized binary inspection is requested later. |
| **Local CUDA / CMake** | `nvcc` and `cmake` are not installed on `PATH` on this workstation. | `compute-backend` loads `nvcuda.dll` / `vulkan-1.dll` dynamically at runtime via native OS APIs and JIT-compiles PTX 7.0 FP64 kernels directly via `cuModuleLoadDataEx` without `nvcc` or `cmake`. |
| **Local PySCF + Python 3.15.2** | `pyscf 2.15.1`, `numpy 2.5.5`, `scipy 1.18.1`, `psutil 7.2.2` installed cleanly via `pip --user`, but `h5py 3.16.0` lacks a `cp315-win_amd64` wheel on PyPI (source build requires `hdf5.dll`). | `scripts/validate_against_pyscf.py` uses an in-memory `h5py` shim with `mf.chkfile = None` so PySCF `gto`/`intor`/`scf`/`tdscf`/`solvent` execute unmodified; install HDF5 or Python 3.12–3.14 if HDF5 `.chk` tests are needed later. |
| **Local GPU FP64 Throttling & Kernel Coverage** | RTX 3050 Laptop GPU (`sm_86`, GA107) has `4095 MiB` VRAM and a 1:64 FP64:FP32 hardware throughput cap (`10.12 ms` CUDA vs `2.21 ms` CPU at `512x512` FP64 DGEMM). Vulkan compute dispatch is probed (`FP64: true` on RTX 3050, `FP64: false` on AMD Radeon iGPU) without a Vulkan compute shader backend, and 2e ERI / DFT grid evaluation remain CPU-executed. | Live CUDA PTX JIT FP64 executes with `0.000e0` DGEMM error and `5.684e-14 Eh` SCF parity for correctness verification; real FP64 speedups require datacenter GPUs (`A100`, `H100`, `MI250`) plus future ERI/XC CUDA kernels. |
| **Phase 4 Extended Method Scope & Clean-Room `D3(BJ)`** | Supports `RHF`, `UHF`, `ROHF`, `SVWN5`, `PBE`, `BLYP`, `B3LYP`, `B3LYP5`, `PBE0`, clean-room Grimme `D3(BJ)` dispersion + analytical gradients, analytical SCF/DFT nuclear gradients, `Opt`, `Freq`, `RMP2`, `CIS`, singlet `TD-DFT` (`TDA`/`RPA`), and SwiG `C-PCM`/`IEF-PCM`/`COSMO` solvation on built-in bases (`STO-3G`, `3-21G`, `6-31G`, `6-31G(d)`, `def2-SVP` for H, He, C, N, O, F). | Clean-room `D3(BJ)` (`crates/dft-core/src/d3bj.rs`) uses Grimme 2011 `(s6, a1, s8, a2)` + neutral Slater-Kirkwood CN-modulated $C_6$ interpolation instead of LGPL `simple-dftd3` reference pair tables. Meta-GGA/range-separated DFT, `UMP2`/MP2 gradients, `SMD` non-electrostatic terms, `Gen`/`GenECP`, `ModRedundant`, and `IRC` remain deferred. |

---

## 2. Biggest Scientific, Engineering & Licensing Risks (Question K)

1. **Scientific Correctness Risks:**
   - *Basis Ordering & Normalization Mismatches:* Spherical `5d 7f` vs. Cartesian `6d 10f` defaults (`6-31G(d)` uses `6d`, `def2-SVP` uses `5d`), and Gaussian `.fchk` MO coefficient ordering.
   - *DFT Grid Sensitivity:* Differences in radial quadrature (Euler-Maclaurin vs. Mura-Knowles), pruning, and Lebedev grid density can shift weak-interaction energies by $0.1\text{--}1\ \text{kcal/mol}$.
   - *SCF Convergence Traps:* Near-degenerate transition metals or diffuse basis linear dependencies ($\kappa(S) > 10^6$) failing DIIS without SOSCF/YQC fallback and canonical orthogonalization.
2. **Engineering & Cross-Platform Risks:**
   - *Pure-Rust Integral Speed vs. C/C++:* Hand-writing high-angular-momentum ($f, g, h$) Obara-Saika/Rys recurrence kernels in Rust takes significant effort; mitigated by starting with pure-Rust $s, p, d$ or permissive `libcint` (`Apache-2.0`) behind an abstraction trait.
   - *Windows WDDM TDR Watchdog:* Long-running CUDA/Vulkan kernels (> 2 s) on Windows desktop GPUs cause driver resets unless chunked into $< 200\text{ ms}$ batches.
   - *Apple Silicon FP64 Gap:* Metal compute shaders lack native FP64; attempting naive Metal offload would silently destroy chemical accuracy.
3. **Licensing & Legal Risks:**
   - *Copyleft Contamination:* Accidentally linking `LGPL-3.0` (`simple-dftd3`, `Psi4`) or `GPL` libraries into a statically linked `MIT OR Apache-2.0` binary. Mitigated by `cargo deny` CI checks and clean-room Rust D3 / feature-gated `libxc` (`MPL-2.0`).
   - *Proprietary Contamination:* Any incorporation of decompiled Gaussian routines, proprietary `.chk` parsers, or proprietary parameter tables would taint the open-source license. **Strictly prohibited.**
