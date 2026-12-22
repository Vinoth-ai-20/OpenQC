<p align="center">
  <img src="icons/openqc-cli.png" alt="OpenQC Logo" width="128" />
</p>

# OpenQC

**Independent, Open-Source, Pure-Rust Quantum Chemistry Computational Engine (`v0.2.0`, `MIT OR Apache-2.0`)**

| Component | Icon |
|---|---|
| `openqc` (OpenQC Engine CLI) | <img src="icons/openqc-cli.png" alt="OpenQC CLI" width="36" /> |
| `openqc-gui` (OpenQC Desktop Workbench) | <img src="icons/openqc-gui.png" alt="OpenQC GUI" width="36" /> |
| `validation-runner` (Validation Matrix Runner) | <img src="icons/validation-runner.png" alt="Validation Runner" width="36" /> |
| `OpenQB` (Companion Builder) | <img src="icons/openqb.png" alt="OpenQB" width="36" /> |

OpenQC is an independent implementation based on published literature and open-source reference programs. It provides a modular Rust library suite, a headless CLI (`openqc`), a JSON-RPC 2.0 streaming daemon (`openqc --rpc`), a desktop control & batch GUI (`openqc-gui`), and integration with OpenQB.

> **Disclaimer:** Gaussian and GaussView are trademarks of Gaussian, Inc. ORCA and other product names are trademarks of their owners. This project is independent and is not affiliated with, endorsed by or sponsored by any of them. It contains no proprietary software and does not require it.

---

## System Requirements

- **CPU:** 64-bit x86_64 or ARM64 processor. **CPU is the complete reference execution path**; every supported method runs on CPU-only machines.
- **GPU (Optional):** NVIDIA CUDA driver (`nvcuda.dll` / `libcuda.so`) for optional FP64 DGEMM acceleration and DFT quadrature offload. No compile-time CUDA Toolkit is required.
- **OS:** Windows 10/11 (x86_64), Linux (x86_64 / aarch64; X11/Wayland + Vulkan/software rendering for `openqc-gui`), or macOS (Apple Silicon / Intel).

---

## Install & Run

### From Release Archives
Download the pre-release archive for your platform, verify `SHA256SUMS.txt`, and extract `openqc` and `openqc-gui`:

```bash
# Check CLI & GUI versions
./openqc --version
./openqc-gui --version

# Run a single-point or optimization job
./openqc run water.gjf --backend auto --fchk water.fchk --ochk water.ochk

# Launch the desktop GUI
./openqc-gui
```

### Build from Source

```bash
# Build release binaries
cargo build --release --locked --bin openqc --bin openqc-gui

# Probe hardware backends
./target/release/openqc capabilities

# Run full workspace tests
cargo test --workspace --locked
```

---

## Key Capabilities

- **Electronic Structure (`scf-core`, `dft-core`):** `RHF`, `UHF`, `ROHF`, Kohn-Sham DFT (`SVWN5`, `PBE`, `BLYP`, `B3LYP`, `B3LYP5`, `PBE0`, `TPSS`, `M06-2X`, `wB97X-D`; `RKS` & `UKS` on Becke-Treutler-Lebedev `(99,590)` UltraFine grids). (`D3(BJ)` is disabled in this release.)
- **Correlation & Excited States (`correlation-methods`):** `MP2`, `UMP2`, `CCSD`, `CCSD(T)`, `CASSCF`, singlet `CIS`, and singlet `TD-DFT` (`TDA` & Casida `FullRpa`).
- **Derivatives, Optimization & Vibrations (`gradients`, `geometry-optimizer`, `vibrations`):** Analytical 1e/2e/DFT/RMP2 nuclear gradients (`Force`), projected trust-radius BFGS & ML-Kriging surrogate optimization (`Opt`, `Opt=ML`, `Opt=Tight`, `Opt=Loose`, `Opt=TS`, `Opt=QST2`, `Opt=QST3`, `Scan`, `IRC`), semi-numerical Hessians, harmonic frequencies, RRHO thermochemistry (`Freq`, `Opt Freq`, `FreqChk`), and `--Link1--` multi-step workflows.
- **Continuum Solvation (`solvation`):** SwiG cavity tessellation (`C-PCM`, `IEF-PCM`, `COSMO`, `SMD`) via `SCRF=(...)`.
- **Basis Sets & Integrals (`basis-sets`, `molecular-integrals`):** MolSSI BSE (`BSD-3-Clause`) built-in basis sets (`STO-3G`, `3-21G`, `4-31G`, `6-31G`, `6-31G(d)`, `6-31G(d,p)`, `6-31+G(d)`, `6-311G`, `6-311G(d)`, `6-311G(d,p)`, `cc-pVDZ`, `aug-cc-pVDZ`, `def2-SVP`, `LANL2DZ`), `Gen`/`GenECP`, general Racah spherical harmonics, Schwarz-screened direct SCF, and exact analytical Electrostatic Potential cubes.
- **Reliability & Telemetry (`job-runner`, `output-writer`):** Streaming `.log` writer, atomic `.fchk`/`.ochk` checkpoints, typed cancellation (`SIGINT`/`SIGTERM`/Windows console handler), virtualized `FileLogIndex` viewer, and `OPENQC EXECUTION TELEMETRY & BENCHMARK REPORT` on Completed, Cancelled, and Failed runs.

---

## Method Validation Status

<!-- VALIDATION_TABLE_START -->
| Feature / Method | Tested Molecule, Basis & Quantity | `|diff|` | Tol | Status | Test / Source |
|---|---|---|---|---|---|
| `RHF` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.407e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd`) |
| `RHF` | `benzene` / `STO-3G` (`cartesian`) `energy_ha` | `6.565e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`benzene_rhf_sto3g`) |
| `RHF` | `benzene` / `6-31G(d)` (`cartesian`) `energy_ha` | `9.010e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`benzene_rhf_631gd`) |
| `UHF` | `ch3` / `6-31G(d)` (`cartesian`) `energy_ha` | `7.532e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch3_uhf_631gd`) |
| `ROHF` | `ch3` / `6-31G(d)` (`cartesian`) `energy_ha` | `9.877e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch3_rohf_631gd`) |
| `RHF` | `oh_minus` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.558e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`oh_minus_rhf_631gd`) |
| `RHF` | `h2o` / `6-31+G(d)` (`cartesian`) `energy_ha` | `1.251e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_631plusgd`) |
| `RHF` | `co` / `def2-SVP` (`spherical`) `energy_ha` | `4.164e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`co_rhf_def2svp`) |
| `B3LYP (coarse same-grid control)` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.009e-12` | `1.0e-8` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_coarse_grid`) |
| `B3LYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.009e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_same_grid`) |
| `PBE` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.918e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_pbe_631gd_same_grid`) |
| `BLYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.302e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_blyp_631gd_same_grid`) |
| `PBE0` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `7.248e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_pbe0_631gd_same_grid`) |
| `SVWN5` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.833e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_svwn5_631gd_same_grid`) |
| `TPSS` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `4.029e-11` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_tpss_631gd_same_grid`) |
| `M06-2X` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `6.395e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_m062x_631gd_same_grid`) |
| `wB97X-D` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `4.263e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_wb97xd_631gd_same_grid`) |
| `B3LYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.080e-12` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_conv_grid`) |
| `PBE` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.004e-12` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_pbe_631gd_conv_grid`) |
| `BLYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.174e-12` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_blyp_631gd_conv_grid`) |
| `PBE0` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `6.111e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_pbe0_631gd_conv_grid`) |
| `SVWN5` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.734e-12` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_svwn5_631gd_conv_grid`) |
| `TPSS` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `4.043e-11` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_tpss_631gd_conv_grid`) |
| `M06-2X` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `6.253e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_m062x_631gd_conv_grid`) |
| `wB97X-D` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `4.547e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_wb97xd_631gd_conv_grid`) |
| `UB3LYP` | `ch3` / `6-31G(d)` (`cartesian`) `energy_ha` | `8.029e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`ch3_ub3lyp_631gd_conv_grid`) |
| `Force` | `h2o` / `6-31G(d)` (`cartesian`) `gradient_max_ha_bohr` | `1.168e-9` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd_grad`) |
| `Force` | `h2o` / `6-31G(d)` (`cartesian`) `gradient_max_ha_bohr` | `3.388e-10` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_grad`) |
| `Dipole` | `h2o` / `6-31G(d)` (`cartesian`) `dipole_au` | `2.465e-8` | `1.0e-4` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd_dipole`) |
| `Dipole` | `h2o` / `6-31G(d)` (`cartesian`) `dipole_au` | `1.858e-8` | `1.0e-4` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_dipole`) |
| `Freq` | `h2o_opt_pyscf` / `STO-3G` (`cartesian`) `freq_cm1` | `4.808e-2` | `1.0e0` | `validated` | `validation/matrix.toml` (`h2o_rhf_sto3g_freq`) |
| `MP2` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `8.851e-11` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_mp2_631gd`) |
| `UMP2` | `ch3` / `STO-3G` (`cartesian`) `energy_ha` | `2.558e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch3_ump2_sto3g`) |
| `CCSD` | `h2o` / `STO-3G` (`cartesian`) `energy_ha` | `3.861e-10` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_ccsd_sto3g`) |
| `ECP/GenECP` | `hi` / `LANL2DZ` (`cartesian`) `energy_ha` | `1.865e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`hi_rhf_lanl2dz`) |
| `ECP/GenECP (HI 1e/ECP diag)` | `hi` / `LANL2DZ` (`cartesian`) `ecp_diag` | `4.238e-11` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_hi_lanl2dz`) |
| `ECP/GenECP (I atom 1e/ECP diag)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `1.998e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz`) |
| `ECP/GenECP (I atom ECP params)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_params` | `0.000e0` | `1.0e-10` | `pending_ref` | `validation/matrix.toml` (`ecp_params_i_lanl2dz`) |
| `ECP/GenECP (I atom ablation: local)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `1.510e-13` | `1.0e-8` | `pending_ref` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz_local`) |
| `ECP/GenECP (I atom ablation: local+s)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `1.998e-13` | `1.0e-8` | `pending_ref` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz_local_s`) |
| `ECP/GenECP (I atom ablation: local+s+p)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `1.998e-13` | `1.0e-8` | `pending_ref` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz_local_sp`) |
<!-- VALIDATION_TABLE_END -->

> **ECP/GenECP Scope (`EXPERIMENTAL_METHODS`):** `ECP/GenECP` remains in `EXPERIMENTAL_METHODS`. **Validated:** single-point energies and one- and two-center 1e/ECP integrals with `LANL2DZ` on `I` and `HI` (`s` and `p` valence only, agreeing with PySCF to `1.83e-13`–`4.24e-11 Eh`). **Not yet validated:** `d` or `f` valence functions, spherical `d` handling, other ECP families, and molecules with several heavy atoms. **Unsupported:** ECP gradients, `Opt`, `Freq`, and `IRC` (return `UnsupportedFeature` because ECP nuclear derivatives are not wired into gradients/Hessians).

---

## Performance

### CI Comparison vs PySCF (4 threads, matched settings)

OpenQC's `B3LYP` results vs PySCF vary strongly by runner CPU:
- **AMD EPYC 9V74 (Azure):** `B3LYP` is **`1.6×` to `2.2×` faster** than PySCF.
- **Intel Xeon 6975P-C (AWS, KVM):** `B3LYP` is **`1.2×` to `1.7×` slower** than PySCF.
- **`RHF`:** **`1.7×` to `2.8×` slower** than PySCF.
- **Status:** The Intel Xeon slowdown (specifically in `libm`-heavy stages: XC evaluation, AO values on grid, and XC gradient) is **under investigation**. Diagnostic tools (`--runtime-probe`, `OPENQC_XC_STATS=1`, `OPENQC_FTZ=1`, `OPENQC_RHO_CUTOFF`, and `runtime-diagnostics.yml`) have been added.

**Matched settings:** conventional (non-density-fitted) integrals, unpruned `(99, 590)` Becke-Lebedev grids, `4` threads, matched SCF convergence tolerances (`|dE| < 1e-9 Eh` and gradient/commutator criteria), and 3 repeats (median reported).

### Laptop Benchmark (Single Consumer Machine)

Latest valid clean-tree laptop benchmark (`vinoth-lenovo-ideapad-2026-12-16-e6dcbaa.json`, `AMD Ryzen 5 5600H` 6C/12T, 31.6 GiB RAM, Windows 11, 1 warm-up + 3 measured runs, median reported; see [benchmarks/REPORT.md](benchmarks/REPORT.md) and [benchmarks/OPTIMIZATION_LOG.md](benchmarks/OPTIMIZATION_LOG.md)):

| Case (12 threads, CPU) | Baseline `873d8f3` (s) | Current `e6dcbaa` (s) | Speedup |
|---|---:|---:|---:|
| `water_rhf_sp` (RHF/6-31G(d)) | `2.1075` | `0.0440` | `47.9×` |
| `benzene_rhf_sp` (RHF/6-31G(d)) | `35.6266` | `1.1522` | `30.9×` |
| `benzene_b3lyp_sp` (B3LYP/6-31G(d)) | `44.1407` | `6.0481` | `7.3×` |
| `benzene_b3lyp_force` (B3LYP/6-31G(d)) | `58.8860` | `10.8455` | `5.4×` |
| `water_rhf_freq` (RHF/6-31G(d)) | `4.5832` | `0.3119` | `14.7×` |
| `glycine_b3lyp_sp` (B3LYP/6-31G(d)) | — | `4.7477` | — |
| `glycine_b3lyp_force` (B3LYP/6-31G(d)) | — | `7.4371` | — |

On memory-constrained systems where the in-core ERI cache or AO-on-grid cache exceeds the runtime budget, OpenQC falls back cleanly to direct J/K and recomputed AOs (`~2.2–3.3×` slower on 2-monomer glycine clusters, matching energies to `≤ 3.1e-12 Eh`).

---

## Known Limitations & License

- See [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md) for current limitations, containment rules, and hardware notes.
- Dual-licensed under [LICENSE-MIT](LICENSE-MIT) or [LICENSE-APACHE](LICENSE-APACHE). See [NOTICE](NOTICE) and [THIRD_PARTY_LICENSES](THIRD_PARTY_LICENSES).
