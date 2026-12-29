<p align="center">
  <img src="icons/openqc-cli.png" alt="OpenQC Logo" width="128" />
</p>

# OpenQC

**Independent, Open-Source, Pure-Rust Quantum Chemistry Computational Engine (`v<!-- version -->0.2.49<!-- /version -->`, `MIT OR Apache-2.0`)**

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
- **OS:** Windows 10/11 (`x86_64`) and Linux (`x86_64`; X11/Wayland + Vulkan/software rendering for `openqc-gui`). Linux `aarch64` is source-build only; macOS is paused until `v1.0.0`. See [docs/PLATFORMS.md](docs/PLATFORMS.md).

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
| Feature / Method | Tested Molecule, Basis & Quantity | `\|diff\|` | Tol | Status | Test / Source |
|---|---|---|---|---|---|
| `RHF` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.577e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd`) |
| `RHF` | `benzene` / `STO-3G` (`cartesian`) `energy_ha` | `7.020e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`benzene_rhf_sto3g`) |
| `RHF` | `benzene` / `6-31G(d)` (`cartesian`) `energy_ha` | `8.725e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`benzene_rhf_631gd`) |
| `UHF` | `ch3` / `6-31G(d)` (`cartesian`) `energy_ha` | `7.674e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch3_uhf_631gd`) |
| `ROHF` | `ch3` / `6-31G(d)` (`cartesian`) `energy_ha` | `9.663e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch3_rohf_631gd`) |
| `RHF` | `oh_minus` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.990e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`oh_minus_rhf_631gd`) |
| `RHF` | `h2o` / `6-31+G(d)` (`cartesian`) `energy_ha` | `1.450e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_631plusgd`) |
| `RHF` | `co` / `def2-SVP` (`spherical`) `energy_ha` | `4.277e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`co_rhf_def2svp`) |
| `B3LYP (coarse same-grid control)` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `9.379e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_coarse_grid`) |
| `B3LYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `8.953e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_same_grid`) |
| `PBE` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.933e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_pbe_631gd_same_grid`) |
| `BLYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.160e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_blyp_631gd_same_grid`) |
| `PBE0` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.563e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_pbe0_631gd_same_grid`) |
| `SVWN5` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.805e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_svwn5_631gd_same_grid`) |
| `TPSS` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `4.043e-11` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_tpss_631gd_same_grid`) |
| `M06-2X` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `7.248e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_m062x_631gd_same_grid`) |
| `wB97X-D` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `7.105e-14` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_wb97xd_631gd_same_grid`) |
| `B3LYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `7.674e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_conv_grid`) |
| `PBE` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.833e-12` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_pbe_631gd_conv_grid`) |
| `BLYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.032e-12` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_blyp_631gd_conv_grid`) |
| `PBE0` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.705e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_pbe0_631gd_conv_grid`) |
| `SVWN5` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.819e-12` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_svwn5_631gd_conv_grid`) |
| `TPSS` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `4.036e-11` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_tpss_631gd_conv_grid`) |
| `M06-2X` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `6.821e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_m062x_631gd_conv_grid`) |
| `wB97X-D` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `8.527e-14` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_wb97xd_631gd_conv_grid`) |
| `UB3LYP` | `ch3` / `6-31G(d)` (`cartesian`) `energy_ha` | `7.603e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`ch3_ub3lyp_631gd_conv_grid`) |
| `Force` | `h2o` / `6-31G(d)` (`cartesian`) `gradient_max_ha_bohr` | `1.168e-9` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd_grad`) |
| `Force` | `h2o` / `6-31G(d)` (`cartesian`) `gradient_max_ha_bohr` | `3.418e-10` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_grad`) |
| `Dipole` | `h2o` / `6-31G(d)` (`cartesian`) `dipole_au` | `3.316e-8` | `1.0e-4` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd_dipole`) |
| `Dipole` | `h2o` / `6-31G(d)` (`cartesian`) `dipole_au` | `7.190e-8` | `1.0e-4` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_dipole`) |
| `Freq` | `h2o_opt_pyscf` / `STO-3G` (`cartesian`) `freq_cm1` | `5.297e-2` | `1.0e0` | `validated` | `validation/matrix.toml` (`h2o_rhf_sto3g_freq`) |
| `MP2` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `8.848e-11` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_mp2_631gd`) |
| `UMP2` | `ch3` / `STO-3G` (`cartesian`) `energy_ha` | `2.565e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch3_ump2_sto3g`) |
| `CCSD` | `h2o` / `STO-3G` (`cartesian`) `energy_ha` | `3.861e-10` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_ccsd_sto3g`) |
| `ECP/GenECP` | `hi` / `LANL2DZ` (`cartesian`) `energy_ha` | `3.908e-14` | `1.0e-5` | `validated` | `validation/matrix.toml` (`hi_rhf_lanl2dz`) |
| `ECP/GenECP (HI 1e/ECP diag)` | `hi` / `LANL2DZ` (`cartesian`) `ecp_diag` | `4.238e-11` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_hi_lanl2dz`) |
| `ECP/GenECP (I atom 1e/ECP diag)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `1.998e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz`) |
| `ECP/GenECP (I atom ECP params)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_params` | `0.000e0` | `1.0e-10` | `validated` | `validation/matrix.toml` (`ecp_params_i_lanl2dz`) |
| `ECP/GenECP (I atom ablation: local)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `1.510e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz_local`) |
| `ECP/GenECP (I atom ablation: local+s)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `1.998e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz_local_s`) |
| `ECP/GenECP (I atom ablation: local+s+p)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `1.998e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz_local_sp`) |
| `RHF` | `h2o` / `6-31+G(d,p)` (`cartesian`) `energy_ha` | `1.933e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_631pgdp`) |
| `B3LYP` | `h2o` / `6-31+G(d,p)` (`cartesian`) `energy_ha` | `8.953e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631pgdp_same_grid`) |
| `RHF` | `h2o` / `6-31++G(d,p)` (`cartesian`) `energy_ha` | `1.819e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_631ppgdp`) |
| `RHF` | `h2o` / `6-311+G(d,p)` (`spherical`) `energy_ha` | `1.435e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_6311pgdp`) |
| `RHF` | `h2o` / `6-311++G(d,p)` (`spherical`) `energy_ha` | `1.890e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_6311ppgdp`) |
| `B3LYP` | `h2o` / `6-311++G(d,p)` (`spherical`) `energy_ha` | `9.379e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_6311ppgdp_same_grid`) |
| `RHF` | `h2o` / `6-311G(2df,2pd)` (`spherical`) `energy_ha` | `3.581e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_6311g_2df_2pd`) |
| `B3LYP` | `h2o` / `6-311G(2df,2pd)` (`spherical`) `energy_ha` | `2.842e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_6311g_2df_2pd_same_grid`) |
| `RHF` | `h2o` / `def2-SVPD` (`spherical`) `energy_ha` | `2.089e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_def2svpd`) |
| `B3LYP` | `h2o` / `def2-SVPD` (`spherical`) `energy_ha` | `1.123e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_def2svpd_same_grid`) |
| `RHF` | `h2o` / `def2-TZVP` (`spherical`) `energy_ha` | `1.918e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_def2tzvp`) |
| `B3LYP` | `h2o` / `def2-TZVP` (`spherical`) `energy_ha` | `8.811e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_def2tzvp_same_grid`) |
| `RHF` | `h2o` / `def2-TZVP` (`spherical`) `gradient_max_ha_bohr` | `6.523e-9` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_rhf_def2tzvp_grad`) |
| `RHF` | `h2s` / `def2-TZVP` (`spherical`) `energy_ha` | `1.251e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2s_rhf_def2tzvp`) |
| `B3LYP` | `h2s` / `def2-TZVP` (`spherical`) `energy_ha` | `9.095e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2s_b3lyp_def2tzvp_same_grid`) |
| `UHF` | `ch3` / `def2-TZVP` (`spherical`) `energy_ha` | `1.386e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch3_uhf_def2tzvp`) |
| `RHF` | `h2o` / `def2-TZVPP` (`spherical`) `energy_ha` | `2.032e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_def2tzvpp`) |
| `RHF` | `h2o` / `def2-TZVPD` (`spherical`) `energy_ha` | `1.691e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_def2tzvpd`) |
| `RHF` | `h2o` / `cc-pVTZ` (`spherical`) `energy_ha` | `4.093e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_ccpvtz`) |
| `B3LYP` | `h2o` / `cc-pVTZ` (`spherical`) `energy_ha` | `7.105e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_ccpvtz_same_grid`) |
| `RHF` | `h2o` / `cc-pVTZ` (`spherical`) `gradient_max_ha_bohr` | `1.189e-10` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_rhf_ccpvtz_grad`) |
| `RHF` | `h2s` / `cc-pVTZ` (`spherical`) `energy_ha` | `1.307e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2s_rhf_ccpvtz`) |
| `UHF` | `ch3` / `cc-pVTZ` (`spherical`) `energy_ha` | `1.108e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch3_uhf_ccpvtz`) |
| `RHF` | `co2` / `cc-pVTZ` (`spherical`) `energy_ha` | `6.992e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`co2_rhf_ccpvtz`) |
| `RHF` | `h2o` / `aug-cc-pVTZ` (`spherical`) `energy_ha` | `2.871e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_augccpvtz`) |
| `UHF` | `o2_anion` / `aug-cc-pVTZ` (`spherical`) `energy_ha` | `3.979e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`o2_anion_uhf_augccpvtz`) |
| `B3LYP` | `o2_anion` / `aug-cc-pVTZ` (`spherical`) `energy_ha` | `2.070e-9` | `1.0e-6` | `validated` | `validation/matrix.toml` (`o2_anion_ub3lyp_augccpvtz_same_grid`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_d3bj_disp`) |
| `D3BJ` | `benzene` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `3.469e-18` | `1.0e-9` | `validated` | `validation/matrix.toml` (`benzene_b3lyp_d3bj_disp`) |
| `D3BJ` | `glycine` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`glycine_b3lyp_d3bj_disp`) |
| `D3BJ` | `h2s` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2s_b3lyp_d3bj_disp`) |
| `D3BJ` | `co2` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`co2_b3lyp_d3bj_disp`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_pbe_d3bj_disp`) |
| `D3BJ` | `benzene` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `1.735e-18` | `1.0e-9` | `validated` | `validation/matrix.toml` (`benzene_pbe0_d3bj_disp`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_blyp_d3bj_disp`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_tpss_d3bj_disp`) |
| `D3ZERO` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_d3zero_disp`) |
| `D3ZERO` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_pbe0_d3zero_disp`) |
| `D3BJ_ATM` | `benzene` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`benzene_b3lyp_d3bj_atm_disp`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.165e-12` | `1.0e-8` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_d3bj_tot`) |
| `D3BJ` | `benzene` / `6-31G(d)` (`cartesian`) `energy_ha` | `9.948e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`benzene_b3lyp_d3bj_tot`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `gradient_max_ha_bohr` | `6.854e-7` | `1.0e-7` | `FAIL` | `validation/matrix.toml` (`h2o_b3lyp_d3bj_grad`) |
| `D3BJ` | `benzene` / `6-31G(d)` (`cartesian`) `gradient_max_ha_bohr` | `4.737e-8` | `1.0e-7` | `validated` | `validation/matrix.toml` (`benzene_b3lyp_d3bj_grad`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `freq_cm1` | `4.919e-2` | `1.0e0` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_d3bj_631gd_freq`) |
| `CPCM` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.288e-5` | `3.0e-4` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd_cpcm_water`) |
| `IEFPCM` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.283e-5` | `3.0e-4` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd_iefpcm_water`) |
| `COSMO` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.271e-5` | `3.0e-4` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd_cosmo_water`) |
| `CPCM` | `h2o` / `def2-SVP` (`spherical`) `energy_ha` | `1.599e-5` | `3.0e-4` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_def2svp_cpcm_water`) |
| `CPCM` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.750e-5` | `3.0e-4` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd_cpcm_chloroform`) |
| `CPCM` | `nh3` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.254e-5` | `3.0e-4` | `validated` | `validation/matrix.toml` (`nh3_rhf_631gd_cpcm_water`) |
| `IEFPCM` | `methanol` / `def2-SVP` (`spherical`) `energy_ha` | `1.635e-5` | `3.0e-4` | `validated` | `validation/matrix.toml` (`methanol_b3lyp_def2svp_iefpcm_water`) |
| `CPCM` | `formamide` / `6-31G(d)` (`cartesian`) `energy_ha` | `4.081e-5` | `3.0e-4` | `validated` | `validation/matrix.toml` (`formamide_rhf_631gd_cpcm_chloroform`) |
| `CPCM` | `na_plus` / `6-31G(d)` (`cartesian`) `energy_ha` | `5.767e-9` | `3.0e-4` | `validated` | `validation/matrix.toml` (`na_plus_rhf_631gd_cpcm_water`) |
| `CPCM` | `cl_minus` / `6-31G(d)` (`cartesian`) `energy_ha` | `6.356e-5` | `3.0e-4` | `validated` | `validation/matrix.toml` (`cl_minus_rhf_631gd_cpcm_water`) |
<!-- VALIDATION_TABLE_END -->

> **ECP/GenECP Scope (`EXPERIMENTAL_METHODS`):** `ECP/GenECP` remains in `EXPERIMENTAL_METHODS`. **Validated:** single-point energies and one- and two-center 1e/ECP integrals with `LANL2DZ` on `I` and `HI` (`s` and `p` valence only, agreeing with PySCF to `1.83e-13`–`4.24e-11 Eh`). **Not yet validated:** `d` or `f` valence functions, spherical `d` handling, other ECP families, and molecules with several heavy atoms. **Unsupported:** ECP gradients, `Opt`, `Freq`, and `IRC` (return `UnsupportedFeature` because ECP nuclear derivatives are not wired into gradients/Hessians).

---

## Performance

### CI Comparison vs PySCF (Commit `33010f6`, 4 Threads, Matched Settings)

Matched settings: conventional (non-density-fitted) integrals, unpruned `(99, 590)` Becke-Treutler-Lebedev grids, `4` threads, `%mem=8GB`, matched SCF convergence tolerances, 3 interleaved repeats (median reported).

| Case | OpenQC / PySCF Ratio (`Xeon 6975P-C` / `EPYC 7763`) | Summary |
|---|---|---|
| `B3LYP` SP | `0.16` to `0.24` | OpenQC is `4.2×` to `6.2×` faster than PySCF |
| `B3LYP` Force | `0.29` to `0.59` | OpenQC is `1.7×` to `3.4×` faster than PySCF |
| `benzene` `RHF` SP | `1.29` to `1.86` | Conventional integrals |
| `water` `RHF` Freq | `1.58` to `1.75` | Finite-difference Hessian |

See [docs/PERFORMANCE.md](docs/PERFORMANCE.md), [benchmarks/REPORT.md](benchmarks/REPORT.md), and [benchmarks/OPTIMIZATION_LOG.md](benchmarks/OPTIMIZATION_LOG.md) for methodology, calibration guard, and laptop benchmarks. On memory-constrained systems where the ERI or AO-on-grid cache exceeds the runtime budget, OpenQC falls back cleanly to direct J/K and recomputed AOs (`~2.2–3.3×` slower on 2-monomer glycine clusters, matching energies to `≤ 3.1e-12 Eh`).

---

## Documentation & Environment Variables

- [docs/USER_GUIDE.md](docs/USER_GUIDE.md) — CLI usage, input decks, outputs, cancellation, and memory behavior
- [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) — Crate map, SCF flow, ERI/AO caches, AVX2 dispatch, and convergence criteria
- [docs/ENVIRONMENT_VARIABLES.md](docs/ENVIRONMENT_VARIABLES.md) — Every `OPENQC_*` variable and CLI flag with defaults
- [docs/PERFORMANCE.md](docs/PERFORMANCE.md) — Benchmark methodology, calibration guard, and CI comparisons
- [docs/VALIDATION.md](docs/VALIDATION.md) — Validation matrix, sync gates, and reference regeneration
- [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md) — Standing engineering rules (`S1`–`S4`) and CI jobs
- [DIAGNOSTICS.md](DIAGNOSTICS.md) — Why `OPENQC_FTZ` and `OPENQC_RHO_CUTOFF` remain default off

---

## Known Limitations & License

- See [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md) for current limitations, containment rules, and hardware notes.
- Dual-licensed under [LICENSE-MIT](LICENSE-MIT) or [LICENSE-APACHE](LICENSE-APACHE). See [NOTICE](NOTICE) and [THIRD_PARTY_LICENSES](THIRD_PARTY_LICENSES).
