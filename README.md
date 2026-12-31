<p align="center">
  <img src="icons/openqc-cli.png" alt="OpenQC Logo" width="128" />
</p>

# OpenQC

**Independent, Open-Source, Pure-Rust Quantum Chemistry Computational Engine (`v<!-- version -->0.2.80<!-- /version -->`, `MIT OR Apache-2.0`)**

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
| `RHF` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.592e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd`) |
| `RHF` | `benzene` / `STO-3G` (`cartesian`) `energy_ha` | `6.906e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`benzene_rhf_sto3g`) |
| `UHF` | `ch3` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.180e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch3_uhf_631gd`) |
| `ROHF` | `ch3` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.400e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch3_rohf_631gd`) |
| `RHF` | `oh_minus` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.421e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`oh_minus_rhf_631gd`) |
| `RHF` | `h2o` / `6-31+G(d)` (`cartesian`) `energy_ha` | `1.393e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_631plusgd`) |
| `RHF` | `co` / `def2-SVP` (`spherical`) `energy_ha` | `4.491e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`co_rhf_def2svp`) |
| `B3LYP (coarse same-grid control)` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `7.105e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_coarse_grid`) |
| `B3LYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `9.948e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_same_grid`) |
| `PBE` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.876e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_pbe_631gd_same_grid`) |
| `BLYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.245e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_blyp_631gd_same_grid`) |
| `PBE0` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.132e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_pbe0_631gd_same_grid`) |
| `SVWN5` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.876e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_svwn5_631gd_same_grid`) |
| `TPSS` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `4.046e-11` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_tpss_631gd_same_grid`) |
| `M06-2X` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `8.811e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_m062x_631gd_same_grid`) |
| `wB97X-D` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.421e-14` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_wb97xd_631gd_same_grid`) |
| `B3LYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `8.384e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_conv_grid`) |
| `PBE` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.918e-12` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_pbe_631gd_conv_grid`) |
| `BLYP` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.160e-12` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_blyp_631gd_conv_grid`) |
| `PBE0` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.990e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_pbe0_631gd_conv_grid`) |
| `SVWN5` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.734e-12` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_svwn5_631gd_conv_grid`) |
| `TPSS` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `4.043e-11` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_tpss_631gd_conv_grid`) |
| `M06-2X` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `5.826e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_m062x_631gd_conv_grid`) |
| `wB97X-D` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.421e-14` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_wb97xd_631gd_conv_grid`) |
| `UB3LYP` | `ch3` / `6-31G(d)` (`cartesian`) `energy_ha` | `3.482e-13` | `1.0e-5` | `validated` | `validation/matrix.toml` (`ch3_ub3lyp_631gd_conv_grid`) |
| `Force` | `h2o` / `6-31G(d)` (`cartesian`) `gradient_max_ha_bohr` | `1.168e-9` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd_grad`) |
| `Force` | `h2o` / `6-31G(d)` (`cartesian`) `gradient_max_ha_bohr` | `3.394e-10` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_grad`) |
| `Dipole` | `h2o` / `6-31G(d)` (`cartesian`) `dipole_au` | `3.316e-8` | `1.0e-4` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd_dipole`) |
| `Dipole` | `h2o` / `6-31G(d)` (`cartesian`) `dipole_au` | `7.191e-8` | `1.0e-4` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631gd_dipole`) |
| `Freq` | `h2o_opt_pyscf` / `STO-3G` (`cartesian`) `freq_cm1` | `5.297e-2` | `1.0e0` | `validated` | `validation/matrix.toml` (`h2o_rhf_sto3g_freq`) |
| `MP2` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `8.849e-11` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_mp2_631gd`) |
| `UMP2` | `ch3` / `STO-3G` (`cartesian`) `energy_ha` | `2.522e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch3_ump2_sto3g`) |
| `CCSD` | `h2o` / `STO-3G` (`cartesian`) `energy_ha` | `3.861e-10` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_ccsd_sto3g`) |
| `ECP/GenECP` | `hi` / `LANL2DZ` (`cartesian`) `energy_ha` | `3.375e-14` | `1.0e-5` | `validated` | `validation/matrix.toml` (`hi_rhf_lanl2dz`) |
| `ECP/GenECP (HI 1e/ECP diag)` | `hi` / `LANL2DZ` (`cartesian`) `ecp_diag` | `4.238e-11` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_hi_lanl2dz`) |
| `ECP/GenECP (I atom 1e/ECP diag)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `2.016e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz`) |
| `ECP/GenECP (I atom ECP params)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_params` | `0.000e0` | `1.0e-10` | `validated` | `validation/matrix.toml` (`ecp_params_i_lanl2dz`) |
| `ECP/GenECP (I atom ablation: local)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `1.457e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz_local`) |
| `ECP/GenECP (I atom ablation: local+s)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `2.016e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz_local_s`) |
| `ECP/GenECP (I atom ablation: local+s+p)` | `i_atom` / `LANL2DZ` (`cartesian`) `ecp_diag` | `2.016e-13` | `1.0e-8` | `validated` | `validation/matrix.toml` (`ecp_diag_i_lanl2dz_local_sp`) |
| `RHF` | `h2o` / `6-31+G(d,p)` (`cartesian`) `energy_ha` | `1.961e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_631pgdp`) |
| `B3LYP` | `h2o` / `6-31+G(d,p)` (`cartesian`) `energy_ha` | `8.242e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_631pgdp_same_grid`) |
| `RHF` | `h2o` / `6-31++G(d,p)` (`cartesian`) `energy_ha` | `1.307e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_631ppgdp`) |
| `RHF` | `h2o` / `6-311+G(d,p)` (`spherical`) `energy_ha` | `1.734e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_6311pgdp`) |
| `RHF` | `h2o` / `6-311++G(d,p)` (`spherical`) `energy_ha` | `1.904e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_6311ppgdp`) |
| `B3LYP` | `h2o` / `6-311++G(d,p)` (`spherical`) `energy_ha` | `5.116e-13` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_6311ppgdp_same_grid`) |
| `RHF` | `h2o` / `6-311G(2df,2pd)` (`spherical`) `energy_ha` | `2.828e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_6311g_2df_2pd`) |
| `RHF` | `h2o` / `def2-SVPD` (`spherical`) `energy_ha` | `2.075e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_def2svpd`) |
| `B3LYP` | `h2o` / `def2-SVPD` (`spherical`) `energy_ha` | `1.151e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_def2svpd_same_grid`) |
| `RHF` | `h2o` / `def2-TZVP` (`spherical`) `energy_ha` | `2.117e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_def2tzvp`) |
| `RHF` | `h2o` / `cc-pVTZ` (`spherical`) `energy_ha` | `2.970e-12` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_rhf_ccpvtz`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_d3bj_disp`) |
| `D3BJ` | `benzene` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`benzene_b3lyp_d3bj_disp`) |
| `D3BJ` | `glycine` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `1.735e-18` | `1.0e-9` | `validated` | `validation/matrix.toml` (`glycine_b3lyp_d3bj_disp`) |
| `D3BJ` | `h2s` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2s_b3lyp_d3bj_disp`) |
| `D3BJ` | `co2` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`co2_b3lyp_d3bj_disp`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_pbe_d3bj_disp`) |
| `D3BJ` | `benzene` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `1.735e-18` | `1.0e-9` | `validated` | `validation/matrix.toml` (`benzene_pbe0_d3bj_disp`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_blyp_d3bj_disp`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_tpss_d3bj_disp`) |
| `D3ZERO` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_d3zero_disp`) |
| `D3ZERO` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_pbe0_d3zero_disp`) |
| `D3BJ_ATM` | `benzene` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`benzene_b3lyp_d3bj_atm_disp`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `1.265e-12` | `1.0e-8` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_d3bj_tot`) |
| `D3BJ` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_grad_max_ha_bohr` | `8.105e-15` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_d3bj_disp_grad`) |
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
| `HF GIAO NMR` | `h2o` / `6-31G(d)` (`cartesian`) `nmr_iso_ppm` | `5.308e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`h2o_rhf_631gd_nmr`) |
| `HF GIAO NMR` | `h2o` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `6.203e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`h2o_rhf_def2svp_nmr`) |
| `HF GIAO NMR` | `h2o` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `7.269e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`h2o_rhf_def2tzvp_nmr`) |
| `HF GIAO NMR` | `h2o` / `cc-pVTZ` (`spherical`) `nmr_iso_ppm` | `9.232e-8` | `5.0e-2` | `validated` | `validation/matrix.toml` (`h2o_rhf_ccpvtz_nmr`) |
| `HF GIAO NMR` | `ch4` / `6-31G(d)` (`cartesian`) `nmr_iso_ppm` | `1.156e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`ch4_rhf_631gd_nmr`) |
| `HF GIAO NMR` | `ch4` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `7.606e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`ch4_rhf_def2svp_nmr`) |
| `HF GIAO NMR` | `ch4` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `1.729e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`ch4_rhf_def2tzvp_nmr`) |
| `HF GIAO NMR` | `ch4` / `cc-pVTZ` (`spherical`) `nmr_iso_ppm` | `1.717e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`ch4_rhf_ccpvtz_nmr`) |
| `HF GIAO NMR` | `nh3` / `6-31G(d)` (`cartesian`) `nmr_iso_ppm` | `1.821e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`nh3_rhf_631gd_nmr`) |
| `HF GIAO NMR` | `nh3` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `4.848e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`nh3_rhf_def2svp_nmr`) |
| `HF GIAO NMR` | `nh3` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `1.062e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`nh3_rhf_def2tzvp_nmr`) |
| `HF GIAO NMR` | `nh3` / `cc-pVTZ` (`spherical`) `nmr_iso_ppm` | `1.119e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`nh3_rhf_ccpvtz_nmr`) |
| `HF GIAO NMR` | `hf` / `6-31G(d)` (`cartesian`) `nmr_iso_ppm` | `2.116e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`hf_rhf_631gd_nmr`) |
| `HF GIAO NMR` | `hf` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `2.104e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`hf_rhf_def2svp_nmr`) |
| `HF GIAO NMR` | `hf` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `6.385e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`hf_rhf_def2tzvp_nmr`) |
| `HF GIAO NMR` | `hf` / `cc-pVTZ` (`spherical`) `nmr_iso_ppm` | `1.887e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`hf_rhf_ccpvtz_nmr`) |
| `HF GIAO NMR` | `co` / `6-31G(d)` (`cartesian`) `nmr_iso_ppm` | `1.826e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`co_rhf_631gd_nmr`) |
| `HF GIAO NMR` | `co` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `2.271e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`co_rhf_def2svp_nmr`) |
| `HF GIAO NMR` | `c2h4` / `6-31G(d)` (`cartesian`) `nmr_iso_ppm` | `3.222e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`c2h4_rhf_631gd_nmr`) |
| `HF GIAO NMR` | `c2h4` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `1.017e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`c2h4_rhf_def2svp_nmr`) |
| `DFT GIAO NMR` | `h2o` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `1.293e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_def2svp_nmr`) |
| `DFT GIAO NMR` | `h2o` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `3.873e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_def2tzvp_nmr`) |
| `DFT GIAO NMR` | `ch4` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `3.678e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`ch4_b3lyp_def2svp_nmr`) |
| `DFT GIAO NMR` | `ch4` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `1.762e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`ch4_b3lyp_def2tzvp_nmr`) |
| `DFT GIAO NMR` | `nh3` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `2.646e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`nh3_b3lyp_def2svp_nmr`) |
| `DFT GIAO NMR` | `nh3` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `4.593e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`nh3_b3lyp_def2tzvp_nmr`) |
| `DFT GIAO NMR` | `hf` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `3.882e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`hf_b3lyp_def2svp_nmr`) |
| `DFT GIAO NMR` | `hf` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `1.095e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`hf_b3lyp_def2tzvp_nmr`) |
| `DFT GIAO NMR` | `co` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `7.124e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`co_b3lyp_def2svp_nmr`) |
| `DFT GIAO NMR` | `c2h4` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `1.902e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`c2h4_b3lyp_def2svp_nmr`) |
| `DFT GIAO NMR` | `h2o` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `6.570e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`h2o_pbe_def2svp_nmr`) |
| `DFT GIAO NMR` | `h2o` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `4.566e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`h2o_pbe_def2tzvp_nmr`) |
| `DFT GIAO NMR` | `ch4` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `5.014e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`ch4_pbe_def2svp_nmr`) |
| `DFT GIAO NMR` | `ch4` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `2.449e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`ch4_pbe_def2tzvp_nmr`) |
| `DFT GIAO NMR` | `nh3` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `1.316e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`nh3_pbe_def2svp_nmr`) |
| `DFT GIAO NMR` | `nh3` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `2.537e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`nh3_pbe_def2tzvp_nmr`) |
| `DFT GIAO NMR` | `hf` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `2.066e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`hf_pbe_def2svp_nmr`) |
| `DFT GIAO NMR` | `hf` / `def2-TZVP` (`spherical`) `nmr_iso_ppm` | `1.317e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`hf_pbe_def2tzvp_nmr`) |
| `DFT GIAO NMR` | `co` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `3.268e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`co_pbe_def2svp_nmr`) |
| `DFT GIAO NMR` | `c2h4` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `2.895e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`c2h4_pbe_def2svp_nmr`) |
| `DFT GIAO NMR` | `h2o` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `1.443e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`h2o_svwn5_def2svp_nmr`) |
| `DFT GIAO NMR` | `ch4` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `1.075e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`ch4_svwn5_def2svp_nmr`) |
| `DFT GIAO NMR` | `h2o` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `1.679e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`h2o_blyp_def2svp_nmr`) |
| `DFT GIAO NMR` | `ch4` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `4.127e-7` | `5.0e-2` | `validated` | `validation/matrix.toml` (`ch4_blyp_def2svp_nmr`) |
| `DFT GIAO NMR` | `h2o` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `1.479e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`h2o_pbe0_def2svp_nmr`) |
| `DFT GIAO NMR` | `ch4` / `def2-SVP` (`spherical`) `nmr_iso_ppm` | `1.070e-6` | `5.0e-2` | `validated` | `validation/matrix.toml` (`ch4_pbe0_def2svp_nmr`) |
| `RI-JK` | `h2o` / `def2-SVP` (`spherical`) `energy_ha` | `3.823e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_rhf_def2svp_rijk`) |
| `RI-J` | `h2o` / `def2-SVP` (`spherical`) `energy_ha` | `8.129e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_pbe_def2svp_rij`) |
| `RI-JK` | `h2o` / `def2-TZVP` (`spherical`) `energy_ha` | `5.755e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_def2tzvp_rijk`) |
| `RI-MP2` | `h2o` / `def2-SVP` (`spherical`) `energy_ha` | `7.718e-11` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_mp2_def2svp_rimp2`) |
| `libxc` | `h2o` / `def2-SVP` (`spherical`) `energy_ha` | `5.684e-14` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_scan_def2svp`) |
| `libxc` | `ch3` / `def2-SVP` (`spherical`) `energy_ha` | `1.371e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`ch3_scan_def2svp`) |
| `libxc` | `h2o` / `def2-SVP` (`spherical`) `energy_ha` | `8.953e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_r2scan_def2svp`) |
| `libxc` | `ch3` / `def2-SVP` (`spherical`) `energy_ha` | `5.045e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`ch3_r2scan_def2svp`) |
| `libxc` | `h2o` / `def2-SVP` (`spherical`) `energy_ha` | `7.248e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_cam_b3lyp_def2svp`) |
| `libxc` | `ch3` / `def2-SVP` (`spherical`) `energy_ha` | `1.130e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`ch3_cam_b3lyp_def2svp`) |
| `libxc` | `h2o` / `def2-SVP` (`spherical`) `energy_ha` | `8.100e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_wb97x_def2svp`) |
| `libxc` | `ch3` / `def2-SVP` (`spherical`) `energy_ha` | `6.963e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`ch3_wb97x_def2svp`) |
| `libxc` | `h2o` / `def2-SVP` (`spherical`) `energy_ha` | `1.918e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_revpbe_def2svp`) |
| `libxc` | `ch3` / `def2-SVP` (`spherical`) `energy_ha` | `2.437e-12` | `1.0e-7` | `validated` | `validation/matrix.toml` (`ch3_revpbe_def2svp`) |
| `libxc` | `h2o` / `def2-SVP` (`spherical`) `energy_ha` | `5.542e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`h2o_m06l_def2svp`) |
| `libxc` | `ch3` / `def2-SVP` (`spherical`) `energy_ha` | `8.455e-13` | `1.0e-7` | `validated` | `validation/matrix.toml` (`ch3_m06l_def2svp`) |
| `D4` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `2.168e-19` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_d4_disp`) |
| `D4` | `benzene` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `0.000e0` | `1.0e-9` | `validated` | `validation/matrix.toml` (`benzene_b3lyp_d4_disp`) |
| `D4` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `1.084e-19` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_pbe_d4_disp`) |
| `D4` | `h2o` / `def2-SVP` (`spherical`) `dispersion_ha` | `3.388e-20` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_r2scan_d4_disp`) |
| `D4_2B` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `1.626e-19` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_d4_2b_disp`) |
| `D4` | `h2o` / `6-31G(d)` (`cartesian`) `dispersion_grad_max_ha_bohr` | `5.051e-15` | `1.0e-9` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_d4_disp_grad`) |
| `D4` | `oh_minus` / `6-31G(d)` (`cartesian`) `dispersion_ha` | `1.355e-19` | `1.0e-9` | `validated` | `validation/matrix.toml` (`oh_minus_pbe_d4_disp`) |
| `CIS` | `h2o` / `def2-SVP` (`spherical`) `excitation_energies_ha` | `5.561e-9` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_cis_def2svp`) |
| `CIS` | `ch2o` / `def2-SVP` (`spherical`) `excitation_energies_ha` | `6.533e-9` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch2o_cis_def2svp`) |
| `TD-DFT` | `h2o` / `def2-SVP` (`spherical`) `excitation_energies_ha` | `2.337e-8` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_tda_def2svp`) |
| `TD-DFT` | `ch2o` / `def2-SVP` (`spherical`) `excitation_energies_ha` | `2.564e-9` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch2o_b3lyp_tda_def2svp`) |
| `TD-DFT` | `h2o` / `def2-SVP` (`spherical`) `excitation_energies_ha` | `2.335e-8` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_b3lyp_td_def2svp`) |
| `TD-DFT` | `ch2o` / `def2-SVP` (`spherical`) `excitation_energies_ha` | `2.566e-9` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch2o_b3lyp_td_def2svp`) |
| `TD-DFT` | `h2o` / `def2-SVP` (`spherical`) `excitation_energies_ha` | `1.888e-8` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_pbe0_tda_def2svp`) |
| `TD-DFT` | `ch2o` / `def2-SVP` (`spherical`) `excitation_energies_ha` | `4.739e-9` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch2o_pbe0_tda_def2svp`) |
| `TD-DFT` | `h2o` / `def2-SVP` (`spherical`) `excitation_energies_ha` | `1.885e-8` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_pbe0_td_def2svp`) |
| `TD-DFT` | `ch2o` / `def2-SVP` (`spherical`) `excitation_energies_ha` | `4.740e-9` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch2o_pbe0_td_def2svp`) |
| `Opt` | `h2o` / `STO-3G` (`cartesian`) `opt_energy_ha` | `5.370e-9` | `1.0e-6` | `validated` | `validation/matrix.toml` (`h2o_hf_sto3g_opt_geom`) |
| `Opt` | `ch2o` / `STO-3G` (`cartesian`) `opt_energy_ha` | `3.891e-9` | `1.0e-6` | `validated` | `validation/matrix.toml` (`ch2o_hf_sto3g_opt_geom`) |
| `Opt=Tight` | `c2h6` / `STO-3G` (`cartesian`) `opt_energy_ha` | `1.884e-8` | `1.0e-7` | `pending_ref` | `validation/matrix.toml` (`c2h6_hf_sto3g_opt_geom`) |
| `Freq` | `h2o` / `STO-3G` (`cartesian`) `zpe_ha` | `8.833e-8` | `1.0e-5` | `validated` | `validation/matrix.toml` (`h2o_hf_sto3g_thermo`) |
| `wB97X-D` | `h2o` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.682e-5` | `1.0e-8` | `known_mismatch` | `validation/matrix.toml` (`h2o_wb97xd_631gd_psi4_total`) |
| `wB97X-D` | `ch3` / `6-31G(d)` (`cartesian`) `energy_ha` | `2.586e-4` | `1.0e-8` | `known_mismatch` | `validation/matrix.toml` (`ch3_wb97xd_631gd_psi4_total`) |
| `wB97X-D` | `h2o` / `6-31G(d)` (`cartesian`) `wb97xd_dispersion_ha` | `-` | `1.0e-9` | `pending_ref` | `validation/matrix.toml` (`h2o_wb97xd_631gd_psi4_disp`) |
| `wB97X-D` | `ch3` / `6-31G(d)` (`cartesian`) `wb97xd_dispersion_ha` | `-` | `1.0e-9` | `pending_ref` | `validation/matrix.toml` (`ch3_wb97xd_631gd_psi4_disp`) |
| `wB97X-D` | `glycine` / `6-31G(d)` (`cartesian`) `wb97xd_dispersion_ha` | `-` | `1.0e-9` | `pending_ref` | `validation/matrix.toml` (`glycine_wb97xd_631gd_psi4_disp`) |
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
