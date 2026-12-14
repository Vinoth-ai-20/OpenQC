# OpenQC

**Independent, Open-Source, Pure-Rust Quantum Chemistry Computational Engine (`MIT OR Apache-2.0`)**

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
| Feature / Method | Tested Molecule, Basis & Quantity | Status | Test / Source |
|---|---|---|---|
| `RHF` | `H2O` / `STO-3G` total energy (`-74.963019153450 Eh`) | Validated vs PySCF | `correlation-methods/tests/corr_tests.rs::h2o_ccsd_ccsdt_and_casscf_match_pyscf_references` |
| `CCSD`, `CCSD(T)` | `H2O` / `STO-3G` total energy (`-75.012454516025 Eh`, `-75.012521926932 Eh`) | Validated on `H2O/STO-3G` only; `CCSD(T)` marked `EXPERIMENTAL` generally | `correlation-methods/tests/corr_tests.rs::h2o_ccsd_ccsdt_and_casscf_match_pyscf_references` |
| `CASSCF(4,4)` | `H2O` / `STO-3G` (`-75.008561745937 Eh`) & `6-31G(d)` (`-76.062261230808 Eh`) total energy | Validated on `H2O` only; marked `EXPERIMENTAL` generally | `correlation-methods/tests/corr_tests.rs::h2o_ccsd_ccsdt_and_casscf_match_pyscf_references` |
| `TPSS`, `M06-2X`, `wB97X-D` | Sample `(rho, gamma, tau)` grid points: XC energy density & potential derivatives (not total SCF energies) | Validated vs LibXC at sample points | `dft-core/src/xc_meta.rs::meta_gga_and_wb97xd_match_libxc_and_finite_differences` |
| 1e / 2e STO-1G integrals | `H` 1s primitive overlap, kinetic, nuclear attraction, and `(ss\|ss)` ERI | Validated vs closed-form analytical values | `validation-fixtures/src/lib.rs::single_primitive_1s_matches_closed_form_integrals` |
| `UHF`, `ROHF`, `MP2`, `UMP2`, `DFT` SCF (`SVWN5`, `PBE`, `BLYP`, `B3LYP`, `B3LYP5`, `PBE0`, `TPSS`, `M06-2X`, `wB97X-D`), gradients, `Freq` | Pending `validation/generate_references.py` run in Linux/WSL/Actions | Pending matrix reference generation | `validation/matrix.toml` |
| `CCSD(T)`, `CASSCF`, `SMD`, `Anharmonic`, `Raman`, `IRC`, `QST2/QST3`, `ECP/GenECP`, `CIS`/`TD-DFT`, HF `NMR` (common gauge origin), `NBO`-style | Internal consistency / finite-difference tests only | `EXPERIMENTAL` (header banner + GUI badge) | Not yet validated against external references |
| `DFT NMR`, `D3(BJ)` (`EmpiricalDispersion=GD3BJ`, `-D3`, `-D3BJ`) | All inputs | Disabled (`UnsupportedFeature`) | Blocked in parser, engine, and GUI in this release |
<!-- VALIDATION_TABLE_END -->

---

## Known Limitations & License

- See [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md) for current limitations, containment rules, and hardware notes.
- Dual-licensed under [LICENSE-MIT](LICENSE-MIT) or [LICENSE-APACHE](LICENSE-APACHE). See [NOTICE](NOTICE) and [THIRD_PARTY_LICENSES](THIRD_PARTY_LICENSES).
