# OpenQC Worklog

## Done (through `v0.2.31`)

- **Empirical Dispersion (`v0.2.25`–`v0.2.30`)**: Added zero-dependency `crates/dispersion` runtime loader for optional `s-dftd3` (`LGPL-3.0-or-later`, kept mapped to avoid `libgomp` `dlclose` SIGSEGV), `map_functional_for_sdftd3`, `OPENQC_FUNCTIONALS`, `openqc dispersion-info --functionals`, ATM benzene FD test, keyword/job-runner/GUI wiring, `results.json` dispersion fields, `wB97X-D` XC-only notice, Linux `dispersion-tests` CI job (passing live), and Windows `dispersion-tests-windows` CI job (`continue-on-error: true`).
- **Validation (`v0.2.24`, `v0.2.31`)**: All **`68 / 68`** validation rows pass (`0 failed, 0 error, 0 pending_ref`) including `pyscf_nao` checks, all 11 MolSSI BSE basis sets (`H–Kr`), and `f`-function energies/gradients. Committed the 17 regenerated `*_same_grid.json` / `*_coarse_grid.json` files (zero `.reference_value` changes `> 1e-10`; 3 `real_density_xc_check` fields on `o2_anion_ub3lyp_augccpvtz_same_grid.json` shifted by `2.9e-10`–`5.5e-10`).
- **Platform policy (`v0.2.15`)**: macOS paused in CI and release workflows until `v1.0.0` (`docs/PLATFORMS.md`).
- **Windows `s-dftd3` local setup (`v0.2.32`–`v0.2.33`)**: Miniforge3 installed in `D:\Tools\miniforge3` (`openqc-dftd3` env), `LoadLibraryExW` + `LOAD_WITH_ALTERED_SEARCH_PATH` fix, case-insensitive `-D3BJ` fix.
- **Solvation audit & guards (`v0.2.34`)**: Audited `crates/solvation` (`docs/SOLVATION_AUDIT.md`). Fixed silent `SMD` Water fallback, blocked `SCRF` (including `SMD`) nuclear gradients until electrostatic PCM derivatives exist, blocked `SCRF` with `MP2`/`UMP2`/`CCSD`/`CASSCF`/`CIS`/`TD-DFT`/`NMR`, rejected unimplemented `SCRF` keywords (`read`, `dipole`, `onsager`, `scipcm`, `externaliteration`, `nonequilibrium`, `radii=`, `surface=`, `a0=`), labeled SMD log output `SMD (experimental)`, validated `eps >= 1.0` and `vdw_scale > 0.0`, and added self-contained physics tests (`crates/solvation/tests/physics_checks.rs`).
- **NMR audit & GIAO design (`v0.2.35`)**: Audited `crates/scf-core/src/nmr.rs` and `crates/molecular-integrals/src/nmr.rs`, authored `docs/NMR_DESIGN.md` (equations, citations, angular-momentum analysis, memory/cost estimates, invariant/finite-field test plan, PySCF `pyscf-properties` validation matrix at `0.05 ppm`), and added staged roadmap in `docs/ROADMAP_COVERAGE.md`.
- **D3 rows, solvation exporter & numerical PCM gradient (`v0.2.36`)**: Added `dftd3-python` and `pyscf.solvent.PCM` exporters to `validation/generate_references.py`, `openqc --export-cavity <path>`, 17 D3 + 10 solvation `pending_ref` rows in `validation/matrix.toml` (with `glycine`, `nh3`, `methanol`, `formamide`, `na_plus`, `cl_minus` in `validation/molecules.toml`), live job-level D3 tests (`crates/job-runner/tests/d3_integration.rs`), `numerical_solvation_gradient` fallback (`OPENQC_SOLV_GRAD_STEP`, default `0.005` Bohr; `SMD` remains blocked), and solvation gradient integration tests (`crates/job-runner/tests/solvation_grad.rs`).
- **D3 & solvation references verified (`v0.2.39`)**: Committed 27 new and 77 refreshed reference JSONs (`pyscf 2.15.1`, `pyscf-dispersion 1.7.0`, `dftd3-python 1.7.0`). Promoted **21** passing rows via runner (`89 passed, 6 failed, 0 error, 0 pending_ref`): all `10/10` solvation rows (`5.77e-9`–`6.36e-5 Eh`) and `11/17` D3 rows (`0.000e0` on `D3(BJ)`/`ATM`, `4.92e-2 cm^-1` on `Freq`).
- **Fixed D3 references promoted (`v0.2.41`)**: Committed regenerated references (`script_sha256` updated, zero package version changes in `VERSIONS.txt`). Promoted 4 more rows (`93 passed, 2 failed, 0 error, 0 pending_ref`): both `D3ZERO` rows (`0.000e0`) and both `B3LYP-D3(BJ)` total energies (`5.97e-13`–`1.27e-12 Eh`). The only 2 remaining rows (`h2o_b3lyp_d3bj_grad` `8.113e-7`, `benzene_b3lyp_d3bj_grad` `2.507e-6` vs `1e-7` tol) match the exact PySCF `grid_response = True` vs `False` DFT gradient shift (`0.01395938 - 0.01395857 = 8.11e-7 Eh/bohr` on `H2O`), not a D3 error.

## Open

- Decide whether `h2o_b3lyp_d3bj_grad` and `benzene_b3lyp_d3bj_grad` should match OpenQC's `grid_response = none` convention (`h2o_b3lyp_631gd_grad` uses `1e-5` tol) or await analytic Becke-weight grid-response derivatives in `dft-core`.
- Fix `input-parser` paren-splitting bug for `EmpiricalDispersion=GD3BJ(ATM)`.
- Implement Stage 1 HF GIAO starting with `crates/molecular-integrals/src/giao.rs` (`docs/NMR_DESIGN.md`).

- Analytic PCM/SwiG electrostatic nuclear gradients (`docs/SOLVATION_AUDIT.md` section E2) and/or numerical gradient fallback for `SCRF` `Force`/`Opt`/`Freq`/`IRC`.
- External solvation validation rows (`pending_ref` + PySCF `ddCOSMO`/`PCM` reference exporter) and `SMD` validation against an external reference implementation (`SMD` stays in `EXPERIMENTAL_METHODS`).

- Add `dftd3-python` exporter to `validation/generate_references.py`, `pending_ref` D3 validation rows to `validation/matrix.toml`, and regenerate references in GitHub Actions (none of the copied files in this run were new D3 rows).
- Job-level D3 tests (SP/Force/Opt/Freq/ghost/headless GUI) gated on library presence.
- Confirm Windows `dispersion-tests-windows` CI job and remove `continue-on-error: true` once stable.
- Water `B3LYP/6-31G(d) Opt Freq` at 4 threads is `6.218 s` (down from `9.936 s`), above the `3.5 s` target because `xc_evaluation` (`3.44 s`) and `gradient_xc` (`1.28 s`) dominate remaining wall time.
- `wB97X-D` empirical dispersion pair term (currently XC-only; documented and flagged).
