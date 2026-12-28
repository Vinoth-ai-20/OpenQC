# OpenQC Worklog

## Done (through `v0.2.42`)

- **Validation matrix (`94/95` passing, `v0.2.44`)**: All `68/68` core/basis/`f`-function/ECP rows, all `10/10` solvation rows (`5.77e-9`–`6.36e-5 Eh` vs PySCF `2.15.1`), all `12/12` `dispersion_ha` rows (`0.000e0`–`1.735e-18 Eh`), both `B3LYP-D3(BJ)` total energies (`9.95e-13`–`1.17e-12 Eh`), `benzene_b3lyp_d3bj_grad` (`4.737e-8 Eh/bohr`), and `h2o_b3lyp_d3bj_631gd_freq` (`4.92e-2 cm^-1`). Only `h2o_b3lyp_d3bj_grad` remains (`6.854e-7` vs `1.0e-7` tol).
- **Empirical dispersion (`s-dftd3`)**: Zero-dependency runtime loader (`crates/dispersion`, `LoadLibraryExW` + `LOAD_WITH_ALTERED_SEARCH_PATH` on Windows, no `dlclose` for `libgomp` safety), `openqc dispersion-info --functionals`, live Linux/Windows CI jobs, local Windows Miniforge setup, and `EmpiricalDispersion=GD3BJ(ATM)` nested-paren parser fix (`v0.2.42`).
- **Continuum solvation (`SCRF`)**: Audit (`docs/SOLVATION_AUDIT.md`), guards blocking unimplemented combinations and silent `SMD` Water fallback, `SMD (experimental)` log label, SwiG physics tests (`crates/solvation/tests/physics_checks.rs`), `openqc run --export-cavity`, `pyscf.solvent.PCM` exporter, and central-difference numerical gradient fallback (`OPENQC_SOLV_GRAD_STEP`, default `0.005` Bohr; `SMD` stays blocked).
- **NMR audit & GIAO design**: Audited `crates/scf-core/src/nmr.rs` and `crates/molecular-integrals/src/nmr.rs`; authored `docs/NMR_DESIGN.md` and `docs/ROADMAP_COVERAGE.md`.
- **DFT grid-response convention (`v0.2.42`)**: Aligned D3 gradient rows in `validation/generate_references.py` and `validation/matrix.toml` with PySCF's default `grid_response = False` and documented in `docs/DFT_GRID_RESPONSE.md`.
- **NMR Stage 1A (`v0.2.43`)**: Implemented one-electron GIAO derivative integrals (`S^B`, `T^B`, `V^B`, `dia_GIAO` up to `f` shells, Cartesian & spherical) in `crates/molecular-integrals/src/giao.rs` with antisymmetry (`1.1e-16`–`1.3e-15`), gauge-origin shift (`8.9e-16`), finite-field complex London-orbital checks (`4.8e-13`–`8.2e-12` for `s`–`f`), and `def2-TZVP` timings (`0.159 s` / `1.210 s` for benzene).
- **NMR Stage 1B–1D & `h2o_b3lyp_d3bj_grad` triage (`v0.2.45`)**: Triaged `h2o_b3lyp_d3bj_grad` (OpenQC D3 exact; PySCF unpruned `(99,590)` `grid_response=False` DFT gradient has `+7.170e-7` translational-sum residual on atom 0 `z`). Implemented direct Schwarz-screened `rayon` $G^B[P]$ skeleton (`giao.rs`), fixed `k_mat[1][2]` swapped index pair in `dia_GIAO`, replaced dense MO-ERI/LU CPHF with direct iterative PCG (`DEFAULT_CPHF_MAG_TOL = 1e-8`), and wired closed-shell **HF GIAO** into `compute_nmr_shielding` (verified `H2O/6-31G(d)` gauge-origin diff `9.390e-7 ppm`, `CH4`/`NH3` symmetry `< 1e-4 ppm`, `He/cc-pVTZ` Lamb limit `59.8919 ppm`, `para = 0.000e0`). Added `pyscf-properties` to `regenerate-validation.yml`.
- **NMR PySCF validation scaffolding (`v0.2.47`)**: Added `ch4`, `hf`, `c2h4` to `validation/molecules.toml`; added `nmr_iso_ppm` exporter (`pyscf.prop.nmr.RHF`) to `validation/generate_references.py`; added strict `nmr_iso_ppm` comparison + unit tests and `NMR` route keyword to `crates/validation-runner`; appended 28 `pending_ref` HF GIAO NMR rows (`7` molecules × `4` basis sets, `0.05 ppm` tol) to `validation/matrix.toml`; renamed stale `"HF NMR (common gauge origin, not GIAO)"` registry/banner strings to `"HF GIAO NMR"` and wrapped `compute_nmr_shielding` in `Stage::PostScf`. Added `## Program Rules` to `docs/DEVELOPMENT.md`.
- **Platform policy**: macOS paused in CI and release workflows until `v1.0.0` (`docs/PLATFORMS.md`).

## Open

- Run GitHub Actions `Regenerate Validation References` workflow to generate the 28 `pyscf-properties` HF GIAO NMR reference JSONs, copy them into `validation/reference/`, run `validation-runner -- --slow`, and promote passing rows (`0.05 ppm` isotropic tolerance).
- Implement NMR Stage 2 (closed-shell DFT GIAO for GGA and hybrid functionals).
- Analytic PCM/SwiG electrostatic nuclear gradients (`docs/SOLVATION_AUDIT.md` section E2) and external `SMD` validation.
- Confirm Windows `dispersion-tests-windows` CI stability and remove `continue-on-error: true`.
- Implement Becke-weight grid-response derivatives in `dft-core` (`docs/DFT_GRID_RESPONSE.md`).
- Water `B3LYP/6-31G(d) Opt Freq` at 4 threads is `6.218 s` (above the `3.5 s` target; `xc_evaluation` and `gradient_xc` dominate).
- `wB97X-D` empirical dispersion pair term (currently XC-only; documented and flagged).
