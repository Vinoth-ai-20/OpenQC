# OpenQC Worklog

## Done (through `v0.2.42`)

- **Validation matrix (`94/95` passing, `v0.2.44`)**: All `68/68` core/basis/`f`-function/ECP rows, all `10/10` solvation rows (`5.77e-9`–`6.36e-5 Eh` vs PySCF `2.15.1`), all `12/12` `dispersion_ha` rows (`0.000e0`–`1.735e-18 Eh`), both `B3LYP-D3(BJ)` total energies (`9.95e-13`–`1.17e-12 Eh`), `benzene_b3lyp_d3bj_grad` (`4.737e-8 Eh/bohr`), and `h2o_b3lyp_d3bj_631gd_freq` (`4.92e-2 cm^-1`). Only `h2o_b3lyp_d3bj_grad` remains (`6.854e-7` vs `1.0e-7` tol).
- **Empirical dispersion (`s-dftd3`)**: Zero-dependency runtime loader (`crates/dispersion`, `LoadLibraryExW` + `LOAD_WITH_ALTERED_SEARCH_PATH` on Windows, no `dlclose` for `libgomp` safety), `openqc dispersion-info --functionals`, live Linux/Windows CI jobs, local Windows Miniforge setup, and `EmpiricalDispersion=GD3BJ(ATM)` nested-paren parser fix (`v0.2.42`).
- **Continuum solvation (`SCRF`)**: Audit (`docs/SOLVATION_AUDIT.md`), guards blocking unimplemented combinations and silent `SMD` Water fallback, `SMD (experimental)` log label, SwiG physics tests (`crates/solvation/tests/physics_checks.rs`), `openqc run --export-cavity`, `pyscf.solvent.PCM` exporter, and central-difference numerical gradient fallback (`OPENQC_SOLV_GRAD_STEP`, default `0.005` Bohr; `SMD` stays blocked).
- **NMR audit & GIAO design**: Audited `crates/scf-core/src/nmr.rs` and `crates/molecular-integrals/src/nmr.rs`; authored `docs/NMR_DESIGN.md` and `docs/ROADMAP_COVERAGE.md`.
- **DFT grid-response convention (`v0.2.42`)**: Aligned D3 gradient rows in `validation/generate_references.py` and `validation/matrix.toml` with PySCF's default `grid_response = False` and documented in `docs/DFT_GRID_RESPONSE.md`.
- **NMR Stage 1A (`v0.2.43`)**: Implemented one-electron GIAO derivative integrals (`S^B`, `T^B`, `V^B`, `dia_GIAO` up to `f` shells, Cartesian & spherical) in `crates/molecular-integrals/src/giao.rs` with antisymmetry (`1.1e-16`–`1.3e-15`), gauge-origin shift (`8.9e-16`), finite-field complex London-orbital checks (`4.8e-13`–`8.2e-12` for `s`–`f`), and `def2-TZVP` timings (`0.159 s` / `1.210 s` for benzene).
- **Platform policy**: macOS paused in CI and release workflows until `v1.0.0` (`docs/PLATFORMS.md`).

## Open

- Regenerate the 2 D3 gradient references (`h2o_b3lyp_d3bj_grad`, `benzene_b3lyp_d3bj_grad`) in GitHub Actions and promote them via `validation-runner --promote` to reach `95/95`.
- Implement NMR Stage 1B–1D (`docs/NMR_DESIGN.md`): two-electron `G^B[P]` skeleton, direct iterative CPHF solver, shielding assembly, and PySCF `pyscf-properties` validation.
- Analytic PCM/SwiG electrostatic nuclear gradients (`docs/SOLVATION_AUDIT.md` section E2) and external `SMD` validation.
- Confirm Windows `dispersion-tests-windows` CI stability and remove `continue-on-error: true`.
- Implement Becke-weight grid-response derivatives in `dft-core` (`docs/DFT_GRID_RESPONSE.md`).
- Water `B3LYP/6-31G(d) Opt Freq` at 4 threads is `6.218 s` (above the `3.5 s` target; `xc_evaluation` and `gradient_xc` dominate).
- `wB97X-D` empirical dispersion pair term (currently XC-only; documented and flagged).
