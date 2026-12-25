# OpenQC Worklog

## Done (through `v0.2.31`)

- **Empirical Dispersion (`v0.2.25`–`v0.2.30`)**: Added zero-dependency `crates/dispersion` runtime loader for optional `s-dftd3` (`LGPL-3.0-or-later`, kept mapped to avoid `libgomp` `dlclose` SIGSEGV), `map_functional_for_sdftd3`, `OPENQC_FUNCTIONALS`, `openqc dispersion-info --functionals`, ATM benzene FD test, keyword/job-runner/GUI wiring, `results.json` dispersion fields, `wB97X-D` XC-only notice, Linux `dispersion-tests` CI job (passing live), and Windows `dispersion-tests-windows` CI job (`continue-on-error: true`).
- **Validation (`v0.2.24`, `v0.2.31`)**: All **`68 / 68`** validation rows pass (`0 failed, 0 error, 0 pending_ref`) including `pyscf_nao` checks, all 11 MolSSI BSE basis sets (`H–Kr`), and `f`-function energies/gradients. Committed the 17 regenerated `*_same_grid.json` / `*_coarse_grid.json` files (zero `.reference_value` changes `> 1e-10`; 3 `real_density_xc_check` fields on `o2_anion_ub3lyp_augccpvtz_same_grid.json` shifted by `2.9e-10`–`5.5e-10`).
- **Platform policy (`v0.2.15`)**: macOS paused in CI and release workflows until `v1.0.0` (`docs/PLATFORMS.md`).

## Open

- Add `dftd3-python` exporter to `validation/generate_references.py`, `pending_ref` D3 validation rows to `validation/matrix.toml`, and regenerate references in GitHub Actions (none of the copied files in this run were new D3 rows).
- Job-level D3 tests (SP/Force/Opt/Freq/ghost/headless GUI) gated on library presence.
- Confirm Windows `dispersion-tests-windows` CI job and remove `continue-on-error: true` once stable.
- Water `B3LYP/6-31G(d) Opt Freq` at 4 threads is `6.218 s` (down from `9.936 s`), above the `3.5 s` target because `xc_evaluation` (`3.44 s`) and `gradient_xc` (`1.28 s`) dominate remaining wall time.
- `wB97X-D` empirical dispersion pair term (currently XC-only; documented and flagged).
