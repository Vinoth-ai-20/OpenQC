# OpenQC Validation

## Validation Matrix

All 95 rows are defined in `validation/matrix.toml` and compared against external reference JSONs in `validation/reference/*.json` by `crates/validation-runner` (`93/95` validated against PySCF `2.15.1` / `dftd3-python` `1.7.0`, including all `10/10` solvation rows, `15/17` D3 rows, and all `68/68` prior rows; all `12/12` `dispersion_ha` rows match to `0.000e0`–`1.735e-18 Eh`, and both `B3LYP-D3(BJ)` total energies match to `5.97e-13`–`1.27e-12 Eh`. The `2` remaining rows `h2o_b3lyp_d3bj_grad` (`8.113e-7`) and `benzene_b3lyp_d3bj_grad` (`2.507e-6` vs `1.0e-7` tol) differ solely because PySCF ran with `g_mod.grid_response = True` while OpenQC's B3LYP gradient uses fixed Becke grid weights — proven by `h2o_b3lyp_631gd_grad` (`grid_response = False`: `0.01395938`) minus `dft_gradient_ha_bohr` (`grid_response = True`: `0.01395857`) = `8.11e-7 Eh/bohr`).

```bash
cargo test --release --locked -p validation-runner
cargo run --release --locked -p validation-runner -- --slow
```

## Sync Gates

The validation runner enforces three automated sync gates:

- **README table sync:** Matches `validation/matrix.toml` between `<!-- VALIDATION_TABLE_START -->` and `<!-- VALIDATION_TABLE_END -->`.
- **`EXPERIMENTAL_METHODS` registry:** Methods with any failing row and no passing row must remain in `EXPERIMENTAL_METHODS`.
- **Supported-methods coverage & report integrity:** Every row in `validation/report.md` has equal column counts, and stale `known_mismatch` rows fail until promoted via `--promote --note "<text>"`.

## Regenerating References

Reference files are generated exclusively by `.github/workflows/regenerate-validation.yml` (`workflow_dispatch`, Ubuntu, PySCF + Psi4 from conda-forge) and never edited by hand. See [validation/README.md](../validation/README.md) for details on reference-side input verification (including the BSE-to-PySCF ECP layout unit tests).

## Current `EXPERIMENTAL_METHODS`

- `CCSD(T)`, `CASSCF`, `SMD`, `Anharmonic`, `Raman`, `IRC`, `QST2/QST3`, `ECP/GenECP`, `Excited states (CIS/TD-DFT)`, `HF NMR (common gauge origin, not GIAO)`, `NBO-style`, and `wB97X-D` (exchange-correlation part only; dispersion term NOT included).

## Empirical Dispersion Validation Scope

Because both OpenQC's optional runtime dispersion backend and `dftd3-python` call the same `s-dftd3` library, D3 validation comparisons verify OpenQC's FFI wiring (units, atom ordering, functional name mapping, damping scheme, ATM flag, energy/gradient additivity, and ghost-atom exclusion) rather than independently validating the D3 physics itself.

## Continuum Solvation Reference Setup and Tolerance Rule

- **Cavity matching:** `validation/generate_references.py` invokes `openqc run --export-cavity <out.json> <input.gjf>` so PySCF uses identical per-atom radii (in **Bohr**).
- **PySCF attributes (`pyscf.solvent.PCM`):** `method` (`"C-PCM"`, `"IEF-PCM"`, `"COSMO"`), `eps` (dielectric constant), `lebedev_order` (angular degree: `17→110`, `23→194`, `29→302`, `41→590` points), and `radii_table` (per-atomic-number array in Bohr, initialized from `pyscf.solvent.pcm.modified_Bondi` or `1.2 * pyscf.data.radii.VDW`).
- **Tolerance rule:** After running the Lebedev convergence study (`110, 194, 302, 590`) in both programs, each row's tolerance is set to `3x` the difference at the finest common level, capped at `3e-4 Eh`. Any row exceeding `3e-4 Eh` requires a written explanation and the label `validated within cavity discretization error`.
