# OpenQC Validation

## Validation Matrix

All 205 rows are defined in `validation/matrix.toml` and compared against external reference JSONs in `validation/reference/*.json` by `crates/validation-runner` (`200/205` validated against PySCF `2.15.1` / `pyscf-properties 0.1.0` / `dftd3-python` `1.7.0` / `dftd4-python` `4.3.1` / `geomeTRIC`, including `10/10` singlet `CIS`/`TDA`/`TDDFT`, `2/2` `CCSD(T)`, `2/2` `CASSCF`, `2/3` `Opt` vs `geomeTRIC`, and `1/1` RRHO `ZPE`; `5` rows are `known_mismatch` pending regeneration or triage: `c2h6_hf_sto3g_opt_geom`, `hcn_hnc_ts_hf_sto3g`, and the 3 Psi4 `wB97X-D` total-energy rows).

```bash
cargo test --release --locked -p validation-runner
cargo run --release --locked -p validation-runner -- --slow
```

## Sync Gates

The validation runner enforces three automated sync gates:

- **README table sync:** Matches `validation/matrix.toml` between `<!-- VALIDATION_TABLE_START -->` and `<!-- VALIDATION_TABLE_END -->`.
- **`EXPERIMENTAL_METHODS` registry:** Methods with any failing row and no passing row must remain in `EXPERIMENTAL_METHODS`. (`ECP/GenECP` stays because only `LANL2DZ` `s`/`p` single-point/1e rows are validated; `HF GIAO NMR` and `Density fitting (RI-J/RI-JK/RI-MP2)` were promoted out after passing `28/28` and `6/6` rows respectively.)
- **Supported-methods coverage & report integrity:** Every row in `validation/report.md` has equal column counts, and stale `known_mismatch` rows fail until promoted via `--promote --note "<text>"`.

## Regenerating References

Reference files are generated exclusively by `.github/workflows/regenerate-validation.yml` (`workflow_dispatch`, Ubuntu, PySCF + Psi4 from conda-forge) and never edited by hand. See [validation/README.md](../validation/README.md) for details on reference-side input verification (including the BSE-to-PySCF ECP layout unit tests).

## Current `EXPERIMENTAL_METHODS`

- `SMD`, `Anharmonic`, `Raman`, `IRC`, `QST2/QST3`, `ECP/GenECP`, `NBO-style`, and `wB97X-D` (exchange-correlation part only by default; dispersion term behind `OPENQC_WB97XD_DISP=1` until Psi4 total-energy rows pass).

## Empirical Dispersion Validation Scope

Because both OpenQC's optional runtime dispersion backend and `dftd3-python` call the same `s-dftd3` library, D3 validation comparisons verify OpenQC's FFI wiring (units, atom ordering, functional name mapping, damping scheme, ATM flag, energy/gradient additivity, and ghost-atom exclusion) rather than independently validating the D3 physics itself.

### `wB97X-D` D2-CHG Dispersion Cross-Check (`validated within reference rounding`)

OpenQC's `wB97X-D` D2-CHG term (`crates/dft-core/src/wb97xd_disp.rs`) uses Grimme (2006) Table 1 (`Z = 1..54`) and exact CODATA 2018 constants (`a0 = 0.529177210903 A`, `1 Eh = 2625499.6394798254 J/mol`, `C6` factor `17.345276977465 Eh bohr^6 / (J nm^6 mol^-1)`). All three independent pure-Python D2-CHG rows (`h2o`, `ch3`, `glycine`) match within **`1e-12 Eh`**.

Against Psi4 `1.11` (`psi4/src/psi4/libdisp/dispersion_defines.h`), Psi4 uses rounded `C6_D2_` (`17.3452526989`, `rel = -1.400e-6`) and older `RvdW_D2_` (`a0 = 0.529177249 A`, `rel = +7.17e-8`), shifting `E_disp` by:

$$\frac{E_{\text{CODATA}} - E_{\text{Psi4}}}{E_{\text{Psi4}}} \approx +1.400 \times 10^{-6} - 8.60 \times 10^{-7}\,(1 - \bar{f})$$

- `h2o`: predicted `+5.40e-7`, measured `+5.41e-7` (`-1.451e-11 Eh`)
- `ch3`: predicted `+5.90e-7`, measured `+5.94e-7` (`-1.536e-10 Eh`)
- `glycine`: predicted `+9.50e-7`, measured `+9.48e-7` (`-2.741e-9 Eh`)

Re-evaluating the exact same formula with Psi4's published `C6_D2_` and `RvdW_D2_` arrays reproduces Psi4's output to `7.0e-14` (`h2o`), `5.9e-13` (`ch3`), and `3.7e-13 Eh` (`glycine`). The `OPENQC_WB97XD_DISP` gate remains on until the three refreshed Psi4 `*_wb97xd_631gd_psi4_total.json` references are committed and pass.

### Updating References Safely

Use `scripts/copy_references.ps1 -Zip <artifact.zip>` to copy only new `.json` reference files from CI artifacts. **Do not overwrite existing references with re-runs:** runner microarchitecture changes cause ULP-level noise up to `2e-8`. Non-JSON files (such as `desktop.ini` or `Thumbs.db`) are rejected by `scripts/check_docs.py`.

## Continuum Solvation Reference Setup and Tolerance Rule

- **Cavity matching:** `validation/generate_references.py` invokes `openqc run --export-cavity <out.json> <input.gjf>` so PySCF uses identical per-atom radii (in **Bohr**).
- **PySCF attributes (`pyscf.solvent.PCM`):** `method` (`"C-PCM"`, `"IEF-PCM"`, `"COSMO"`), `eps` (dielectric constant), `lebedev_order` (angular degree: `17→110`, `23→194`, `29→302`, `41→590` points), and `radii_table` (per-atomic-number array in Bohr, initialized from `pyscf.solvent.pcm.modified_Bondi` or `1.2 * pyscf.data.radii.VDW`).
- **Tolerance rule:** After running the Lebedev convergence study (`110, 194, 302, 590`) in both programs, each row's tolerance is set to `3x` the difference at the finest common level, capped at `3e-4 Eh`. Any row exceeding `3e-4 Eh` requires a written explanation and the label `validated within cavity discretization error`.
