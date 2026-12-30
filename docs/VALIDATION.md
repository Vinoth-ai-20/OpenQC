# OpenQC Validation

## Validation Matrix

All 183 rows are defined in `validation/matrix.toml` and compared against external reference JSONs in `validation/reference/*.json` by `crates/validation-runner` (`164/164` existing rows validated against PySCF `2.15.1` / `pyscf-properties 0.1.0` / `dftd3-python` `1.7.0`, including all `68/68` core/basis/`f`-function/ECP rows, all `10/10` solvation rows, all `16/16` D3 energy/total/freq/dispersion-gradient rows, all `6/6` density-fitting `RI-J`/`RI-JK`/`RI-MP2` rows, all `28/28` HF GIAO NMR rows, and all `34/34` closed-shell DFT GIAO NMR rows; `19` newly added M3 rows remain `pending_ref`: `12` runtime `libxc` + `7` `dftd4-python` D4 rows).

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

- `CCSD(T)`, `CASSCF`, `SMD`, `Anharmonic`, `Raman`, `IRC`, `QST2/QST3`, `ECP/GenECP`, `Excited states (CIS/TD-DFT)`, `NBO-style`, and `wB97X-D` (exchange-correlation part only; dispersion term NOT included).

## Empirical Dispersion Validation Scope

Because both OpenQC's optional runtime dispersion backend and `dftd3-python` call the same `s-dftd3` library, D3 validation comparisons verify OpenQC's FFI wiring (units, atom ordering, functional name mapping, damping scheme, ATM flag, energy/gradient additivity, and ghost-atom exclusion) rather than independently validating the D3 physics itself.

### Updating References Safely

Use `scripts/copy_references.ps1 -Zip <artifact.zip>` to copy only new `.json` reference files from CI artifacts. **Do not overwrite existing references with re-runs:** runner microarchitecture changes cause ULP-level noise up to `2e-8`. Non-JSON files (such as `desktop.ini` or `Thumbs.db`) are rejected by `scripts/check_docs.py`.

## Continuum Solvation Reference Setup and Tolerance Rule

- **Cavity matching:** `validation/generate_references.py` invokes `openqc run --export-cavity <out.json> <input.gjf>` so PySCF uses identical per-atom radii (in **Bohr**).
- **PySCF attributes (`pyscf.solvent.PCM`):** `method` (`"C-PCM"`, `"IEF-PCM"`, `"COSMO"`), `eps` (dielectric constant), `lebedev_order` (angular degree: `17→110`, `23→194`, `29→302`, `41→590` points), and `radii_table` (per-atomic-number array in Bohr, initialized from `pyscf.solvent.pcm.modified_Bondi` or `1.2 * pyscf.data.radii.VDW`).
- **Tolerance rule:** After running the Lebedev convergence study (`110, 194, 302, 590`) in both programs, each row's tolerance is set to `3x` the difference at the finest common level, capped at `3e-4 Eh`. Any row exceeding `3e-4 Eh` requires a written explanation and the label `validated within cavity discretization error`.
