# OpenQC Release Notes

> **Numerical change notice:** `wB97X-D` and `TPSS` results from `v0.1.0` are superseded by the published-equation corrections introduced in `v0.1.1` and carried forward in the `0.2.x` series.

## Highlights

- **Performance:** Block-level cached J/K contraction (`contract_j` for pure functionals, single-pass `contract_jk_spin_pair` for `UHF`/`UKS`/`ROHF`), precomputed shell data and straight-line `s`/`p`/`d` fast paths for AO evaluation, tabulated Taylor Boys function, Morton-ordered compact XC batches, runtime AVX2+FMA dispatch (`OPENQC_NO_AVX2=1` disables it), and overlap-projected orbital reuse across geometries.
- **SCF Convergence:** Split defaults — energy-only single points converge at `|dE| < 1e-9 Eh` and `max|[F,D]| < 1e-5`; `Force`/`Opt`/`Freq`/`IRC`/`Scan`/`NMR`/post-SCF keep `RMS(dP) < 1e-8` and add `max|[F,D]| < 1e-6`.
- **Diagnostics & Visibility:** `--runtime-probe`, `OPENQC_XC_STATS=1`, explicit `ao_cache_used`/`eri_cache_used` logging and JSON fields, CPU calibration guard, and portable release binaries with `SHA256SUMS.txt`.

## Known Limitations

- **ECP/GenECP:** Validated for single-point energies and 1e/2e integrals on `I/LANL2DZ` and `HI/LANL2DZ` (`s` and `p` valence only). `d`/`f` valence functions, spherical `d` handling, other ECP families, and multiple heavy atoms are not validated. ECP gradients/`Opt`/`Freq`/`IRC` return `UnsupportedFeature`.
- **D3(BJ):** Unavailable (returns `UnsupportedFeature`).
- **DFT NMR:** Returns `UnsupportedFeature`; HF NMR uses a common gauge origin (not GIAO).
- **Experimental Methods (`EXPERIMENTAL_METHODS`):** `CCSD(T)`, `CASSCF`, `SMD`, `Anharmonic`, `Raman`, `IRC`, `QST2/QST3`, `ECP/GenECP`, `Excited states (CIS/TD-DFT)`, `HF NMR`, and `NBO-style`.
- **Memory-Limited Fallback Speeds:** When ERI or AO-on-grid caches exceed the runtime `%mem` / RAM budget, OpenQC falls back cleanly to direct J/K and per-batch AO recomputation.

## Checksums

Verify downloaded archives against `SHA256SUMS.txt` attached to the GitHub Release.
