# OpenQC v0.2.0 Release Notes

> **Numerical change notice:** `wB97X-D` and `TPSS` results from `v0.1.0` are **superseded** by the published-equation corrections introduced in `v0.1.1` (carried forward in `v0.2.0`).

## Highlights
- **Performance:** In-core ERI cache with exact direct fallback, tabulated Taylor Boys function, precomputed shell-pair data and Hermite specialization, Morton-ordered compact XC batches with radial screening, batched XC gradient evaluation, density-screened 2e gradients, and overlap-projected orbital reuse across geometries.
- **SCF Convergence:** Split defaults — energy-only single points (`RHF`/`UHF`/`ROHF`/`RKS`/`UKS`) converge at `|dE| < 1e-9 Eh` and `max|[F,D]| < 1e-5`; `Force`/`Opt`/`Freq`/`IRC`/`Scan`/`NMR`/post-SCF keep `RMS(dP) < 1e-8` and add `max|[F,D]| < 1e-6`.
- **Telemetry & Portability:** Subprocess-free OS telemetry with non-blocking finalize (`io_and_logging <= 4 ms`), safe runtime AVX2+FMA dispatch (`OPENQC_NO_AVX2=1` disables it), generic fallback, portable release binaries (no `-C target-cpu=native`), and `SHA256SUMS.txt`.
- **Benchmarks & Calibration:** CPU calibration guard, power/clock recording, invalid-run quarantine, glycine cluster generator, and interleaved PySCF comparison workflow (`benchmark-reference.yml`).

## Known Limitations
- **ECP/GenECP:** Validated for single-point energies and 1e/2e integrals on `I/LANL2DZ` and `HI/LANL2DZ` (`s` and `p` valence only). `d`/`f` valence functions, spherical `d` handling, other ECP families, and multiple heavy atoms are not validated. ECP gradients/`Opt`/`Freq`/`IRC` return `UnsupportedFeature`.
- **D3(BJ):** Unavailable in this release (returns `UnsupportedFeature`).
- **DFT NMR:** Returns `UnsupportedFeature`; HF NMR uses a common gauge origin (not GIAO).
- **Experimental Methods (`EXPERIMENTAL_METHODS`):** `CCSD(T)`, `CASSCF`, `SMD`, `Anharmonic`, `Raman`, `IRC`, `QST2/QST3`, `ECP/GenECP`, `Excited states (CIS/TD-DFT)`, `HF NMR`, and `NBO-style`.
- **Memory-Limited Fallback Speeds:** When ERI or AO-on-grid caches exceed the runtime `%mem` / RAM budget, OpenQC falls back to direct J/K and per-batch AO recomputation (`~2.2–3.3×` wall-time slowdown on 2-monomer glycine clusters, energies within `3.1e-12 Eh`).

## Checksums
Verify downloaded archives against `SHA256SUMS.txt` attached to the GitHub Release.
