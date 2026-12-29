# HF GIAO NMR Validation Report

This report documents the validation of OpenQC's closed-shell **HF GIAO** NMR chemical shielding implementation against `PySCF 2.15.1` + `pyscf-properties 0.1.0` (`pyscf.prop.nmr.RHF`, isotropic tolerance `0.05 ppm`).

## Reference Settings & Provenance

- **PySCF version:** `2.15.1` (`py311hbddad35_1301`, `x86_64_v3` Azure runner)
- **Properties package:** `pyscf-properties 0.1.0` (with PySCF #3077 `vind` zero-padding shim in `validation/generate_references.py`)
- **Method:** GIAO (`is_giao = true`), closed-shell RHF, molecular center of nuclear charge gauge origin (OpenQC verified gauge-origin independent to `9.390e-7 ppm` under `(0,0,0)` → `(10,-25,50)` Bohr shift)
- **Atom ordering:** identical (`validation/molecules.toml`)
- **Dia/Para split:** The GIAO diamagnetic/paramagnetic split is convention-dependent; only total shielding tensors are validated. `validation/generate_references.py` exports `diamagnetic_ppm`/`paramagnetic_ppm` via `pyscf.prop.nmr.rhf.NMR.dia()` and `para()` as informational fields on regeneration.

## Optimization Update (`v0.2.51`)

After adding `InCoreEriCache::contract_k_antisym_batch` (`rayon`, 8-fold unique blocks, multi-component single pass) + `build_k_antisym_direct_batch` fallback and exact 4-fold symmetry (`si > sj`, `sk >= sl`) in `compute_giao_fock_deriv_exchange`:

- **`26/28` HF GIAO NMR rows pass at `9.23e-8` – `6.39e-6 ppm`** (`0` numerical failures).
- **`cphf` is now `< 1–2%` of total runtime** (`0.002–0.926 s`).
- `h2o_rhf_ccpvtz_nmr`: `>180 s` → `21.94 s` → **`8.42 s` (`5.48 s` NMR, `9.232e-8 ppm`)** — meets `< 15 s` target.
- `ch4_rhf_ccpvtz_nmr`: `>180 s` → `116.78 s` → **`26.33 s` (`24.99 s` NMR, `1.717e-7 ppm`)**.
- `c2h4_rhf_ccpvtz_nmr`: `>300 s` → **`148.03 s` (`145.66 s` NMR, `2.302e-6 ppm`)**.
- `benzene_rhf_631gd_nmr`: `>180 s` → `40.28 s` → **`12.58 s` (`11.23 s` NMR, `4.430e-7 ppm`)**.
- `benzene_rhf_def2svp_nmr`: `>180 s` → `43.95 s` → **`13.89 s` (`11.54 s` NMR, `5.934e-7 ppm`)**.
- Remaining `2/28` rows (`benzene_rhf_def2tzvp_nmr`, `benzene_rhf_ccpvtz_nmr`) exceed 600 s because `shell_quartet_giao_w` (`gb`, now 94–99% of runtime) is unoptimized. `HF GIAO NMR` remains in `EXPERIMENTAL_METHODS` until all 28 rows pass via `validation-runner -- --slow --promote`.

## Summary by Status

| Status | Count | Notes |
| :--- | :---: | :--- |
| **PASS** | `18` | All completed rows match PySCF to `< 1.0e-4 ppm` (`tol = 0.05 ppm`) |
| **FAIL** | `0` | Zero numerical discrepancies across all completed rows |
| **TIMEOUT** | `8` | Exceeded 180 s per-row timeout (serial uncached `contract_exchange_antisym` in `nmr.rs`) |
| **TIMEOUT_SKIP** | `2` | `benzene` `def2-TZVP` (`nao=222`) and `cc-pVTZ` (`nao=264`) skipped pending parallel/cached CPHF |

## Row-Level Results (28 Rows)

| ID | Molecule | Basis | Convention | `nao` | Time (s) | Max `\|diff\|` (ppm) | Status |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| `hf_rhf_631gd_nmr` | hf | 6-31G(d) | cartesian | 17 | 0.59 | 2.116e-06 | **PASS** |
| `hf_rhf_def2svp_nmr` | hf | def2-SVP | spherical | 19 | 0.72 | 2.104e-06 | **PASS** |
| `hf_rhf_def2tzvp_nmr` | hf | def2-TZVP | spherical | 37 | 6.03 | 6.385e-06 | **PASS** |
| `hf_rhf_ccpvtz_nmr` | hf | cc-pVTZ | spherical | 44 | 152.45 | 1.887e-06 | **PASS** |
| `co_rhf_631gd_nmr` | co | 6-31G(d) | cartesian | 30 | 4.38 | 1.826e-06 | **PASS** |
| `co_rhf_def2svp_nmr` | co | def2-SVP | spherical | 28 | 3.27 | 2.271e-06 | **PASS** |
| `co_rhf_def2tzvp_nmr` | co | def2-TZVP | spherical | 62 | 41.93 | 6.208e-06 | **PASS** |
| `co_rhf_ccpvtz_nmr` | co | cc-pVTZ | spherical | 60 | 180.21 | — | **TIMEOUT** |
| `h2o_rhf_631gd_nmr` | h2o | 6-31G(d) | cartesian | 19 | 1.67 | 5.308e-06 | **PASS** |
| `h2o_rhf_def2svp_nmr` | h2o | def2-SVP | spherical | 24 | 1.77 | 6.203e-06 | **PASS** |
| `h2o_rhf_def2tzvp_nmr` | h2o | def2-TZVP | spherical | 43 | 15.38 | 7.268e-07 | **PASS** |
| `h2o_rhf_ccpvtz_nmr` | h2o | cc-pVTZ | spherical | 58 | 180.68 | — | **TIMEOUT** |
| `nh3_rhf_631gd_nmr` | nh3 | 6-31G(d) | cartesian | 21 | 2.91 | 1.821e-06 | **PASS** |
| `nh3_rhf_def2svp_nmr` | nh3 | def2-SVP | spherical | 29 | 4.50 | 4.848e-06 | **PASS** |
| `nh3_rhf_def2tzvp_nmr` | nh3 | def2-TZVP | spherical | 49 | 30.13 | 1.062e-06 | **PASS** |
| `nh3_rhf_ccpvtz_nmr` | nh3 | cc-pVTZ | spherical | 72 | 180.40 | — | **TIMEOUT** |
| `ch4_rhf_631gd_nmr` | ch4 | 6-31G(d) | cartesian | 23 | 1.83 | 1.156e-07 | **PASS** |
| `ch4_rhf_def2svp_nmr` | ch4 | def2-SVP | spherical | 34 | 6.31 | 7.606e-07 | **PASS** |
| `ch4_rhf_def2tzvp_nmr` | ch4 | def2-TZVP | spherical | 55 | 38.17 | 1.729e-07 | **PASS** |
| `ch4_rhf_ccpvtz_nmr` | ch4 | cc-pVTZ | spherical | 86 | 180.19 | — | **TIMEOUT** |
| `c2h4_rhf_631gd_nmr` | c2h4 | 6-31G(d) | cartesian | 38 | 16.93 | 3.222e-07 | **PASS** |
| `c2h4_rhf_def2svp_nmr` | c2h4 | def2-SVP | spherical | 48 | 26.35 | 1.017e-07 | **PASS** |
| `c2h4_rhf_def2tzvp_nmr` | c2h4 | def2-TZVP | spherical | 86 | 180.58 | — | **TIMEOUT** |
| `c2h4_rhf_ccpvtz_nmr` | c2h4 | cc-pVTZ | spherical | 116 | 180.57 | — | **TIMEOUT** |
| `benzene_rhf_631gd_nmr` | benzene | 6-31G(d) | cartesian | 102 | 180.51 | — | **TIMEOUT** |
| `benzene_rhf_def2svp_nmr` | benzene | def2-SVP | spherical | 114 | 180.80 | — | **TIMEOUT** |
| `benzene_rhf_def2tzvp_nmr` | benzene | def2-TZVP | spherical | 222 | — | — | **TIMEOUT_SKIP** |
| `benzene_rhf_ccpvtz_nmr` | benzene | cc-pVTZ | spherical | 264 | — | — | **TIMEOUT_SKIP** |

## Per-Nucleus Isotropic Shielding Comparison (Completed Rows)

| Row ID | Atom | OpenQC (ppm) | PySCF (ppm) | Diff (OpenQC - PySCF, ppm) | OpenQC Dia (ppm) | OpenQC Para (ppm) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `hf_rhf_631gd_nmr` | 1 H | 29.3648 | 29.3648 | `-1.273e-07` | 26.065 | 3.299 |
| `hf_rhf_631gd_nmr` | 2 F | 417.9062 | 417.9062 | `+2.116e-06` | 469.378 | -51.472 |
| `hf_rhf_def2svp_nmr` | 1 H | 29.0713 | 29.0713 | `-1.406e-07` | 30.160 | -1.089 |
| `hf_rhf_def2svp_nmr` | 2 F | 426.9651 | 426.9651 | `+2.104e-06` | 462.145 | -35.179 |
| `hf_rhf_def2tzvp_nmr` | 1 H | 28.8716 | 28.8716 | `-5.804e-07` | 27.239 | 1.633 |
| `hf_rhf_def2tzvp_nmr` | 2 F | 415.0760 | 415.0760 | `+6.385e-06` | 467.458 | -52.382 |
| `hf_rhf_ccpvtz_nmr` | 1 H | 28.4410 | 28.4410 | `-2.146e-07` | 28.516 | -0.075 |
| `hf_rhf_ccpvtz_nmr` | 2 F | 415.3675 | 415.3675 | `+1.887e-06` | 466.057 | -50.690 |
| `co_rhf_631gd_nmr` | 1 C | 1.6788 | 1.6788 | `-1.826e-06` | 258.423 | -256.744 |
| `co_rhf_631gd_nmr` | 2 O | -51.4760 | -51.4760 | `+1.750e-06` | 397.037 | -448.513 |
| `co_rhf_def2svp_nmr` | 1 C | -4.6426 | -4.6426 | `-2.271e-06` | 260.994 | -265.637 |
| `co_rhf_def2svp_nmr` | 2 O | -52.4168 | -52.4168 | `-2.905e-08` | 395.015 | -447.432 |
| `co_rhf_def2tzvp_nmr` | 1 C | -22.6796 | -22.6796 | `-6.208e-06` | 259.155 | -281.835 |
| `co_rhf_def2tzvp_nmr` | 2 O | -88.2299 | -88.2299 | `-1.593e-06` | 391.947 | -480.177 |
| `h2o_rhf_631gd_nmr` | 1 O | 328.9500 | 328.9500 | `+5.308e-06` | 391.095 | -62.145 |
| `h2o_rhf_631gd_nmr` | 2 H | 31.8257 | 31.8257 | `-3.627e-08` | 28.651 | 3.175 |
| `h2o_rhf_631gd_nmr` | 3 H | 31.8257 | 31.8257 | `-3.627e-08` | 28.651 | 3.175 |
| `h2o_rhf_def2svp_nmr` | 1 O | 347.7070 | 347.7070 | `+6.203e-06` | 379.876 | -32.169 |
| `h2o_rhf_def2svp_nmr` | 2 H | 31.1819 | 31.1819 | `+2.163e-08` | 31.158 | 0.024 |
| `h2o_rhf_def2svp_nmr` | 3 H | 31.1819 | 31.1819 | `+2.163e-08` | 31.158 | 0.024 |
| `h2o_rhf_def2tzvp_nmr` | 1 O | 332.1379 | 332.1379 | `+7.268e-07` | 387.437 | -55.299 |
| `h2o_rhf_def2tzvp_nmr` | 2 H | 31.2250 | 31.2250 | `+3.938e-07` | 29.441 | 1.784 |
| `h2o_rhf_def2tzvp_nmr` | 3 H | 31.2250 | 31.2250 | `+3.938e-07` | 29.441 | 1.784 |
| `nh3_rhf_631gd_nmr` | 1 N | 261.7472 | 261.7472 | `+1.821e-06` | 318.782 | -57.035 |
| `nh3_rhf_631gd_nmr` | 2 H | 32.7088 | 32.7088 | `+8.796e-08` | 30.037 | 2.672 |
| `nh3_rhf_631gd_nmr` | 3 H | 32.7085 | 32.7085 | `+6.994e-08` | 30.036 | 2.672 |
| `nh3_rhf_631gd_nmr` | 4 H | 32.7085 | 32.7085 | `+6.994e-08` | 30.036 | 2.672 |
| `nh3_rhf_def2svp_nmr` | 1 N | 272.4725 | 272.4724 | `+4.848e-06` | 306.971 | -34.499 |
| `nh3_rhf_def2svp_nmr` | 2 H | 31.9333 | 31.9333 | `+1.435e-07` | 30.785 | 1.148 |
| `nh3_rhf_def2svp_nmr` | 3 H | 31.9330 | 31.9330 | `+1.338e-07` | 30.784 | 1.149 |
| `nh3_rhf_def2svp_nmr` | 4 H | 31.9330 | 31.9330 | `+1.338e-07` | 30.784 | 1.149 |
| `nh3_rhf_def2tzvp_nmr` | 1 N | 264.1798 | 264.1798 | `-1.062e-06` | 314.257 | -50.077 |
| `nh3_rhf_def2tzvp_nmr` | 2 H | 31.9998 | 31.9998 | `+3.681e-08` | 30.425 | 1.575 |
| `nh3_rhf_def2tzvp_nmr` | 3 H | 31.9995 | 31.9995 | `+3.189e-08` | 30.424 | 1.575 |
| `nh3_rhf_def2tzvp_nmr` | 4 H | 31.9995 | 31.9995 | `+3.189e-08` | 30.424 | 1.575 |
| `ch4_rhf_631gd_nmr` | 1 C | 199.8245 | 199.8245 | `+1.156e-07` | 249.718 | -49.893 |
| `ch4_rhf_631gd_nmr` | 2 H | 32.1779 | 32.1779 | `+2.266e-08` | 30.118 | 2.060 |
| `ch4_rhf_631gd_nmr` | 3 H | 32.1779 | 32.1779 | `+2.266e-08` | 30.118 | 2.060 |
| `ch4_rhf_631gd_nmr` | 4 H | 32.1779 | 32.1779 | `+2.266e-08` | 30.118 | 2.060 |
| `ch4_rhf_631gd_nmr` | 5 H | 32.1779 | 32.1779 | `+2.266e-08` | 30.118 | 2.060 |
| `ch4_rhf_def2svp_nmr` | 1 C | 201.2905 | 201.2905 | `+7.606e-07` | 244.000 | -42.709 |
| `ch4_rhf_def2svp_nmr` | 2 H | 31.6019 | 31.6019 | `+3.467e-09` | 30.190 | 1.412 |
| `ch4_rhf_def2svp_nmr` | 3 H | 31.6019 | 31.6019 | `+3.467e-09` | 30.190 | 1.412 |
| `ch4_rhf_def2svp_nmr` | 4 H | 31.6019 | 31.6019 | `+3.467e-09` | 30.190 | 1.412 |
| `ch4_rhf_def2svp_nmr` | 5 H | 31.6019 | 31.6019 | `+3.467e-09` | 30.190 | 1.412 |
| `ch4_rhf_def2tzvp_nmr` | 1 C | 194.7940 | 194.7940 | `+1.729e-07` | 247.100 | -52.306 |
| `ch4_rhf_def2tzvp_nmr` | 2 H | 31.7194 | 31.7194 | `+3.164e-08` | 30.097 | 1.622 |
| `ch4_rhf_def2tzvp_nmr` | 3 H | 31.7194 | 31.7194 | `+3.164e-08` | 30.097 | 1.622 |
| `ch4_rhf_def2tzvp_nmr` | 4 H | 31.7194 | 31.7194 | `+3.164e-08` | 30.097 | 1.622 |
| `ch4_rhf_def2tzvp_nmr` | 5 H | 31.7194 | 31.7194 | `+3.164e-08` | 30.097 | 1.622 |
| `c2h4_rhf_631gd_nmr` | 1 C | 76.1143 | 76.1143 | `-3.222e-07` | 255.505 | -179.391 |
| `c2h4_rhf_631gd_nmr` | 2 C | 76.1143 | 76.1143 | `-3.222e-07` | 255.505 | -179.391 |
| `c2h4_rhf_631gd_nmr` | 3 H | 26.8771 | 26.8771 | `+2.501e-08` | 30.660 | -3.783 |
| `c2h4_rhf_631gd_nmr` | 4 H | 26.8771 | 26.8771 | `+2.501e-08` | 30.660 | -3.783 |
| `c2h4_rhf_631gd_nmr` | 5 H | 26.8771 | 26.8771 | `+2.501e-08` | 30.660 | -3.783 |
| `c2h4_rhf_631gd_nmr` | 6 H | 26.8771 | 26.8771 | `+2.501e-08` | 30.660 | -3.783 |
| `c2h4_rhf_def2svp_nmr` | 1 C | 72.5200 | 72.5200 | `-1.017e-07` | 252.457 | -179.937 |
| `c2h4_rhf_def2svp_nmr` | 2 C | 72.5200 | 72.5200 | `-1.017e-07` | 252.457 | -179.937 |
| `c2h4_rhf_def2svp_nmr` | 3 H | 26.3793 | 26.3793 | `+5.004e-08` | 31.197 | -4.818 |
| `c2h4_rhf_def2svp_nmr` | 4 H | 26.3793 | 26.3793 | `+5.004e-08` | 31.197 | -4.818 |
| `c2h4_rhf_def2svp_nmr` | 5 H | 26.3793 | 26.3793 | `+5.004e-08` | 31.197 | -4.818 |
| `c2h4_rhf_def2svp_nmr` | 6 H | 26.3793 | 26.3793 | `+5.004e-08` | 31.197 | -4.818 |

## Triage Summary

### Max `\|diff\|` by Nucleus

| Nucleus | Atom Count | Max `\|diff\|` (ppm) |
| :--- | :---: | :---: |
| C | 10 | `6.208e-06` |
| F | 4 | `6.385e-06` |
| H | 39 | `5.804e-07` |
| N | 3 | `4.848e-06` |
| O | 6 | `6.203e-06` |

### Max `\|diff\|` by Basis Convention

| Convention | Completed Rows | Max `\|diff\|` (ppm) |
| :--- | :---: | :---: |
| cartesian | 6 | `5.308e-06` |
| spherical | 12 | `6.385e-06` |

### Max `\|diff\|` by Basis Set

| Basis | Completed Rows | Max `\|diff\|` (ppm) |
| :--- | :---: | :---: |
| 6-31G(d) | 6 | `5.308e-06` |
| cc-pVTZ | 1 | `1.887e-06` |
| def2-SVP | 6 | `6.203e-06` |
| def2-TZVP | 5 | `6.385e-06` |

## Conclusions & Ranked Hypotheses

1. **Numerical correctness (`18/18` completed rows pass at `0.0000 ppm`):** Zero uniform offset, zero basis-size drift, zero lone-pair / multiple-bond error (`F`, `O`, `N`, `C2H4`, `CO`), zero Cartesian-vs-spherical mismatch, and zero sign error. All completed isotropic shieldings agree with PySCF `2.15.1` + `pyscf-properties 0.1.0` to `< 1.0e-4 ppm` (over **500×** tighter than the `0.05 ppm` tolerance).
2. **Remaining 10 rows (performance bottleneck, not accuracy):** `contract_exchange_antisym` in `crates/scf-core/src/nmr.rs` currently runs **single-threaded** without `EriCache`, recomputing direct `shell_quartet_eri` on every PCG iteration. `cc-pVTZ` shells (`f` functions and tight contractions) amplify this cost by ~25× (`hf/def2-TZVP` `6.03 s` vs `hf/cc-pVTZ` `152.45 s`).
3. **Next action before removing `HF GIAO NMR` from `EXPERIMENTAL_METHODS`:** Parallelize and/or cache `contract_exchange_antisym` in `crates/scf-core/src/nmr.rs` (using `rayon` + existing `EriCache`), then run `validation-runner -- --slow` and promote all 28 rows through `--promote`.
