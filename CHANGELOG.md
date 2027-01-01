# Changelog

## 0.2.0 - performance, SCF convergence & benchmark calibration release

- **ERI Cache, Kernels & Gradients:** Added runtime-budgeted in-core ERI cache with exact direct fallback, 6th-order tabulated Taylor Boys function, precomputed `ShellPairTable` with `(ss|ss)`/`(ps|ss)`/`(AB|ss)` fast paths, stack-specialized Hermite recurrence ($l_{\max} \le 3$), density-weighted Schwarz screening + `GradShellPairTable` for 2e gradients, and batched `matmul_slice_seq` + stack AO buffers for XC gradients.
- **XC Batching & Orbital Reuse:** Added 3D Morton-ordered compact XC batches (`XC_BATCH_SIZE = 384`) with radial AO screening and budgeted AO-on-grid cache, plus overlap-projected occupied-orbital reuse across `Opt`, `Freq`, `Scan`, and `IRC` geometries.
- **Split SCF Convergence Defaults:** Energy-only single points (`RHF`, `UHF`, `ROHF`, `RKS`, `UKS`) default to `|dE| < 1e-9 Eh` and `max|[F,D]| < 1e-5` (saving 1–2 cycles across tested molecules); `Force`, `Opt`, `Freq`, `IRC`, `Scan`, `NMR`, and all post-SCF methods keep `RMS(dP) < 1e-8` and add `max|[F,D]| < 1e-6`. Active criteria and achieved values are printed in `.log` headers and summaries.
- **Telemetry & Runtime SIMD Dispatch:** Removed all telemetry subprocess spawns (`powershell`, `typeperf`, `nvidia-smi`, `sysctl`) in favor of direct OS APIs and non-blocking `finalize_telemetry_now` (eliminating `0.5–1.0 s` I/O stalls). Added safe `#[target_feature(enable = "avx2,fma")]` runtime dispatch with generic fallback and `OPENQC_NO_AVX2=1` override. CUDA is opt-in (auto defaults to CPU reference; DFT XC runs on CPU).
- **Benchmark & Calibration Infrastructure:** Added `benchmarks/` harness (`bench.toml`, `run_benchmarks.py` with CPU calibration kernel, power/clock recording, dirty-tree guard), `generate_report.py` (refusing comparisons on deviated calibrations), glycine cluster generator, and interleaved CI PySCF comparison workflow (`benchmark-reference.yml`).

## 0.1.1 - validation parity & safety release

> **Numerical change notice:** The TPSS and wB97X-D corrections in this release change DFT energies relative to `0.1.0` to match the published functional definitions and LibXC references.

- **TPSS:** Set $\mu = 0.21951$ as published in Tao, Perdew, Staroverov & Scuseria (PRL 91, 146401, 2003) instead of unrounded $\beta\pi^2/3$, eliminating the `~3.8e-6 Eh` discrepancy vs LibXC (`4.05e-11 Eh` on `H2O/6-31G(d)`).
- **wB97X-D:** Fixed $c_{x,4} = 11.6386$, the small-$a$ short-range attenuation expansion, and switched correlation to Perdew & Wang (PRB 45, 13244, 1992, Table X) `PW92` parameters (`0.031091`, `0.015545`, `0.016887`), bringing `H2O/6-31G(d)` to `4.69e-13 Eh` vs LibXC and promoting `wB97X-D` out of `EXPERIMENTAL_METHODS`.
- **Validation Framework:** Added the `validation/` matrix, `validation-runner` (`--slow`, `--update-readme`, `--promote --note`), `README.md` sync gates, and `bse_to_pyscf` unit tests covering 41 reference-checked rows against PySCF and Psi4.
- **Split SCF Convergence Defaults:** Energy-only single points (`RHF`, `UHF`, `ROHF`, `RKS`, `UKS`) now default to `|dE| < 1e-9 Eh` and `max|[F,D]| < 1e-5` (saving 1–2 cycles across all 7 tested molecules with energies within `1.6e-11 Eh`, Mulliken within `9.1e-7`, and dipoles within `2.4e-6 a.u.` of `SCF=VeryTight`). `Force`, `Opt`, `Freq`, `IRC`, `Scan`, `NMR`, and all post-SCF methods keep `RMS(dP) < 1e-8` and add `max|[F,D]| < 1e-6`. Active criteria and achieved values are printed in `.log` headers and summaries.
- **ECP/GenECP Finding & Safety Guard:** Confirmed OpenQC's one- and two-center ECP integrals on `I/LANL2DZ` and `HI/LANL2DZ` (`s`/`p` valence) agree with closed-form analytics (`1.6e-13 Eh`) and fixed PySCF reference generation (`1.83e-13 Eh` on `HI/LANL2DZ` RHF). Because ECP derivative terms are not wired into `gradients`, `Opt`, `Freq`, or `IRC`, those jobs now return `UnsupportedFeature` when ECPs are present; `ECP/GenECP` remains in `EXPERIMENTAL_METHODS`.

## 0.1.0 - initial public release

- Initial public pre-release of OpenQC (`openqc` CLI/RPC engine and `openqc-gui` desktop workbench).
- Pure-Rust electronic structure engine: RHF, UHF, ROHF, Kohn-Sham DFT (SVWN5, PBE, BLYP, B3LYP, B3LYP5, PBE0, TPSS, M06-2X, wB97X-D), MP2, UMP2, CCSD, CIS, TD-DFT, C-PCM / IEF-PCM / COSMO, analytical gradients, trust-radius BFGS / ML-Kriging optimization, harmonic frequencies, and optional CUDA FP64 DGEMM acceleration.
- Streaming `.log` writer, atomic `.fchk` / `.ochk` checkpoints, non-blocking JSON-RPC 2.0 daemon, OS signal cancellation, hardware execution telemetry, and experimental-method containment banners.

## [0.3.10] - 2027-01-02

### Changed

- Share TEST_SERIAL across estimator and qcschema unit tests to fix stage-timer race

## [0.3.9] - 2027-01-01

### Changed

- Serialize timer-touching job-runner tests with TEST_SERIAL to fix 1T busy_secs race

## [0.3.8] - 2027-01-01

### Changed

- Fix clippy collapsible_if and type_complexity lints in job-runner

## [0.3.7] - 2027-01-01

### Changed

- Add TMS chemical shift referencing (NMR=(GIAO, Reference=TMS)), cached per method/basis, and update PROGRAM/WORKLOG (C1)

## [0.3.6] - 2027-01-01

### Changed

- Enable experimental SCRF + GIAO NMR using solvated SCF orbitals/Fock with eps=1 and monotone epsilon tests (C2)

## [0.3.5] - 2027-01-01

### Changed

- Update INTEGRATION_OPENQB.md and add real schema 1, schema 2, and QCSchema fixtures under examples/ (B7)

## [0.3.4] - 2027-01-01

### Changed

- Add crates/openqc-capi cdylib and zero-dependency python/openqc ctypes wrapper with tests (B6)

## [0.3.3] - 2027-01-01

### Changed

- Add Molden (.molden) writer, --molden/--cube flags on openqc run, and 2 pending_ref Molden rows (B5)

## [0.3.2] - 2027-01-01

### Breaking

- Default results.json to schema 2 with embedded QCSchema AtomicResult (schema 1 via --results-schema 1 / OPENQC_RESULTS_SCHEMA=1) and add openqc run --qcschema in.json out.json (B3/B4)

## [0.3.1] - 2027-01-01

### Changed

- Consolidate CLI subcommands with deprecated aliases and stderr warnings (B2)

## [0.3.0] - 2027-01-01

### Breaking

- Start 0.3.x M6 interfaces series: results schema 2 default with schema 1 opt-in (--results-schema 1 / OPENQC_RESULTS_SCHEMA=1) and consolidated CLI aliases (migration notes in docs/RESULTS_SCHEMA.md and docs/USER_GUIDE.md)

## [0.2.90] - 2027-01-01

### Changed

- Add independent Python D2-CHG wB97X-D dispersion rows (3/3 validated at 1e-12 Eh) and Psi4 rounding proof

## [0.2.89] - 2027-01-01

### Changed

- Quote pycache path in CHANGELOG.md to satisfy markdownlint MD050

## [0.2.88] - 2027-01-01

### Changed

- Remove accidentally tracked `validation/__pycache__/generate_references.cpython-315.pyc`

## [0.2.87] - 2027-01-01

### Changed

- Evaluate wb97xd_dispersion_ha validation rows directly without requiring global OPENQC_WB97XD_DISP=1

## [0.2.86] - 2027-01-01

### Changed

- Fix clippy lints in molecular-integrals/two_electron.rs

## [0.2.85] - 2027-01-01

### Changed

- Add SemiDirectEriCache (cost/byte selection, zero double-buffering), LARGE_MOLECULE_GUIDE.md, and update WORKLOG (C3/D2)

## [0.2.84] - 2027-01-01

### Changed

- Use exact Cauchy-Schwarz primitive-pair screening sorted descending with early exit (C2.3)

## [0.2.83] - 2027-01-01

### Changed

- Add specialized unrolled (ps|ps) and (AB|ps)/(AB|sp) analytical ERI kernels (C2.2)

## [0.2.82] - 2026-12-31

### Changed

- Sort direct J/K sig_pairs with early exit, dynamic work queue, flat density, and stack-block digestion (C2.1)

## [0.2.81] - 2026-12-31

### Changed

- Calibrate pre-SCF estimator against measured 4-mer, 8-mer, 12-mer, and DNA cycle-1 timings (within 16% on 8-mer/12-mer)

## [0.2.80] - 2026-12-31

### Changed

- Fix InCoreEriCache::try_build OOM on large molecules, skip Opt/Force gradients on OPENQC_STOP_AFTER_CYCLES, and add docs/COSX_DESIGN.md

## [0.2.79] - 2026-12-31

### Changed

- B1/C1: Add OPENQC_STOP_AFTER_CYCLES clean stop and OPENQC_PROFILE_DIRECT_JK per-class profiler

## [0.2.78] - 2026-12-31

### Changed

- Part A: Promote h2o/ch3 wB97X-D Psi4 disp rows (1.45e-11/1.54e-10 Eh) and triage glycine (2.74e-9 Eh Psi4 rounded factor)

## [0.2.77] - 2026-12-31

### Changed

- B7: Record DNA-AGTC_2.gjf estimate and align --no-cal default_calibration ERI probe scale

## [0.2.76] - 2026-12-31

### Changed

- B2/B5: Tune estimator cycles/XC within 30% across all measured systems and add --diag to openqc benchmark

## [0.2.75] - 2026-12-31

### Changed

- B5-B7: Add Large molecules user guide, update WORKLOG/PROGRAM, finalize Becke 18 Bohr cutoff and estimator calibration

## [0.2.74] - 2026-12-31

### Changed

- Calibrate estimator model within 30% on water/benzene/glycine/4-mer and tighten Becke neighbor cutoff to 18 Bohr

## [0.2.73] - 2026-12-31

### Changed

- B4: Add neighbor-limited Becke weights, SSF auto-partitioning (>60 atoms), SuperFine grid, AO spatial index, and direct-incremental parity test

## [0.2.72] - 2026-12-31

### Changed

- B3: Add density-weighted Schwarz (separate J/K bounds), streaming pair-row direct SCF, and incremental Fock builds

## [0.2.71] - 2026-12-31

### Changed

- B2: Add hardware-calibrated openqc estimate CLI, job-header warnings, and OPENQC_MAX_EST_HOURS gate

## [0.2.70] - 2026-12-31

### Changed

- B1: Add throttled stage heartbeats, Cycle 1 progress, and event.progress ETA forwarding

## [0.2.69] - 2026-12-31

### Changed

- Prepare Part A exporters (Psi4 wB97X-D 3-grid + disp-only rows, TS-geom Hessian, geomeTRIC GAU_TIGHT) and add milestone L

## [0.2.68] - 2026-12-31

### Changed

- Validate 17/19 M4 rows (CIS/TDA/TD 10/10, CCSD(T) 2/2, CASSCF 2/2, Opt 2/3, Thermo 1/1); triage remaining 5 M4/Psi4 rows

## [0.2.67] - 2026-12-31

### Changed

- Fix PySCF thermo.thermo keyword argument name (temperature=298.15)

## [0.2.66] - 2026-12-30

### Changed

- Skip generic XC setup for custom M4 exporters, add CCSD(T) reference support, parse CASSCF active space from method, handle complex freq in Thermo exporter

## [0.2.65] - 2026-12-30

### Changed

- Validate 19/19 M3 rows (12 libxc, 7 D4), add wB97X-D dispersion module, M5 symmetry, keyword audit, and 22 M4/Psi4 pending_ref rows

## [0.2.64] - 2026-12-30

### Changed

- Use atm=use_atm in dftd4 DampingParam instead of invalid s9=0.0 kwarg

## [0.2.63] - 2026-12-30

### Changed

- Fix standalone Scan job keyword colliding with libxc SCAN functional alias

## [0.2.62] - 2026-12-30

### Changed

- Validate 6/6 DF rows and 4/4 slow benzene NMR rows (HF 28/28, DFT 34/34); add runtime libxc and dftd4 backends and DF gradient design

## [0.2.61] - 2026-12-30

### Fixed

- Fix PySCF-DF MP2 call (mp.MP2.density_fit), load bundled BSE aux JSONs, add --only-missing flag

## [0.2.60] - 2026-12-30

### Added

- Implement M2 Density Fitting (RI-J, RI-JK, RI-MP2), explicit keywords, guards, 6 pending_ref rows, and PySCF-DF exporter

## [0.2.59] - 2026-12-30

### Added

- Bundle 4 complete H-Kr BSE auxiliary basis sets with provenance, NOTICE citations, basis-info and capabilities support

## [0.2.58] - 2026-12-30

### Changed

- Promote 60 passing D3 disp-grad and HF/DFT GIAO NMR rows (154/158 validated), add --only filter, update NMR/validation docs

## [0.2.57] - 2026-12-29

### Fixed

- Work around pyscf/properties#7 blksize alignment assertion in DFT GIAO NMR reference generator

## [0.2.56] - 2026-12-29

### Fixed

- Fix pyscf.prop.nmr.rhf.NMR.para() call in generate_references.py using keyword args and tuple-safe handling

## [0.2.55] - 2026-12-29

### Added

- P3: enrich openqc --capabilities JSON (schema versions, functionals, basis element ranges, feature statuses/guard reasons, optional libraries), docs/CAPABILITIES.md, and sync test

## [0.2.54] - 2026-12-29

### Added

- P2: patch rks cphf #3077, export NMR eigenvalues_ppm and pyscf_grid, enforce 0.1 ppm eigenvalue tolerance in runner

## [0.2.53] - 2026-12-29

### Changed

- P1: replace h2o_b3lyp_d3bj_grad with dispersion-contribution gradient rows (1e-9 vs dftd3-python) and document PySCF grid_response=False residual

## [0.2.52] - 2026-12-29

### Added

- Add docs/PROGRAM.md, update Program Rules and out-of-scope estimates, and add --minor/--section Breaking to bump_version.py

## [0.2.51] - 2026-12-29

### Changed

- Accelerate HF GIAO NMR with EriCache antisymmetric K and 4-fold G^B[P] (26/28 rows pass <= 6.4e-6 ppm), add copy_references.ps1, dia/para export, 34 DFT GIAO rows, and openqc --capabilities

## [0.2.50] - 2026-12-29

### Added

- Commit 28 PySCF HF GIAO NMR reference JSONs; 18/18 completed rows match to <= 6.385e-6 ppm (docs/NMR_VALIDATION.md)

## [0.2.49] - 2026-12-29

### Fixed

- Work around PySCF #3077 reshape(3,nmo,nocc) bug in pyscf-properties 0.1.0 NMR reference generator

## [0.2.48] - 2026-12-28

### Added

- Implement NMR Stage 2 closed-shell RKS DFT GIAO (SVWN5, PBE, BLYP, B3LYP, PBE0) with gauge-origin, symmetry, Lamb, and guard tests

## [0.2.47] - 2026-12-28

### Added

- Add 28 pending_ref HF GIAO NMR validation rows, PySCF nmr_iso_ppm exporter, runner checks/tests, Program rules, and HF GIAO banner/timer cleanup

## [0.2.46] - 2026-12-28

### Changed

- Commit refreshed validation references (104 JSONs, AWS runner, pyscf-properties 0.1.0); 94/95 rows pass

## [0.2.45] - 2026-12-28

### Added

- Triage h2o_b3lyp_d3bj_grad (OpenQC exact; PySCF unpruned grid_response=False residual +7.17e-7), implement NMR Stage 1B (G^B[P]), Stage 1C (direct PCG CPHF), and Stage 1D (HF GIAO shieldings)

## [0.2.44] - 2026-12-26

### Changed

- Commit regenerated PySCF/dftd3-python reference JSONs and promote benzene_b3lyp_d3bj_grad (4.737e-8 Eh/bohr; 94/95 pass, only h2o_b3lyp_d3bj_grad at 6.854e-7)

## [0.2.43] - 2026-12-26

### Added

- Implement NMR Stage 1A one-electron GIAO integrals (S^B, T^B, V^B, dia_GIAO up to f shells) in crates/molecular-integrals/src/giao.rs with finite-field and invariant tests

## [0.2.42] - 2026-12-26

### Fixed

- Align D3 gradient grid_response=False with OpenQC, add docs/DFT_GRID_RESPONSE.md, fix EmpiricalDispersion=GD3BJ(ATM) nested-paren parsing, and rewrite docs/WORKLOG.md

## [0.2.41] - 2026-12-26

### Changed

- Commit regenerated D3 reference JSONs and promote 4 passing rows (93/95 pass; 2 D3 gradient rows differ solely by PySCF grid_response=True)

## [0.2.40] - 2026-12-26

### Fixed

- Skip optional D3 rows cleanly in validation-runner when s-dftd3 is absent, and fix ZeroDampingParam and D3 total/gradient addition in validation/generate_references.py

## [0.2.39] - 2026-12-26

### Changed

- Commit regenerated PySCF/dftd3-python reference JSONs (27 new, 77 refreshed), promote 21 passing D3/solvation rows (89/95 pass, 6 D3 reference-generator bugs triaged), and fix validation-runner GD3BJ-ATM keyword

## [0.2.38] - 2026-12-26

### Fixed

- Fix PySCF PCM radii_table (modified_Bondi/VDW in Bohr) and lebedev_order angular degree mapping in validation/generate_references.py

## [0.2.37] - 2026-12-26

### Fixed

- Include RuntimeResourceBudget lookup in SetupAndBasis timer scope and peak process RAM query in IoAndLogging scope to fix stage_timings_block_and_sum_within_five_percent on Windows CI

## [0.2.36] - 2026-12-26

### Added

- Add D3 validation rows and live job-level tests, --export-cavity and PySCF PCM exporter with pending_ref rows, and numerical central-difference solvation gradient fallback (OPENQC_SOLV_GRAD_STEP)

## [0.2.35] - 2026-12-25

### Added

- Audit common-gauge RHF NMR implementation, write docs/NMR_DESIGN.md for HF GIAO, and add staged plan to docs/ROADMAP_COVERAGE.md

## [0.2.34] - 2026-12-25

### Fixed

- Audit continuum solvation (docs/SOLVATION_AUDIT.md), add SCRF/SMD guards (block unimplemented gradients, post-SCF/excited-state/NMR SCRF, silent Water fallback, and ignored SCRF options), label SMD logs as experimental, and add SwiG PCM physics tests

## [0.2.33] - 2026-12-25

### Fixed

- Fix case-insensitive -D3BJ suffix detection in input-parser

## [0.2.32] - 2026-12-25

### Fixed

- Use LoadLibraryExW with LOAD_WITH_ALTERED_SEARCH_PATH for absolute DLL paths on Windows

## [0.2.31] - 2026-12-25

### Changed

- Commit regenerated same-grid reference JSONs; verified 68/68 validation rows pass

## [0.2.30] - 2026-12-25

### Added

- Add D3 functional name map, dispersion-info --functionals, ATM test, Windows CI job, and docs

## [0.2.28] - 2026-12-24

### Fixed

- Update phase7_interop test to expect EmpiricalDispersion=GD3BJ to parse

## [0.2.27] - 2026-12-24

### Fixed

- Keep s-dftd3 shared library mapped for process lifetime to avoid libgomp dlclose SIGSEGV

## [0.2.26] - 2026-12-24

### Fixed

- Pass non-null sigma buffer to dftd3_get_dispersion and add diagnostic prints in live test

## [0.2.25] - 2026-12-24

### Added

- Add optional runtime s-dftd3 dispersion crate, CLI dispersion-info, GUI support, and wB97X-D XC-only notice

## [0.2.24] - 2026-12-24

### Changed

- Promote all 68 validation rows (incl. 27 new basis/f-function rows) against PySCF 2.15.1

## [0.2.23] - 2026-12-24

### Fixed

- Expand ELEMENT_Z_MAP in validation/bse_to_pyscf.py to H-Xe (54 elements)

## [0.2.22] - 2026-12-24

### Fixed

- Add all 25 embedded BSE basis sets to BSE_BASIS_FILE in generate_references.py

## [0.2.21] - 2026-12-24

### Fixed

- Remove literal HTML tag from v0.2.20 CHANGELOG entry to satisfy markdownlint MD033

## [0.2.20] - 2026-12-24

### Fixed

- Remove inline code HTML tags from docs/PLATFORMS.md summary to satisfy markdownlint MD033

## [0.2.19] - 2026-12-24

### Added

- X2: Add --quick mode with spread-aware comparison to run_benchmarks.py

## [0.2.18] - 2026-12-24

### Changed

- Revert X1a: keep DFT grid ramp on reused-orbital geometries (measured 6.218s vs 7.181s)

## [0.2.17] - 2026-12-24

### Changed

- Skip DFT grid ramp on geometries starting from reused orbitals

## [0.2.16] - 2026-12-24

### Added

- Add 27 pending_ref validation rows, pyscf_nao check, basis docs, and NOTICE CI gate

## [0.2.15] - 2026-12-24

### Changed

- Pause macOS in CI and release workflows until v1.0.0; add docs/PLATFORMS.md

## [0.2.14] - 2026-12-23

### Changed

- Update basis-sets NOTICE for 11 BSE basis sets and record session WORKLOG

## [0.2.13] - 2026-12-23

### Added

- Add 11 MolSSI BSE basis sets (H-Kr) and openqc basis-info command

## [0.2.12] - 2026-12-23

### Fixed

- Reset DIIS subspace when switching from coarse to full DFT grid during ramp

## [0.2.11] - 2026-12-23

### Changed

- Polish logs: dE=n/a on cycle 1, UTC timestamps, current vs base CPU clock, quiet SCF option

## [0.2.10] - 2026-12-23

### Changed

- Use translational sum rule to skip last atom displacements in Freq Hessian

## [0.2.9] - 2026-12-23

### Added

- Add DFT SCF grid ramp from (50,194) to (99,590) for UltraFine grids

## [0.2.8] - 2026-12-23

### Changed

- Skip CUDA initialization for DFT jobs when no GPU stage runs

## [0.2.7] - 2026-12-23

### Changed

- Parallelize DFT grid build and reuse SCF grid/Schwarz artifacts in dft_gradient

## [0.2.6] - 2026-12-23

### Changed

- Reuse resource budget and skip redundant DFT output formatting when need_outputs is false; reset SCF progress tracker per geometry

## [0.2.5] - 2026-12-23

### Fixed

- Update nprocshared_6 acceptance test to match Requested vCPUs telemetry label

## [0.2.4] - 2026-12-23

### Added

- LF line endings, examples/, progress lines/events/RPC, subprocess-free sysinfo/NVML telemetry, telemetry.json, cost-estimate, results.json, and Spectra/Opt GUI fixes

## [0.2.3] - 2026-12-22

### Changed

- Record valid full-clock laptop benchmark run (149955d) and regenerate REPORT.md

## [0.2.2] - 2026-12-22

### Fixed

- Fix MD012/MD032 markdownlint errors across 7 docs

## [0.2.1] - 2026-12-22

### Changed

- Process infrastructure (S1-S3), documentation suite, workflow maxrss/DF info, and XC gradient s/p/d fast paths
