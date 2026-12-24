# OpenQC Worklog

## Done (through `v0.2.24`, `c260424`)

- **Part A (`v0.2.6`–`v0.2.12`)**: Reused `RuntimeResourceBudget`, skipped redundant DFT outputs when `need_outputs == false`, parallelized `MolecularGrid::build` (bit-identical to serial), reused SCF grid/Schwarz in `dft_gradient_with_artifacts`, skipped CUDA init for DFT jobs with no GPU stage, added DFT SCF grid ramp (`(50,194)` -> `(99,590)` with DIIS reset), added translational sum rule for Freq last atom, and polished logs (`dE=n/a`, UTC timestamps, current vs base CPU clock, quiet SCF option).
- **Part B (`v0.2.13`–`v0.2.14`)**: Audited angular momentum support end to end; fetched 11 MolSSI BSE basis sets (`Z=1..36`) via `scripts/fetch_bse_bases.py`; verified `f`-function energies and analytic vs finite-difference gradients; added `openqc basis-info <name>`; updated `crates/basis-sets/NOTICE`.
- **Part M (`v0.2.15`)**: Paused macOS in CI and release workflows until `v1.0.0`; added `docs/PLATFORMS.md` with archived YAML snippets; retained `cfg(target_os = "macos")` code.
- **Part F & Validation (`v0.2.16`–`v0.2.24`)**: Added `pyscf_nao` check, 27 basis/f-function rows, updated `docs/USER_GUIDE.md`, `docs/VALIDATION.md`, `KNOWN_LIMITATIONS.md`, and `scripts/check_docs.py` `NOTICE` cross-check; fixed markdownlint `MD033`, `BSE_BASIS_FILE`, and `ELEMENT_Z_MAP`; promoted all rows against PySCF `2.15.1` (**`68 passed, 0 failed, 0 error, 0 pending_ref`**).
- **Part X (`v0.2.17`–`v0.2.19`)**: Tested skipping grid ramp on reused orbitals (slower: `7.181 s` vs `6.218 s`, reverted); added `benchmarks/run_benchmarks.py --quick`.

## In Progress

- **Empirical Dispersion (`s-dftd3` runtime loader)**: `crates/dispersion`, CLI `openqc dispersion-info`, keyword wiring, GUI enablement, `wB97X-D` XC-only warning, tests, pending validation rows, CI/workflow updates, and docs.

## Open

- Water `B3LYP/6-31G(d) Opt Freq` at 4 threads is `6.218 s` (down from `9.936 s`), above the `3.5 s` target because `xc_evaluation` (`3.44 s`, ~55%) and `gradient_xc` (`1.28 s`) dominate remaining wall time.
- `wB97X-D` empirical dispersion pair term (currently XC-only; documented and flagged).
- `6-311+G(3df,2p)` is not a standalone named entry in MolSSI BSE (`6-311++g(3df,3pd)` exists).
- macOS CI and release builds paused until `v1.0.0`.
