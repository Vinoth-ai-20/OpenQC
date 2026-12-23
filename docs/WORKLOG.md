# OpenQC Worklog

## Done (this session, `v0.2.5` -> `v0.2.14`)

- **A1 (`v0.2.6`, `e966650`)**: Reused `RuntimeResourceBudget` once per geometry, skipped redundant DFT log/fchk/JSON formatting when `need_outputs == false`, and reset `ScfProgressTracker` when `cyc.cycle == 1`.
- **A2 (`v0.2.7`, `696869c`)**: Parallelized `MolecularGrid::build` across atoms with `rayon` (bit-identical to serial build; tested) and added `DftScfArtifacts` + `run_rks_with_artifacts` / `run_uks_with_artifacts` + `dft_gradient_with_artifacts` to reuse SCF grid and Schwarz matrix in gradients.
- **A3 (`v0.2.8`, `88a45b0`)**: Verified `Auto` defaults to CPU; skipped CUDA initialization in `openqc run` and RPC when `--backend cuda` is passed on DFT/TDDFT jobs with no GPU stage.
- **A4 (`v0.2.9`, `901f95e` + `v0.2.12`, `9d92718`)**: Added DFT SCF grid ramp (`(50,194)` -> `(99,590)` for `UltraFine` when not explicit `Int=Grid` and `OPENQC_GRID_RAMP != 0`), with DIIS reset on grid switch and strict convergence on the full grid.
- **A5 (`v0.2.10`, `1b556f6`)**: Implemented translational sum rule in `vibrations::compute_frequencies` to skip the last atom's Hessian displacements (water Freq 18 -> 12 gradient evaluations). Exact dipole derivative sum rule includes net charge.
- **A6 (`v0.2.11`, `63a857d`)**: First SCF cycle prints `dE=n/a`; telemetry `Start`/`End` formatted as `YYYY-MM-DD HH:MM:SS UTC`; CPU frequency prints live `current min/avg/peak` separately from `base`; GPU tag uses `[device-wide; not used by this job]`; quiet SCF option for Freq/Scan/IRC via `OPENQC_LOG_SCF_CYCLES`.
- **A7 timing (`v0.2.12`, water B3LYP/6-31G(d) Opt Freq, 4 threads)**:
  - Baseline (`v0.2.5`): **9.936 s** (158 SCF cycles, 23 grad evals, DFT grid 1.218 s, XC 5.594 s, Grad XC 1.687 s)
  - After Part A (`v0.2.12`, `Ramp=1`): **6.218 s** (**-37.4%**, 127 SCF cycles, 17 grad evals, DFT grid 0.301 s, XC 3.444 s, Grad XC 1.277 s, exact same `E=-76.408953901348 Eh` and `ZPE=0.021160 Eh`).
  - After Part A (`v0.2.12`, `Ramp=0`): **6.833 s** (116 SCF cycles).
- **B1 audit**: Audited angular momentum limits end to end across `basis-sets`, `boys.rs`, `hermite.rs`, `one_electron.rs`, `two_electron.rs`, `gradients.rs`, `spherical.rs`, `ecp.rs`, and `dft-core` (`ks.rs`, `grad.rs`).
- **B2 (`v0.2.13`, `58b1e74`)**: Fetched 11 basis sets for `Z=1..36` directly from the MolSSI Basis Set Exchange REST API (`scripts/fetch_bse_bases.py`): `6-31+G(d,p)`, `6-31++G(d,p)`, `6-311+G(d,p)`, `6-311++G(d,p)`, `6-311G(2df,2pd)`, `cc-pVTZ`, `aug-cc-pVTZ`, `def2-SVPD`, `def2-TZVP`, `def2-TZVPP`, `def2-TZVPD`. Updated `crates/basis-sets/NOTICE`. Note: `6-311+G(3df,2p)` is not a standalone named entry in BSE (`6-311++g(3df,3pd)` exists).
- **B3 (verified, no numerical changes needed)**: Verified `f`-function energies and analytic vs finite-difference gradients on water:
  - `RHF/def2-TZVP`: `E=-76.0590062973 Eh`, `max|sum(grad)|=2.07e-14`, `max|ana-FD|=4.78e-07`
  - `RHF/cc-pVTZ`: `E=-76.0571290134 Eh`, `max|sum(grad)|=4.61e-13`, `max|ana-FD|=4.87e-07`
  - `B3LYP/def2-TZVP`: `E=-76.4629273119 Eh`, `max|sum(grad)|=4.50e-14`, `max|ana-FD|=4.66e-07`
- **B5 (`v0.2.13`)**: Added `openqc basis-info <name>` CLI subcommand backed by `basis_sets::builtin_basis_summary`.

## Open / Next

- Further optimize `xc_evaluation` (3.44 s) and `gradient_xc` (1.28 s) to bring water B3LYP/6-31G(d) Opt Freq from 6.22 s down to `<= 3.5 s` (reusing SCF AO cache inside `xc_gradient_contraction` and skipping grid ramp on orbital-reused Freq displacements).
- Add `pending_ref` rows to `validation/matrix.toml` and `validation/generate_references.py` for the new basis families and `f`-function molecules (H2O, H2S/HCl, CH3 UHF, radical anion, CO2/formamide).
- Update `docs/USER_GUIDE.md` and `KNOWN_LIMITATIONS.md` with the expanded basis table and element coverage (`H–Kr`; `6-311+G(3df,2p)` not in BSE).
- Run `cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, full `cargo test --workspace --locked`, and `cargo build --release --locked --bin openqc-gui` smoke test on final commit.
