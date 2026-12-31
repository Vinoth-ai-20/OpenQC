# Large-Molecule Guide (`1,000–1,500` Basis Functions on a 32 GB Laptop)

This guide covers practical workflows, memory budgets, route choices, and
measured CPU timings for running medium-to-large DFT calculations
(`40–140` atoms, `340–1,400` basis functions) on a typical 32 GB laptop
(measurements below: AMD Ryzen 5 5600H `6C/12T`, `31.6 GB` RAM, Windows 11,
`6` compute threads).

## 1. Always Estimate Before Running

Zero-SCF pre-flight estimation runs a short calibration kernel (~1 s) and
reports basis count, Schwarz-surviving quartets, ERI/AO cache decisions,
peak RAM, and per-stage wall-clock estimates:

```bash
openqc estimate path/to/job.gjf
openqc estimate path/to/job.gjf --json
```

Use `OPENQC_MAX_EST_HOURS=<hours>` to abort automatically before SCF if a
job exceeds your wall-clock budget.

## 2. How OpenQC Splits `%mem`

When you pass `%mem=24GB` (or omit it, defaulting to host RAM budget):

- **ERI cache budget:** `50%` of `%mem` (`12 GB` for `%mem=24GB`).
  - If the full 8-fold Schwarz-screened cache fits, OpenQC uses **in-core caching**.
  - If it exceeds the budget, OpenQC uses **semi-direct caching** (stores the
    highest `eval_cost / byte` quartets up to the budget in a single
    preallocated buffer, evaluating remaining quartets directly each cycle).
  - Set `OPENQC_SEMI_DIRECT_ERI=0` or `OPENQC_ERI_CACHE=0` to force pure direct SCF.
- **AO-on-grid cache budget:** `25%` of `%mem` (`6 GB` for `%mem=24GB`),
  recomputing remaining spatial batches on the fly.
- **Matrices, DIIS, thread scratch:** remaining `25%`.

> **Tip:** On a 32 GB Windows laptop, set `%mem=20GB` to `%mem=24GB` and
> `%NProcShared=6` (physical core count) to leave room for the OS and avoid
> paging.

## 3. Recommended Route Strategy

| Goal | Recommended Route | Why |
| :--- | :--- | :--- |
| Initial geometry / sanity check | `#P PBE/def2-SVP RI-J Int=Grid=Fine` | Pure DFT + validated `RI-J` avoids 4-center `K` completely |
| Hybrid SP before Opt | `#P B3LYP/6-31G(d) Int=Grid=Fine` | Verify energy & cycle time before spending hours on `Opt` |
| Production hybrid SP | `#P B3LYP/6-31G(d)` (default `UltraFine`) | Grid ramping starts on `(50,194)` and switches to `(99,590)` near convergence |
| Avoid accidental marathon jobs | Always run `SP` before `Opt` or `Freq` | `Opt` ≈ `10–20× SP`; numerical `Freq` ≈ `6*N_atoms× gradient` |

### Grid and Partitioning Options

- `Int=Grid=Medium`, `Int=Grid=Fine`, `Int=Grid=UltraFine` (default),
  `Int=Grid=SuperFine` (`150,590`).
- For systems with `> 60` atoms, OpenQC automatically selects
  **Stratmann-Scuseria-Frisch (SSF)** grid partitioning (measured `13.6×`
  faster than standard Becke on 40 atoms; `0.72–3.01 s` for `80–137` atoms).
  Override with `OPENQC_GRID_PARTITION=becke|ssf`.

## 4. Measured Benchmarks (Ryzen 5 5600H, 6 Threads, B3LYP/6-31G(d))

All runs below are from real calibrated OpenQC sessions on this laptop:

| System | Atoms | `N_basis` | `%mem` | Full ERI Cache | Mode | Grid Build | Cycle 1 (`SAD`) | Cycle 2+ (`ΔP`) | XC / cyc | Diag / cyc |
| :--- | ---: | ---: | ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| `glycine_dense_4` | 40 | 340 | `24 GB` | `3.65 GB` | Full cache | `2.73 s` | `41.3 s` build + `1.1 s` | `1.1 s` | `2.55 s` | `0.010 s` |
| `glycine_dense_8` | 80 | 680 | `8 GB` | `30.42 GB` | Direct (`v0.2.79`) | `1.55 s` | `16.82 s` J/K | `84.60 s` J/K | `9.46 s` | `0.040 s` |
| `glycine_dense_8` | 80 | 680 | `8 GB` | `30.42 GB` | Direct (`v0.2.84`) | `1.55 s` | `~14 s` J/K | `~70 s` J/K | `9.31 s` | `0.040 s` |
| `glycine_dense_8` | 80 | 680 | `24 GB` | `30.42 GB` | Semi-direct `12 GB` (`v0.2.85`) | `1.52 s` | `52.1 s` build + `83.1 s` | `32.77 s` (`2.97×`) | `8.86 s` | `0.040 s` |
| `glycine_dense_12` | 120 | 1,020 | `24 GB` | `84.36 GB` | Direct (`v0.2.79`) | `3.01 s` | `38.26 s` J/K | `244.61 s` J/K | `19.03 s` | `0.116 s` |
| `glycine_dense_12` | 120 | 1,020 | `24 GB` | `84.36 GB` | Semi-direct `12 GB` (`v0.2.85`) | `3.01 s` | `73.0 s` build + `153.4 s` | `163.96 s` (`1.60×`) | `23.96 s` | `0.116 s` |
| `DNA-AGTC_2.gjf` | 137 | 1,382 | `8 GB` | `332.68 GB` | Direct (`v0.2.80`) | `0.72 s` (`50,194`) | `116.30 s` J/K | `~770 s` est (`99,590`) | `10.18 s` (`50,194`) | `0.240 s` |

## 5. Monitoring, Probing, and Safe Stopping

- **Live heartbeats:** Long stages (`Schwarz`, `Direct J/K`, `Semi-direct ERI
  cache build`, `XC pass`, `Diagonalization`) emit progress percentages,
  elapsed time, and ETAs every `10 s` or `10%`.
- **Probe cycle 1 without committing to a full run:**

  ```bash
  OPENQC_STOP_AFTER_CYCLES=1 openqc run job.gjf --log probe.log --timings-json probe.timings.json
  ```

  This exits cleanly (`exit 0`, `"stopped after 1 cycles by request"`) and
  skips gradients/optimization on `Force`/`Opt`/`Freq` decks.
- **Keep `OPENQC_STOP_AFTER_CYCLES` unset** for production runs.

## 6. Useful Environment Variables

| Variable | Effect |
| :--- | :--- |
| `OPENQC_STOP_AFTER_CYCLES=N` | Cleanly stop after `N` SCF cycles (skip Opt/Force gradients) |
| `OPENQC_MAX_EST_HOURS=H` | Abort before SCF if pre-SCF estimate exceeds `H` hours |
| `OPENQC_SEMI_DIRECT_ERI=0` | Disable semi-direct ERI caching (force pure direct SCF) |
| `OPENQC_ERI_CACHE=0` | Disable all ERI caching |
| `OPENQC_GRID_PARTITION=becke\|ssf` | Override automatic SSF partitioning (`> 60` atoms) |
| `OPENQC_DIRECT_NON_INCREMENTAL=1` | Disable incremental `ΔP` Fock builds |
| `OPENQC_PROFILE_DIRECT_JK=1` | Print per-AM-class eval vs digest timings |

See [ENVIRONMENT_VARIABLES.md](ENVIRONMENT_VARIABLES.md) for the complete list
and [COSX_DESIGN.md](COSX_DESIGN.md) for the planned semi-numerical exchange
acceleration targeting `5×–15×` faster hybrid DFT on `1,000+` basis functions.
