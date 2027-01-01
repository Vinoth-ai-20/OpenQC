# OpenQC User Guide

## Running Calculations (`openqc`)

```bash
openqc --version
openqc run examples/water_sp.gjf --backend cpu --log water.log --fchk water.fchk --ochk water.ochk
openqc run examples/water_sp.gjf --backend cpu --timings-json water.timings.json --json
openqc cost-estimate water.telemetry.json --prices examples/prices.example.toml
```

### CLI Subcommands and Deprecated Aliases (`0.3.x`)

| Canonical Command | Deprecated Alias (removed in `0.4.0`) | Purpose |
| :--- | :--- | :--- |
| `openqc run` | — | Execute a `.gjf`/`.com` deck (or `--qcschema in.json out.json`) |
| `openqc estimate` | `openqc est` | Zero-SCF cost, memory, and runtime estimate |
| `openqc check` | — | Parse and validate an input deck without running SCF |
| `openqc cube` | — | Generate `.cube` volumetric grids from `.ochk` |
| `openqc capabilities [--json]` | `openqc --capabilities`, `openqc caps` | Report backends, methods, functionals, bases, and schemas |
| `openqc basis-info <name>` | — | Show element coverage and BSE references for a built-in basis |
| `openqc libxc-info` | — | Probe optional runtime `libxc` library |
| `openqc dispersion-info [--functionals]` | `openqc disp-info` | Probe optional runtime `s-dftd3` and `dftd4` libraries |
| `openqc cost-estimate` | `openqc cost` | Estimate cost from `<job>.telemetry.json` and `--prices` |
| `openqc benchmark [--size N] [--diag]` | — | Quick DGEMM and diagonalization hardware benchmark |
| `openqc --rpc` | — | JSON-RPC 2.0 stdio daemon |

## Example Input Deck

```text
%nprocshared=4
%mem=8GB
#p B3LYP/6-31G(d) SP

Water single point

0 1
O   0.000000   0.000000   0.117297
H   0.000000   0.757200  -0.469169
H   0.000000  -0.757200  -0.469169

```

## Outputs

- **Log file (`--log`):** Contains route header, active SCF convergence criteria, per-cycle energies and commutator errors (`\| [F,D] = ...`), `SCF Done:` summary, properties (dipole, Mulliken charges, gradients, frequencies), and the `OPENQC EXECUTION TELEMETRY & BENCHMARK REPORT` block.
- **Native checkpoint (`--ochk`):** Stores geometry, basis, MOs, density, and optional spin density / frequency data for `openqc cube`.
- **Formatted checkpoint (`--fchk`):** Interoperable formatted checkpoint output.
- **Timings JSON (`--timings-json`):** Structured `StageTimingsSnapshot` with wall/busy seconds per stage, counters, ERI/AO cache decisions, and optional `xc_stats`.

## Cancellation

Send `SIGINT` (`Ctrl+C`) or `SIGTERM` (on Unix) or console close/ctrl events (on Windows). OpenQC checks cancellation cleanly, exits without corrupting checkpoint files, and writes a final telemetry report with `Status: Cancelled`.

## Memory Behavior

OpenQC derives its runtime memory budget from `%mem`, SLURM (`SLURM_MEM_PER_NODE` / `SLURM_MEM_PER_CPU`), and Linux cgroups. When neither is specified, it falls back to 50% of detected host RAM (`2 GiB` if unavailable).

- **ERI cache:** Up to `effective_ram_bytes / 2`. Falls back to direct J/K if exceeded.
- **AO-on-grid cache:** Up to `effective_ram_bytes / 4`. Falls back to per-batch AO recomputation if exceeded.
- Always check `ao_cache_used` and `eri_cache_used` in `--timings-json` when benchmarking.

## Built-in Basis Sets & Angular Conventions

OpenQC bundles 25 offline basis sets sourced from the MolSSI Basis Set Exchange REST API (`openqc basis-info <name>` prints exact element ranges, shell/function counts, and citations):

| Family | Basis Sets | Default Convention | Element Coverage |
|---|---|---|---|
| Minimal / Split-valence Pople | `STO-3G`, `3-21G`, `4-31G`, `6-31G`, `6-31G(d)`, `6-31G(d,p)`, `6-31+G(d)`, `6-31+G(d,p)`, `6-31++G(d,p)` | Cartesian (`6D 10F`) | Up to `H–Kr` (varies by set; diffuse sets `H–Ar`) |
| Triple-zeta Pople | `6-311G`, `6-311G(d)`, `6-311G(d,p)`, `6-311+G(d,p)`, `6-311++G(d,p)`, `6-311G(2df,2pd)` | Spherical (`5D 7F`) | Up to `H–Ca` / `H–Kr` (varies by set) |
| Dunning correlation-consistent | `cc-pVDZ`, `aug-cc-pVDZ`, `cc-pVTZ`, `aug-cc-pVTZ` | Spherical (`5D 7F`) | `H–Kr` (`Z=1..36`, excluding missing noble/alkali entries in BSE) |
| Ahlrichs def2 | `def2-SVP`, `def2-SVPD`, `def2-TZVP`, `def2-TZVPP`, `def2-TZVPD` | Spherical (`5D 7F`) | `H–Kr` (`Z=1..36`; `def2-SVP` also ships heavier elements) |
| ECP | `LANL2DZ` | Spherical (`5D 7F`) | `H–Pu` (validated for `I` and `HI` `s`/`p` valence only) |

- **Overrides:** Include `5D`, `6D`, `7F`, or `10F` in the route line to override the family default.
- **Cost & memory guidance:** Triple-zeta basis sets with `f` functions (`def2-TZVP`, `cc-pVTZ`, `aug-cc-pVTZ`) increase both the in-core ERI cache and AO-on-grid cache requirements significantly compared with double-zeta sets (`6-31G(d)`, `def2-SVP`). Specify `%mem=8GB` or larger on workstation/CI machines when running DFT on medium molecules (`>= 10` atoms) to keep the AO cache enabled.

## Empirical Dispersion (Optional `s-dftd3`)

OpenQC loads `s-dftd3` (`LGPL-3.0-or-later`) dynamically at runtime when empirical dispersion is requested (`openqc dispersion-info --functionals` verifies discovery, runs a water `B3LYP-D3(BJ)` check, and prints a functional support table):

- **Keywords:** `EmpiricalDispersion=GD3BJ` (default two-body, no ATM term), `GD3` / `D3ZERO`, `GD3BJ(ATM)`, `GD3(ATM)`, `NoDispersion`, route words `D3BJ` / `D3ZERO`, or `-D3BJ` / `-D3` functional suffixes.
- **Functionals:** `B3LYP`, `PBE`, `PBE0`, `BLYP`, `TPSS`, and `HF` support both `D3(BJ)` and `D3(0)`; `M06-2X` supports `D3(0)` only; `SVWN5` has no parameters; `wB97X-D` uses its own dispersion definition (XC-only in OpenQC; not mapped to standalone D3).
- **Library discovery:** `OPENQC_DFTD3_LIB`, executable directory, `CONDA_PREFIX` (`lib/` on Linux, `Library\bin\` on Windows), then system loader names (`libs-dftd3.so.1` / `libs-dftd3-1.dll`).
- **Missing library:** Fails before SCF with `UnsupportedFeature` and install instructions (`conda install -c conda-forge simple-dftd3`, meson source build, or `OPENQC_DFTD3_LIB`).

## Empirical Dispersion (Optional `dftd4` / D4) and Runtime `libxc`

- **D4 keywords:** `EmpiricalDispersion=D4` (`GD4`, `D4(ATM)`), `D4(2B)`, `D4S`, route words `D4` / `D4-2B` / `D4S`, or `-D4` suffixes (e.g. `r2SCAN-D4/def2-SVP`). Uses `OPENQC_DFTD4_LIB` (`openqc dispersion-info`).
- **Runtime `libxc`:** Curated aliases `SCAN`, `r2SCAN`, `CAM-B3LYP`, `wB97X`, `revPBE`, `M06-L` (written with `/basis`, e.g. `SCAN/def2-SVP`) or explicit `libxc:<name>` / `libxc:<x>+<c>`. Uses `OPENQC_LIBXC_LIB` (`openqc libxc-info`). Single-point energies only.
- **wB97X-D dispersion (opt-in):** Built-in `wB97X-D` stays XC-only by default (preserving PySCF XC-only parity and printing the warning) until Psi4 total-energy rows are validated. Set `OPENQC_WB97XD_DISP=1` to include the published Chai & Head-Gordon (2008) damped `C6/R^6` pair term (energy and analytic gradient).

## Symmetry Keywords (Additive Schema-1 `symmetry` Field)

- **Default:** Point-group detection runs at `Symmetry=Standard` (`tol = 1e-4 Å`) without altering input coordinates. Logs print `Point group: ...` and `results.json` includes an additive `symmetry` object (`point_group`, `mode`, `tolerance_ang`, `is_linear`, `has_inversion`, `principal_axis_order`, `symmetry_number`, `reoriented`, `symmetrized`, `standard_axes`, `center_of_mass_bohr`, `principal_irrep`).
- **Keywords:** `Symmetry=Off` (`NoSymm`/`NoSymmetry`/`NoSym`), `Symmetry=Loose` (`1e-2 Å`), `Symmetry=Standard` (`1e-4 Å`), `Symmetry=Tight` (`1e-6 Å`), `Symmetry=Reorient`, `Symmetry=Symmetrize`.

## Route Keyword Precedence & Collision Rules

| Keyword | With `/basis` | Standalone (no `/basis`) | Notes |
| :--- | :--- | :--- | :--- |
| `SCAN` / `Scan` | `libxc` `SCAN` meta-GGA | `JobKind::Scan` PES scan | Case-insensitive; always use `SCAN/<basis>` for the functional |
| `Opt`, `Freq` | — | Combine in either order → `OptFreq` | `Opt=TS` + `Freq` returns `UnsupportedFeature` instead of silently overwriting `TsOpt` |
| `SP`, `Force`, `IRC`, `NMR` | — | Job / property keywords | `NMR` supports closed-shell `RHF`, `SVWN5`, `PBE`, `BLYP`, `B3LYP`, `PBE0` |
| `TS` | — | Use `Opt=TS` | Standalone `TS` is rejected |
| `Stable`, `B97D` | — | Rejected (not implemented) | Explicit error rather than silent ignore |
| `HF`, `MP2`, `CCSD`, `CCSD(T)` | Method + basis | Standalone method | `CCSD(T)/6-31G(d)` keeps parenthesized `(T)` intact before splitting `/` |
| `D3` / `D3BJ` / `D3ZERO` | `-D3` / `-D3BJ` suffix | Use `D3BJ`, `D3ZERO`, or `EmpiricalDispersion=GD3\|GD3BJ` | Bare `D3` is rejected (ambiguous between zero and BJ damping) |
| `D4` / `D4(2B)` / `D4S` | `-D4` suffix | `D4` / `D4-2B` / `D4S` or `EmpiricalDispersion=D4` | Nested parentheses like `GD3BJ(ATM)` and `D4(2B)` are preserved |
| `r2SCAN`, `CAM-B3LYP`, `wB97X`, `revPBE`, `M06-L` | `libxc` functional alias | `libxc` functional alias | Checked before stripping optional `R`/`U` spin prefixes so `r2SCAN` is intact |

## Large Molecules

Always estimate cost and memory before launching a large job:

```bash
openqc estimate input.gjf
openqc estimate input.gjf --json --prices prices.toml
openqc estimate input.gjf --no-cal   # skip quick CPU calibration (~0.2-1.0 s total)
```

`openqc estimate` runs zero SCF iterations and reports atom/electron/shell/basis counts, estimated DFT grid points, Schwarz-surviving quartets by angular momentum class, ERI and AO cache decisions, DF auxiliary sizes (when requested), peak memory, and hardware-calibrated SP / Opt (15 steps) / Freq estimates.

### Safety Guard & Heartbeats

- **Job-header warning:** Jobs automatically print a pre-SCF estimate when predicted time per SCF cycle exceeds 5 minutes or peak memory exceeds the runtime budget.
- **Hard stop:** Set `OPENQC_MAX_EST_HOURS=<hours>` (default off) to abort before SCF with the full estimate and route suggestions.
- **Throttled heartbeats:** Long stages (`DFT grid build`, `Schwarz & screening`, `ERI cache estimate`, `AO cache decision & build`, `Direct J/K build`, `XC pass`, `Diagonalization`, `Gradient 2e`, `Gradient XC`) emit `start`, throttled `progress` (at most once per 10 s and at 10% steps with `%`, elapsed, and ETA), and `end` lines, plus `Cycle 1 in progress` prefixes on the first SCF cycle.

### Grid Keywords & Partitioning

- `Int=Grid=Coarse` (`35,110`), `Int=Grid=Medium` (`50,194`), `Int=Grid=Fine` (`75,302`), `Int=Grid=UltraFine` (`99,590`, default), `Int=Grid=SuperFine` (`150,590` using the highest embedded Lebedev angular order).
- **Partitioning:** Molecules with `<= 60` atoms use neighbor-limited Becke (`18.0 Bohr` cutoff; `1.22e-9 Eh` difference vs full `O(N^3)` Becke on `glycine_dense_4`). Above `60` atoms, OpenQC automatically selects compact-support Stratmann-Scuseria-Frisch (SSF) partitioning with a log notice (`OPENQC_GRID_PARTITION=becke|ssf` overrides). On `glycine_dense_4` (40 atoms), SSF cuts grid build time from `3.54 s` to `0.26 s` (`13.6x` faster, `dE = 1.72e-6 Eh`).

### Recommended Routes & Current Limits

1. **Run SP first** before starting `Opt` or `Freq`.
2. **Use smaller basis sets** (e.g. `3-21G` or `def2-SVP`) and `Int=Grid=Fine` / `Medium` for initial geometry screening.
3. **Pure DFT with `RI-J`** (e.g. `PBE/def2-SVP RI-J`) avoids `O(N^4)` direct ERI exchange builds for single-point energies.
4. **Thread count:** On SMT laptops (e.g. Ryzen 5 5600H, 6C/12T), physical-core counts (`%nprocshared=6`) beat SMT (`12T`) on memory-bandwidth-bound cached ERI contraction (`glycine_dense_4`: `87.4 s` at `6T` vs `94.1 s` at `12T`).
5. **Current limit:** Density-fitting nuclear gradients are not implemented yet, so `Opt` / `Force` / `Freq` cannot be combined with `RI-J` / `RI-JK`.

### Measured Cluster Timings (Ryzen 5 5600H, `B3LYP/6-31G(d) UltraFine`)

| System | Atoms | Basis (`N`) | `6T` Wall | `12T` Wall | ERI Cache | AO Cache |
|---|---:|---:|---:|---:|---|---|
| `h2o` | 3 | 19 | — | `0.24 s` | cached | cached |
| `glycine` | 10 | 85 | `3.57 s` | `2.97 s` | cached (`0.07 GB`) | cached (`1.33 GB`) |
| `benzene` | 12 | 102 | — | `3.55 s` | cached (`0.13 GB`) | cached (`1.60 GB`) |
| `glycine_dense_4` | 40 | 340 | `87.37 s` | `88.57 s` | cached (`3.82 GB`) | partial (`3.95 / 8.74 GB`) |
| `glycine_dense_8` | 80 | 680 | est. only | est. only | direct (`28.8 GB`) | partial / recompute (`32.6 GB`) |
| `glycine_dense_12` | 120 | 1,020 | est. only | est. only | direct (`80.3 GB`) | recompute (`48.9 GB`) |

### Matrix Memory & Diagonalization Scaling (per `N × N` FP64 Matrix)

| Basis (`N`) | 1 Matrix | DIIS (`8` vecs × 2 + 12) | `faer` CPU DGEMM | `symmetric_eigh` |
|---:|---:|---:|---:|---:|
| `340` (`glycine_dense_4`) | `0.9 MB` | `25 MB` | `~0.6 ms` | `~10 ms` |
| `1,000` | `7.6 MB` | `214 MB` | `11.26 ms` | `103.83 ms` |
| `1,250` | `11.9 MB` | `334 MB` | `19.08 ms` | `173.13 ms` |
| `1,500` | `17.2 MB` | `481 MB` | `33.27 ms` | `267.80 ms` |
