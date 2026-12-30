# OpenQC User Guide

## Running Calculations (`openqc`)

```bash
openqc --version
openqc run examples/water_sp.gjf --backend cpu --log water.log --fchk water.fchk --ochk water.ochk
openqc run examples/water_sp.gjf --backend cpu --timings-json water.timings.json --json
openqc cost-estimate water.telemetry.json --prices examples/prices.example.toml
```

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
