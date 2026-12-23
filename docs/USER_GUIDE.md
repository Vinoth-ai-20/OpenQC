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
