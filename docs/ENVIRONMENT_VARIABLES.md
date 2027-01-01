# Environment Variables and CLI Flags

Every variable and flag below is verified against the codebase by `scripts/check_docs.py`.

## Environment Variables

| Variable | Default | Description |
|---|---|---|
| `OPENQC_CPU_TDP_W` | auto (model table) | Override CPU TDP (watts) used for labeled `ESTIMATED` CPU power/energy when RAPL is unavailable. |
| `OPENQC_DFTD3_LIB` | unset | Full path to optional runtime `s-dftd3` shared library (`libs-dftd3.so.1` on Linux, `libs-dftd3-1.dll` on Windows). |
| `OPENQC_ECHO_STDOUT` | unset | Mirror job log output to stdout when set (also enabled when `KUBERNETES_SERVICE_HOST` is set). |
| `OPENQC_ERI_CACHE` | enabled | Set to `0` to disable the in-core ERI cache and force direct J/K evaluation. |
| `OPENQC_SEMI_DIRECT_ERI` | enabled | Set to `0` to disable semi-direct ERI caching when the full cache exceeds budget. |
| `OPENQC_FTZ` | off | On `x86_64`, set to `1` to enable MXCSR FTZ and DAZ on rayon worker threads. Default off (see `DIAGNOSTICS.md`). |
| `OPENQC_GUESS_REUSE` | enabled | Set to `0` to disable overlap-projected orbital guess reuse across geometries (`Opt`, `Freq`, `IRC`, `Scan`). |
| `OPENQC_NO_AVX2` | off | Set to `1` to force generic scalar kernels instead of runtime AVX2+FMA dispatch. |
| `OPENQC_RHO_CUTOFF` | default (`1e-18` energy, `1e-16` grad) | Override the XC density skip threshold for diagnostic experiments. |
| `OPENQC_RESULTS_SCHEMA` | `2` | Select `results.json` schema version (`1` legacy, `2` QCSchema-embedded envelope). Overridden by `--results-schema`. |
| `OPENQC_STOP_AFTER_CYCLES` | off | Stop DFT SCF cleanly after `N` cycles (`"stopped after N cycles by request"`, exit `0`) and print stage timings/heartbeat summary. |
| `OPENQC_PROFILE_DIRECT_JK` | off | Set to `1` to print per-AM-class evaluation vs digestion timings and screening counts during direct J/K builds. |
| `OPENQC_MAX_EST_HOURS` | off | Abort before SCF with the pre-SCF estimate and route suggestions if estimated runtime exceeds this many hours. |
| `OPENQC_GRID_PARTITION` | auto (`ssf` > 60 atoms) | Override nuclear Voronoi partitioning scheme (`becke` or `ssf`). |
| `OPENQC_TELEMETRY_HZ` | `1.0` | Background telemetry sampling rate in Hz (clamped to `0.2..=5.0`). |
| `OPENQC_TIMERS` | enabled | Set to `0` to disable `StageTimers` instrumentation. |
| `OPENQC_XC_STATS` | off | Set to `1` to record density-threshold buckets and subnormal counts in the timings JSON. |
| `OPENQC_GIT_HASH` | build-time | Set by `build.rs` for `--version` output (`<short-hash>[+dirty]`). |

## CLI Flags (`openqc`)

### Top-level

| Flag / Subcommand | Description |
|---|---|
| `--help`, `-h` | Print CLI usage summary. |
| `--version`, `-V` | Print `openqc <version> (git <hash>[+dirty])`. |
| `--rpc` | Start JSON-RPC 2.0 stdio daemon. |
| `--runtime-probe` | Hidden diagnostic micro-benchmark for CPU features, `libm`, ERI-interleaved loops, and 1M-point AO evaluation. |
| `--bench-timers` | Hidden micro-benchmark measuring `StageTimers` guard overhead in ns/call. |
| `run` | Execute a `.gjf`/`.com` input deck. |
| `check` | Parse and validate an input deck without running electronic structure. |
| `cube` | Generate a Gaussian `.cube` file from an `.ochk` checkpoint. |
| `capabilities` | List available compute backends and supported features. |
| `benchmark` | Run a quick FP64 DGEMM benchmark on CPU (and CUDA if detected). |
| `basis-info` | Print element coverage, shell/function counts, convention, and BSE references for a built-in basis set. |
| `dispersion-info` | Report whether optional runtime `s-dftd3` was found, its path, version, and run a water `B3LYP-D3(BJ)` test. |
| `cost-estimate` | Estimate cloud/cluster cost from `<job>.telemetry.json` and `--prices <prices.toml>`. |

### `openqc run` Flags

| Flag | Default | Description |
|---|---|---|
| `--backend` | `auto` | Select compute backend (`auto`, `cpu`, `cuda`, `cuda-required`). `auto` selects CPU. |
| `--log` | `<stem>.log` | Path for the output log file. |
| `--fchk` | unset | Path for the formatted checkpoint output. |
| `--ochk` | unset | Path for the native checkpoint output. |
| `--timings-json` | unset | Write `StageTimingsSnapshot` JSON including cache decisions and counters. |
| `--json` | off | Print JSON execution payload to stdout. |
| `--export-grid` | unset | Export DFT integration grid points and weights as JSON and exit. |
| `--export-xc-grid` | unset | Export converged DFT density/XC grid samples as JSON and exit. |
| `--export-ecp-diag` | unset | Export ECP 1e matrices and eigenvalues as JSON and exit. |
| `--ecp-channels` | `all` | Filter ECP channels for `--export-ecp-diag` (`all`, `local`, `local_s`, `local_sp`). |

### `openqc cube` Flags

| Flag | Default | Description |
|---|---|---|
| `--ochk` | required | Input native checkpoint file. |
| `--out` | required | Output `.cube` file path. |
| `--kind` | `density` | Cube quantity (`density`, `spin`, `esp`, `mo=N`, `homo`, `lumo`). |
| `--grid` | `medium` | Cube grid quality (`coarse`, `medium`, `fine`). |

### Other Subcommand Flags

| Flag | Subcommand | Description |
|---|---|---|
| `--size` | `benchmark` | Matrix dimension for DGEMM benchmark (default `512`). |
| `--prices` | `cost-estimate` | Path to user-supplied TOML pricing table (no hardcoded prices). |
