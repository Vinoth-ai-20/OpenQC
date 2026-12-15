# OpenQC Optimization Log

Baseline commit: `873d8f3` (laptop: Ryzen 5 5600H 6C/12T, RTX 3050 Laptop 4 GB, 31596 MB RAM, Windows 11).

---

## Step A — Measurement Fixes (Leaf Busy Time, Peak Memory, Host Detection)

- **Changes:** Replaced overlapping `try_fold`/`try_reduce` busy guards in `two_electron.rs` with leaf `par_chunks(128)` guards (`busy <= wall` at 1T); added zero-subprocess OS peak memory (`K32GetProcessMemoryInfo` / `/proc/self/status` / `getrusage`) in `compute-backend` + `telemetry.rs`; added Win32 `ctypes` `GlobalMemoryStatusEx` & `GetLogicalProcessorInformation` + `requested_threads` / `distinct_physical_cores_in_use` in `benchmarks/run_benchmarks.py`.

| Metric (`water_rhf_sp`, 12T) | Before (`873d8f3`) | After (Step A) |
|---|---:|---:|
| Median wall (s) | `2.1075` | `1.7230` |
| `ERI / J-K` busy / wall | `7.1433 / 0.2241` (`31.9×`) | `~1.01 / 0.32` (`~3.1×`, leaf tasks) |
| `peak_memory_bytes` (MB) | `0.0` | `65.06` |
| `host.physical_cores` / `ram_mb` | `null` / `null` | `6` / `31596.1` |
| `distinct_physical_cores_in_use` | `null` | `6` |

---

## Step B — Backend Default (`Auto` = CPU) & DFT XC on CPU

- **Commit:** Step B (parent `4a70d72`)
- **Changes:** `BackendRequest::Auto` defaults to `CpuReference` (`compute-backend/src/lib.rs`); `eval_vxc_batches` in `dft-core/src/ks.rs` always runs in parallel on CPU (`par_iter` with `CpuReferenceBackend`), logging `"Note: DFT XC evaluation runs on CPU (per-batch GPU XC transfers disabled)."` when a GPU backend is requested.

| Metric (`benzene_b3lyp_sp_cuda`, 12T) | Before (`873d8f3`) | After (Step B) |
|---|---:|---:|
| Median wall (s) | `119.5340` | `47.7711` (`2.50×` faster) |
| `XC evaluation` (s) | `86.6850` | `9.8227` (`8.83×` faster) |
| CUDA H2D / D2H bytes | `54.40 GB` / `5.37 GB` | `4.98 MB` / `3.08 MB` |

---

## Step C — Telemetry Off Critical Path & Per-Process Host Cache

- **Commit:** Step C (parent `6404f20`)
- **Changes:** Checked `finish_rx.try_recv()` before running PDH/system-RAM/GPU polling in `telemetry.rs`; capped finalize wait at `2s` (`job-runner/src/lib.rs`); cached `has_nvidia_smi()` in `OnceLock`; replaced PowerShell `Get-CimInstance` Windows topology probe with zero-subprocess Win32 `GlobalMemoryStatusEx` + `GetLogicalProcessorInformation` (`compute-backend/src/lib.rs`).

| Metric (`water_rhf_sp`, 12T) | Before (`873d8f3`) | After (Step C) |
|---|---:|---:|
| Median wall (s) | `2.1075` | `0.3603` (`5.85×` faster) |
| `I/O & logging` (s) | `1.8487` | `0.0488` (`37.9×` faster) |
| Non-integral time (s) | `1.8834` | `0.0814` (`< 0.5s` target met) |


