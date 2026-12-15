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

---

## Step D — ERI/J-K Thread-Local Scratch, Accumulators, & Cost-Balanced Chunking

- **Commit:** Step D (parent `cc95d36`)
- **Changes:** Added `hermite_e_1d_into` + `HermiteRScratch` (`hermite.rs`) and `EriScratch` + `shell_quartet_eri_omega_into` (`two_electron.rs`) to eliminate per-quartet and per-primitive-quartet heap allocations; replaced fixed 128-quartet chunks with primitive×angular cost-balanced chunks and per-thread `(j_acc, k_acc, EriScratch)` accumulators reduced once per thread split.

| Threads (`benzene_rhf_sp`) | Before (`873d8f3`, s) | Before Speedup | After Step D (s) | After Speedup |
|---:|---:|---:|---:|---:|
| 1 | `187.2730` | `1.00×` | `143.0477` | `1.00×` |
| 2 | `137.2133` | `1.36×` | `86.0546` | `1.66×` *(target `>= 1.8×`)* |
| 4 | `70.7746` | `2.65×` | `46.2461` | `3.09×` |
| 6 | `54.5647` | `3.43×` | `36.7343` | `3.89×` *(target `>= 4.5×`)* |
| 12 | `35.5702` | `5.26×` | `23.2760` | `6.15×` |

---

## Step E — In-Core ERI Cache with Runtime Budget Fallback

- **Commit:** Step E (parent `a8eee55`)
- **Changes:** Added `InCoreEriCache` / `try_build_eri_cache` (`molecular-integrals/src/two_electron.rs`) storing Schwarz-screened unique shell-quartet blocks indexed by block offsets (`usize`, no 8-bit basis limit); wired `eri_cache_budget_bytes` (`effective_ram_bytes / 2`) into `RhfConfig`, `UhfConfig`, `RohfConfig`, and `DftConfig` (with separate RSH `erf` cache from remaining budget); added cache size/build-time and fallback counters (`StageTimers`) and fallback log `"ERI cache disabled: needs X, budget Y"`; updated `RuntimeResourceBudget` fallback to 50% of detected host RAM (`2 GiB` if unknown).

| Case (12T) | Before (`873d8f3`, s) | After Step E (s) | Speedup vs Baseline | Cache Size (MB) | Build Time (s) |
|---|---:|---:|---:|---:|---:|
| `water_rhf_sp` | `2.1075` | `0.3133` | `6.73×` | `0.25` | `0.0039` |
| `benzene_rhf_sp` | `35.5702` | `3.2538` | `10.93×` | `139.95` | `2.1834` |
| `benzene_b3lyp_sp` | `44.1137` | `14.3783` | `3.07×` | `139.95` | `2.3371` |
| `benzene_b3lyp_force` | `65.1712` | `27.1661` | `2.40×` | `139.95` | `2.3370` |
| `water_rhf_freq` | `4.1972` | `1.9562` | `2.15×` | `4.75` | `0.0777` |

---

## Step F — Overlap-Projected Orbital Reuse Across Geometries

- **Commit:** Step F (parent `87a92fd`)
- **Changes:** Added `OrbitalReuseGuess`, `project_occupied_orbitals` ($C' = C_{\text{occ}} (C_{\text{occ}}^T S_{\text{new}} C_{\text{occ}})^{-1/2}$), and `OPENQC_GUESS_REUSE=0` override in `scf-core`; wired into RHF, UHF, RKS, and UKS with automatic DIIS reset and fallback to default SAD/Core guess on early divergence or `> 32` cycles; wired sequential reuse into `Opt`, `OptFreq`, `Scan`, `IRC`, and reference-geometry reuse into `Freq` displacements (`job-runner`); added mean SCF cycles/point logging and `orbital_reuse_opt_freq_uhf_and_rks_match_default_guess` test.

| Case | Before (`87a92fd`) | After Step F | Note |
|---|---:|---:|---|
| `water_rhf_freq` (12T) | `2.0565s` (`209` SCF cycles, `11.00/pt`, spread `0.0865s`) | `2.0041s` (min `1.9239s`, spread `0.2140s`, **`155` SCF cycles**, `8.16/pt`) | SCF cycles `-25.8%`; wall delta `0.052s <= spread` (**no change**) |
| `water_rhf_opt` (test) | `11.00` mean cycles/pt | `9.00` mean cycles/pt | `dE = 1.56e-13 Eh` |
| `ch3_uhf_opt` (test) | `11.00` mean cycles/pt | `8.62` mean cycles/pt | `dE = 1.14e-13 Eh` |
| `water_b3lyp_opt` (test) | `9.00` mean cycles/pt | `7.33` mean cycles/pt | `dE = 2.84e-14 Eh` |

---

## Step H — Spatially Compact Morton XC Batching, AO Screening, & Budgeted AO Cache

- **Commit:** Step H (parent `005f0d2`)
- **Changes:** Added 3D Morton (Z-order) sorting within each atomic grid (`XC_BATCH_SIZE = 384`, `grid.rs`); added conservative shell radial cutoff bounds (`shell_cutoff_radii`, default `1e-12`) and batch bounding-box active AO filtering (`batch_active_shells_and_aos`) in both `ks.rs` and `grad.rs`; compacted `PrecomputedGridAo` to `p x m` dense blocks with runtime `ao_cache_budget_bytes` (`effective_ram_bytes / 4`) and per-batch recompute fallback; replaced per-batch heap allocations with `XcThreadScratch` + sequential `faer` slice `matmul_slice_seq`/`matmul_at_b_slice_seq` + symmetric scatter (`scatter_sym_add`) and stack buffers in `eval_shell_and_grad`; added `xc_screening_matches_unscreened_and_recompute_fallback` test.

| Case (12T) | Before (`87a92fd`, s) | After Step H (s) | Spread (s) | XC Stage (Before -> After, s) | AO Stage (Before -> After, s) | Peak RAM (MB) |
|---|---:|---:|---:|---:|---:|---:|
| `benzene_b3lyp_sp` | `16.1493` | `8.5448` (`1.89×`) | `1.0567` | `9.7415 -> 3.2650` | `2.2852 -> 0.9562` | `2304.3` *(was `2411.8`)* |
| `benzene_b3lyp_force` | `29.6572` | `22.9444` (`1.29×`) | `3.3271` | `9.6624 -> 2.8858` | `2.1456 -> 0.9569` | `2304.1` *(was `2417.4`)* |
| `glycine_b3lyp_sp` | `14.0529` | `7.0333` (`2.00×`) | `0.3836` | `9.8439 -> 3.4027` *(target `<= 3s`)* | `1.5335 -> 0.7396` | `1563.7` *(was `1701.4`)* |
| `glycine_b3lyp_force` | `24.0812` | `15.3418` (`1.57×`) | `1.6006` | `11.5785 -> 3.2316` | `1.7350 -> 0.9188` | `1563.7` *(was `1692.3`)* |

---

## Step I — Startup, Telemetry, Thread-Pool, & Per-Geometry Overhead

- **Commit:** Step I (parent `ddae605`)
- **Changes:** Skipped `nvidia-smi` probes on CPU jobs and deferred heavy Windows `powershell` RAM/PDH polling until `sample_count >= 2` while waking/stopping immediately on `stop_worker` (`telemetry.rs`); cached `rayon::ThreadPool` per thread count (`resources.rs`); cached atomic SAD densities per `(element, spherical, shells, ECP)` (`sad.rs`); added `need_outputs` to skip wasted `format_log`/`format_fchk`/`NativeCheckpoint`/JSON serialization on intermediate `Opt`/`Freq`/`Scan`/`IRC` geometries and removed per-SCF-cycle `lw.flush()` (`job-runner/src/lib.rs`).

| Case (12T) | Before (`3b1a867`, s) | After Step I (s) | Spread (s) | Speedup | Non-Integral Time (Before -> After, s) | `I/O & logging` (Before -> After, s) |
|---|---:|---:|---:|---:|---:|---:|
| `water_rhf_sp` | `0.3380` | `0.0868` | `0.0136` | `3.89×` | `0.2828 -> 0.0177` *(target `< 0.1s`)* | `0.2607 -> 0.0013` |
| `water_rhf_freq` | `2.1297` | `0.9568` | `0.0558` | `2.23×` | `1.6515 -> 0.4159` | `1.2782 -> 0.1273` |







