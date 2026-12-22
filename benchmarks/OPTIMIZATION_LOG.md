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

---

## Step J — ERI Kernel (Shell-Pair Data, Tabulated Taylor Boys, & Hermite Specialization)

- **Commit:** Step J (parent `34f2cf6`)
- **Changes:** Replaced per-quartet Boys evaluation with a 6th-order tabulated Taylor interpolation ($\Delta T = 1/16$, 577 points) + downward recurrence + asymptotic expansion (`boys.rs`, keeping `boys_array_ref` under `#[cfg(test)]`); added precomputed `ShellPairTable` / `ShellPairData` (Hermite $E$ coefficients, product centers, norms, radial bounds), primitive-pair screening, and `(ss|ss)`, `(ps|ss)`/`(sp|ss)`, and `(AB|ss)` fast paths (`two_electron.rs`, wired into `InCoreEriCache::try_build` and `build_jk_direct_omega`); specialized `HermiteCoulombTable::compute_scaled_into` for $l_{\max} \le 3$ without vector zero-fills (`hermite.rs`).
- **Tests:** `boys_matches_reference_across_full_range` ($\le 10^{-14}$ rel across $[0, 2000]$), `eri_new_vs_old_kernel_parity` ($\le 10^{-13}$ up to `d` shells on water, benzene, CH3, conventional and `erf`), `validation-runner --slow`: 41 passed, 0 failed.

| Case | Before (`3b1a867`, s) | After Step J (s) | Spread (s) | Speedup | ERI Stage (Before -> After, s) | ERI Cache Build (Before -> After, s) |
|---|---:|---:|---:|---:|---:|---:|
| `benzene_rhf_sp_t1` (1T) | `17.0201` | `5.8974` | `0.4982` | `2.89×` | `16.6710 -> 5.8030` | `13.3972 -> 2.8828` *(target `<= 6s`)* |
| `benzene_rhf_sp` (12T) | `3.2474` | `1.4061` | `0.3593` | `2.31×` | `3.0815 -> 1.2621` | `2.3793 -> 0.5897` |
| `benzene_b3lyp_sp` (12T) | `8.6362` | `6.1608` | `0.2385` | `1.40×` | `3.0816 -> 1.2861` | `2.4699 -> 0.6327` |
| `glycine_b3lyp_sp` (12T) | `5.7734` | `6.3619` *(no change vs 0.9974s spread)* | `0.6013` | `0.91×` | `1.8701 -> 1.0546` | `1.0695 -> 0.2483` |

### Per-Class ERI Kernel Profile (`benzene` / 6-31G(d), single-threaded)

| Class | Quartets | Before (`us/q`) | After Step J (`us/q`) | Speedup |
|---|---:|---:|---:|---:|
| `(0000)` | 96,747 | `11.317` | `0.442` | `25.60×` |
| `(1000)` | 159,240 | `15.265` | `1.768` | `8.63×` |
| `(1010)` | 64,959 | `19.095` | `3.740` | `5.11×` |
| `(1100)` | 34,782 | `23.096` | `4.843` | `4.77×` |
| `(1110)` | 28,080 | `26.142` | `7.715` | `3.39×` |
| `(1111)` | 3,081 | `32.067` | `18.995` | `1.69×` |
| `(2000)` | 78,768 | `15.948` | `2.547` | `6.26×` |
| `(2010)` | 64,608 | `17.802` | `4.146` | `4.29×` |
| `(2011)` | 14,040 | `22.385` | `10.556` | `2.12×` |
| `(2020)` | 16,020 | `14.886` | `6.143` | `2.42×` |
| `(2100)` | 31,992 | `26.947` | `5.865` | `4.59×` |
| `(2110)` | 25,920 | `28.683` | `11.130` | `2.58×` |
| `(2111)` | 5,616 | `32.109` | `19.946` | `1.61×` |
| `(2120)` | 12,960 | `23.158` | `11.996` | `1.93×` |
| `(2121)` | 2,628 | `30.029` | `21.205` | `1.42×` |
| `(2200)` | 9,285 | `31.049` | `7.703` | `4.03×` |
| `(2210)` | 7,560 | `31.966` | `11.696` | `2.73×` |
| `(2211)` | 1,638 | `31.986` | `19.853` | `1.61×` |
| `(2220)` | 3,780 | `24.861` | `12.623` | `1.97×` |
| `(2221)` | 1,512 | `28.512` | `20.676` | `1.38×` |
| `(2222)` | 231 | `27.471` | `20.500` | `1.34×` |
| **TOTAL** | **663,447** | **18.467 (`12.252s`)** | **4.222 (`2.801s`)** | **4.37×** |

---

## Step K — 2e Gradient & XC Gradient Optimization

- **Commit:** Step K (parent `50c7fc3`)
- **Changes (2e gradient, `molecular-integrals/src/gradients.rs`):** Added density-weighted Schwarz shell-quartet screening (`p_tot_shell_max` / `p_spin_shell_max` with `eri_threshold * 1e-3` when `nonsep_2pdm` is absent); precomputed `GradShellPairTable` (`hermite_e_1d_into` up to `l+1`, centers, norms, radial bounds), per-shell `cartesian_tuples` and spherical back-transform matrices; added thread-local `GradEriScratch` and `backtransform_quartet_to_cart_into`; switched to `HermiteCoulombTable::compute_into` / `compute_erf_attenuated_into` (tabulated Taylor Boys + stack `l_max <= 3`) and primitive-pair screening; kept `two_electron_gradient_contraction_ref` under `#[cfg(test)]`.
- **Changes (XC gradient, `dft-core/src/grad.rs`):** Identified why Step H batching left `Gradient XC` at `4.17s`: `eval_shell_val_grad_hess` allocated 10 `Vec<f64>` + `cartesian_tuples` per active shell per point (~30M+ heap allocations), `par_chunks` used `.map` allocating ~27 vectors per chunk, and `matvec` ran point-by-point. Replaced with `fold` + `XcGradScratch`, precomputed shell `tuples`, fast `l == 0` path and `[0.0_f64; 28]` stack buffers in `eval_shell_val_grad_hess`, and batched `p x m` `matmul_slice_seq` (`Phi * P`, `vga * P`, and meta `gx/gy/gz * P`).
- **Tests:** `two_electron_gradient_new_vs_old_water_ch3_glycine` (`<= 1e-9`), `xc_gradient_matches_unoptimized_reference_and_finite_diff_water_ch3_glycine` (`<= 1e-10`), `validation-runner --slow`: 41 passed, 0 failed.

| Case (12T) | Before (`3b1a867`, s) | After Step K (s) | Spread (s) | Speedup | `Gradient 2e` (Before -> After, s) | `Gradient XC` (Before -> After, s) |
|---|---:|---:|---:|---:|---:|---:|
| `benzene_b3lyp_force` | `21.7711` | `12.1271` | `0.7159` | `1.80×` | `8.5186 -> 3.7502` *(target `<= 4s`)* | `4.1744 -> 1.4539` *(target `<= 2s`)* |
| `glycine_b3lyp_force` | `14.6702` | `8.2820` | `0.0502` | `1.77×` | `3.6229 -> 1.5536` | `2.9024 -> 1.0956` *(target `<= 2s`)* |

---

## Step L — Erase the Telemetry & I/O Stall

- **Commit:** Step L (parent `9033455`)
- **Root Cause (instrumented on `glycine_b3lyp_sp`):** `sample_system_ram_used_mb` (`powershell`) and `sample_windows_pdh_counters` (`typeperf -sc 1`) ran 0.5–2.4 s subprocesses on the background telemetry thread; `tel_rx.recv_timeout(2s)` blocked `Stage::IoAndLogging` waiting for any in-flight subprocess to finish (`probe_return sample=2 t=2.8305s`, `sample=3 t=4.6159s`), and `probe_cuda_static` (`discover_all_capabilities`) ran synchronously on the main thread inside `Stage::IoAndLogging` (`0.135s` on CUDA).
- **Changes:** Added subprocess-free `compute_backend::current_system_ram_used_mb()` via `GlobalMemoryStatusEx` (Windows) / `/proc/meminfo` (Linux); removed all `Command::new` subprocess spawns (`powershell`, `typeperf`, `nvidia-smi`, `sysctl`) from `telemetry.rs`; moved `probe_hardware_snapshot` onto the background thread; replaced blocking `tel_rx.recv_timeout` with non-blocking `finalize_telemetry_now` reading `Arc<Mutex<TelemetrySamples>>` and abandoning any in-flight probe; added `slow_in_flight_probe_does_not_delay_finalize_over_50ms` test (4 s fake probe, asserts finalize `< 50 ms`).
- **Tests:** `cargo fmt --check`, `cargo clippy --workspace --all-targets --locked -- -D warnings`, `cargo test -p job-runner --lib telemetry` (`3 passed`), `validation-runner --slow` (`41 passed, 0 failed`).

| Case | Before (`9e2432a`, s) | After Step L (s) | Spread (s) | `I/O & logging` (Before -> After, s) |
|---|---:|---:|---:|---:|
| `glycine_b3lyp_sp` (12T) | `6.5206` | `4.2978` | `0.0424` | `0.9515 -> 0.0008` |
| `benzene_b3lyp_force` (12T) | `12.7382` | `10.1235` | `0.2111` | `0.8967 -> 0.0007` |
| `benzene_b3lyp_sp_cuda` (12T) | `7.1519` | `5.2598` | `0.0511` | `0.8866 -> 0.0007` |
| `benzene_rhf_sp_t2` (2T) | `4.2559` | `2.6749` | `0.0333` | `0.5562 -> 0.0036` |

---

## Step M & N — SCF Convergence Audit & Honest PySCF Comparison

- **Commits:** Step M (`bedacb6`), Step N (`93c6ea8`), Final (`e6dcbaa`)
- **Step M:** Documented OpenQC RHF/UHF/DFT defaults (`energy_tol = 1e-8`, `density_rms_tol = 1e-8`, `diis_subspace = 8`, `max_cycles = 128`, `Sad` guess) vs PySCF (`conv_tol = 1e-9`, `conv_tol_grad = 3.16e-5`, `minao`) and Gaussian (`SCF=Tight`: `RMS(dP) < 1e-8`, `dE < 1e-6`). Added `[F,D]` commutator error logging (`| [F,D] = ...`) to SCF cycle lines. Tested DIIS stale-vector pruning and skipping Cycle 1 SAD DIIS push (neither reduced cycles; reverted). Found `glycine` B3LYP takes 14 cycles (vs `benzene` 9, `water` 9) because polar charge relaxation leaves `[F,D] = 9.37e-2` at Cycle 4 and Cycles 12–14 tighten `RMS(dP)` from `4.69e-7` to `2.65e-9` while energy is already within `1.66e-10 Eh` at Cycle 11. Thresholds left unchanged.
- **Step N:** Updated `.github/workflows/benchmark-reference.yml` and `benchmarks/generate_report.py` (`## 5. PySCF Comparison`) to record PySCF integrals, `atom_grid = (99, 590)`, `prune = None`, `conv_tol = 1e-8`, `conv_tol_grad = 1e-5`, `init_guess`, cycle count, final energies, `|ΔE|`, and unmatched settings.
- **Final Clean-Tree Run (`e6dcbaa`):** `io_and_logging <= 0.0040s` across all 14 cases; `validation-runner --slow`: `41 passed, 0 failed`.

---

## Step O & P — CI Diagnosability, AVX2+FMA Dispatch, Split SCF Criteria & Guess Audit

- **Commits:** Step O (`ff0ff66`), Step P (`0d4c254`), Validation refresh (`762edfc`)
- **Step O:** Updated `.github/workflows/benchmark-reference.yml` to run 3 interleaved repeats (median), upload per-case `--timings-json` + `lscpu` + `/proc/cpuinfo` flags (`avx2`, `fma`, `avx512*`) + cache size, and derive `unmatched_settings` dynamically (verified OpenQC uses Treutler-Ahlrichs M4 + Becke 1988 weights, matching PySCF defaults; removed false Stratmann-Scuseria-Frisch claim). Scratch `-C target-cpu=x86-64-v3` build gained `+10.3%` on 1T `eri_jk_build` (`5.08s → 4.61s`), `+10.8%` on 1T `eri_cache_build` (`2.32s → 2.10s`), and `+12.2%–14.4%` on `xc_evaluation`. Added runtime `#[target_feature(enable = "avx2,fma")]` dispatch (`is_x86_feature_detected!`, generic fallback, safety comments) in `two_electron.rs` and `ks.rs`, with AVX2-vs-generic parity tested `≤ 1e-12` (`eri_new_vs_old_kernel_parity`).
- **Step P:** Implemented split SCF convergence defaults: energy-only SP (`RHF`, `UHF`, `ROHF`, `RKS`, `UKS`) uses `|dE| < 1e-9 Eh` and `max|[F,D]| < 1e-5` (no `RMS(dP)` gate); `Force`/`Opt`/`Freq`/`IRC`/`Scan`/`NMR`/post-SCF keep `RMS(dP) < 1e-8` and add `max|[F,D]| < 1e-6`. Logged active criteria in `.log` header and achieved values below `SCF Done:`. Cycle savings across 7 molecules vs old default: `water_b3lyp 9→8`, `benzene_b3lyp 9→8`, `glycine_b3lyp 14→12`, `ch3_uhf 11→10`, `oh_minus_rhf 11→9`, `co_rhf_def2svp 11→9`, `hi_rhf_lanl2dz 9→7` (`dE ≤ 1.57e-11 Eh`, `dMul ≤ 9.08e-7`, `dDip ≤ 2.35e-6 a.u.`, `water Force dGrad = 4.15e-10 Eh/bohr`).
- **Step P7 Guess Audit:** Compared `SAD` against `Core`, `vshift=250`, `vshift=500` across the 7 molecules. Neither `Core` nor `vshift` reduced `benzene` or `glycine` cycles (and both regressed `oh_minus`/`co_def2svp`/`hi_lanl2dz`); kept `SAD` default unchanged.
- **Note on `762edfc` clean-tree benchmark run:** The 2026-12-21 session ran at ~2× lower CPU clock/throughput (timer micro-bench `138.21 ns/call` vs `69.46 ns/call` on 2026-12-16); do not compare wall times across the two dates as a regression.

---

## Step Q, R & S — Calibration Guard, Glycine Clusters & `v0.2.0` Release Prep

- **Commits:** Step Q (`073be4d`), Step R (`a3f0900`), Step S (`ed3ec6d`), Validation refresh (`91c0264`)
- **Step Q:** Added deterministic CPU calibration kernel (`python_matmul_48x48x40`) + timer micro-benchmark + Windows AC/battery/power-plan/MHz recording (`run_benchmarks.py`). Quarantined `vinoth-lenovo-ideapad-2026-12-21-762edfc.json` to `benchmarks/results/invalid/` with `README.md`. `generate_report.py` checks all calibration metrics (`kernel_secs` & `timer_ns_per_call`) and suppresses `faster`/`slower`/`no change` labels when any metric deviates `> 15%` from the machine's best — verified live on `91c0264` (`timer_ns_per_call=140.9148`, `+107.1%` vs best `68.0332`, `CPU=2011/3301 MHz`, `Balanced` plan).
- **Step R (Glycine 2-mer Fallback, `8GB` cached vs `16MB` low-mem):**
  - `glycine_dilute_2 RHF`: `9.99s → 32.56s` (`3.26×`), `|dE| = 3.07e-12 Eh`, peak `482.1 → 145.8 MB`, `ERI/cyc = 2.458s` vs cache build `2.404s` (`1.02×`).
  - `glycine_dilute_2 B3LYP`: `35.99s → 78.14s` (`2.17×`), `|dE| = 1.93e-12 Eh`, peak `2802.3 → 273.9 MB`, `ERI/cyc = 2.576s` vs cache build `2.308s` (`1.12×`).
  - `glycine_dense_2 RHF`: `17.80s → 55.78s` (`3.13×`), `|dE| = 0.00e+00 Eh`, peak `993.9 → 210.9 MB`, `ERI/cyc = 4.238s` vs cache build `4.989s` (`0.85×`).
  - `glycine_dense_2 B3LYP`: `60.05s → 141.48s` (`2.36×`), `|dE| = 0.00e+00 Eh`, peak `3318.3 → 351.8 MB`, `ERI/cyc = 4.656s` vs cache build `4.630s` (`1.01×`).
  - Direct J/K per cycle is `~1.0×` cache build time (`< 3×` trigger), so incremental Fock builds were not needed.
- **Step R8:** Added `OPENQC_NO_AVX2=1` runtime override in `two_electron.rs` and `ks.rs`, plus `generic-no-avx2-tests` and `aarch64-check` CI jobs in `.github/workflows/ci.yml`.
- **Step S:** Bumped workspace and internal crate versions to `0.2.0` (`Cargo.toml`, `Cargo.lock`, `README.md`, `CHANGELOG.md`), added `README.md` `Performance` section and `RELEASE_NOTES_v0.2.0.md`. Verified `release.yml` produces portable archives (no `target-cpu=native`) with `SHA256SUMS.txt`.

---

## Step X — Block-Level Cached J/K Contraction, J-Only Pure DFT & Spin-Pair UHF/UKS

- **Old Path Profile:** `InCoreEriCache::contract_jk` iterated 4 nested loops with per-integral canonical branching and `eri.abs() < 1e-18`, calling `accumulate_jk_8fold` which built an 8-tuple array with `O(8²)` duplicate checking, up to 12 bounds-checked `d.get(...)` calls, and 12 scattered writes into full `n×n` accumulators per integral. Pure functionals (`BLYP`, `PBE`, `SVWN5`, `TPSS`) computed and discarded `K`; `UHF`/`UKS` scanned the cache twice.
- **Changes:**
  - `molecular-integrals/src/two_electron.rs`: Replaced inner loop with block-level contraction for off-diagonal shell quartets (`i != j && k != l && !(i == k && j == l)`): pre-scaled density sub-block gathers (`2.0` on `d_ij`/`d_kl`), contiguous local block accumulators, unit-stride `d` inner loops under existing `AVX2+FMA` runtime dispatch (`unsafe` only in dispatch wrappers with `SAFETY:` comments), `(s,s,s,s)` scalar fast path, stack `[f64; 36]` path for `ni, nj, nk, nl <= 6`, half-symmetric accumulation symmetrized once per cycle, block-integral-balanced chunking, and per-chunk cancellation checks. Added `contract_j` and `contract_jk_spin_pair`. Kept `contract_jk_reference` under `#[cfg(test)]`.
  - `dft-core/src/ks.rs`: Pure functionals call `contract_j`; `UKS` calls `contract_jk_spin_pair` in one pass.
  - `scf-core/src/uhf.rs`: `UHF` calls `contract_jk_spin_pair` in one pass.
- **Tests:** `step_x_cached_jk_contraction_parity` (`≤ 1e-12` relative max norm on water, benzene, CH3, glycine; conventional & `omega=0.2` RSH caches): passed. `validation-runner --slow`: `41 passed, 0 failed, 0 error, 0 pending_ref`.

| Case (`6-31G(d)`, 4T, same session) | Before `contract` (s) | After `contract` (s) | Before `ns/int/cyc` | After `ns/int/cyc` | Speedup |
|---|---:|---:|---:|---:|---:|
| `benzene_rhf` | `1.4516` | `0.5486` | `11.229` | `4.244` | `2.65×` |
| `benzene_b3lyp` | `1.5128` | `0.5428` | `13.166` | `4.724` | `2.79×` |
| `glycine_b3lyp` | `3.9862` | `0.4689` | `47.980` | `5.644` | `8.50×` |
| `glycine_dilute_2_b3lyp` | `8.3850` | `2.8370` | `21.991` | `7.441` | `2.96×` |
| `glycine_dense_2_b3lyp` | `19.4854` | `5.8988` | `20.712` | `6.270` | `3.30×` |

- **Targets:** `glycine_dense_2` contraction `3.30×` lower (**met**, target `≥ 3×`). `benzene` 4T `4.244 ns/int/cyc` (RHF) / `4.724` (B3LYP) — just above `4.0 ns/int/cyc` on this laptop run (which overlapped `validation-runner` compilation).

---

## Step Y & Z — AO Evaluation Optimization, Cache Visibility, Workflow Fix & ROHF Single-Pass

- **Workflow Diff Root Cause:** `benchmark-reference.yml` omitted `%mem` (unlike `runtime-diagnostics.yml` which set `%mem=8GB`). Without `%mem`, `RuntimeResourceBudget` falls back to 50% of host RAM and `ao_cache_budget_bytes = effective_ram_bytes / 4` (1/8 of host RAM), pushing unpruned `(99, 590)` benzene B3LYP into recompute mode. Also `AoValuesOnGrid` used `stage_timers::scope` instead of `parallel_scope` + `thread_busy_scope`, making `busy_secs` appear equal to `wall_secs`.
- **Changes:**
  - `quantum-types/src/stage_timers.rs`: Added `ao_cache_used`, `ao_cache_cached_batches`, `ao_cache_total_batches`, `ao_cache_needed_bytes`, `ao_cache_budget_bytes`, `eri_cache_used`, `eri_cache_needed_bytes`, `eri_cache_budget_bytes` JSON fields and log lines.
  - `molecular-integrals/src/two_electron.rs`: Recorded ERI cache decision (`record_eri_cache_decision`).
  - `dft-core/src/ks.rs`: Added `PrecompShell`/`PrecompPrim` (precomputing `coeff_norm`, `two_exp`, `min_exp` shell skip at `min_exp * r2 > 41.5`) and straight-line `s`/`p`/`d` fast paths in `eval_shell_and_grad_fast`, shared by both cached precompute and recompute paths. Switched `AoValuesOnGrid` to `parallel_scope` + `thread_busy_scope`. Kept old `eval_shell_and_grad` under `#[cfg(test)]`.
  - `scf-core/src/rohf.rs`: Switched ROHF from 3× `contract_jk` calls (`p_tot`, `pa`, `pb`) to 1× `contract_jk_spin_pair(&pa, &pb)`.
  - `.github/workflows/benchmark-reference.yml`: Added `%mem=8GB` and a failing check if any ERI or AO cache is disabled/partial.
  - `DIAGNOSTICS.md`: Documented why `OPENQC_FTZ` and `OPENQC_RHO_CUTOFF` stay default off.
- **Tests:** `step_y_ao_kernel_parity_and_cache_log_lines` (`≤ 1e-14` relative on water, benzene, glycine, CH3, CO/def2-SVP spherical, plus cache log lines): passed (`0.01 s`). `validation-runner --slow`: `41 passed, 0 failed, 0 error, 0 pending_ref`.

| Case (same session) | Before `ao_wall` (s) | After `ao_wall` (s) | After `ao_busy` (s) | AO Speedup | Total (Before → After, s) |
|---|---:|---:|---:|---:|---:|
| `benzene_b3lyp_sp_4t` | `3.5868` | `0.7068` | `2.8055` | **`5.07×`** | `12.0571 → 9.1126` |
| `benzene_b3lyp_sp_12t` | `1.7471` | `0.4225` | `5.0003` | **`4.14×`** | `7.6831 → 6.6744` |
| `glycine_b3lyp_sp_4t` | `2.0103` | `0.4832` | `1.8580` | **`4.16×`** | `8.8059 → 7.5865` |
| `glycine_b3lyp_sp_12t` | `1.2019` | `0.3384` | `3.8630` | **`3.55×`** | `5.7631 → 5.0209` |
| `benzene_b3lyp_force_12t` | `1.6520` | `0.4192` | `4.9475` | **`3.94×`** | `17.4474 → 16.8618` |

- **Recompute Path (`benzene_b3lyp_recompute_4t`, `%mem=16MB`, `ao_used=false` 14/1764 batches, `eri_used=false`):** `xc_busy=29.9735 s` vs cached `20.0086 s` over 8 cycles → extra AO recompute cost **`1.246 core-s / cycle`** (`0.44×` of cached AO build `2.8055 core-s`, target `≤ 1.5×` **met**).

---

## Step AC — XC Gradient Precomputed `s`/`p`/`d` Fast Paths & AVX2 Dispatch (`v0.2.1`)

- **Changes (`dft-core/src/grad.rs`):** Added `PrecompGradShell`/`PrecompGradPrim` (precomputing `coeff_norm`, `two_exp`, `four_exp2`, and `min_exp * r2 > 41.5` skip), exact straight-line `s`/`p`/`d` value+gradient+Hessian fast paths in `eval_shell_val_grad_hess_fast`, and `#[target_feature(enable = "avx2,fma")]` batch dispatch (`eval_batch_ao_val_grad_hess_avx2` using `crate::ks::has_avx2_fma()`). Kept old `eval_ao_val_grad_hess` / `eval_shell_val_grad_hess` under `#[cfg(test)]`.
- **Tests:** `step_ac_grad_ao_hess_parity_including_spherical` (`≤ 1e-12` relative on water, CH3, glycine, CO/`def2-SVP` spherical): passed (`0.01 s`). `validation-runner --slow`: `41 passed, 0 failed, 0 error, 0 pending_ref`.

| Case (12T, same session) | Before `grad_xc` (s) | After `grad_xc` (s) | Speedup | Total (Before → After, s) |
|---|---:|---:|---:|---:|
| `benzene_b3lyp_force_12t` | `2.2227` | `1.7386` | `1.28×` | `16.3248 → 16.1862` |
| `glycine_b3lyp_force_12t` | `1.5955` | `1.1123` | `1.43×` | `10.4941 → 9.7833` |

- **Target note:** `benzene` 12T `grad_xc = 1.7386 s` (above the `0.8 s` target on this laptop run; sub-timers for AO vs `matmul` vs Becke weight grad remain open for further profiling).

---

## Valid Laptop Run — `149955d` (`v0.2.2`, High Performance, Full Clock)

- **Results file:** `benchmarks/results/vinoth-lenovo-ideapad-2026-12-22-149955d.json` (`git_dirty: false`)
- **Power & calibration:** `High performance` (`AC=True`, `3301/3301 MHz`). Pre-suite `kernel=0.1513 s` / `timer=65.94 ns/call`; in-suite `0.1504 s` / `65.82 ns/call`; post-suite `0.1541 s` (`+1.81%`) / `65.96 ns/call` (`+0.03%`). No throttling.
- **Timer overhead micro-bench:** `65.80 ns/call × 157 calls = 0.000010 s` on `benzene_b3lyp_sp` (`0.0003%`).
- **Caches:** `eri_cache_used = true` on all 14 cases; `ao_cache_used = true` on all 4 DFT cases.
- **Key medians (12T vs `873d8f3` / `e6dcbaa`):** `water_rhf_sp 0.0337 s` (`62.47×` / `1.30×`), `benzene_rhf_sp 0.7886 s` (`45.18×` / `1.46×`), `benzene_b3lyp_sp 4.0268 s` (`10.96×` / `1.50×`), `benzene_b3lyp_force 9.6747 s` (`6.09×` / `1.12×`), `glycine_b3lyp_sp 3.1487 s` (`—` / `1.51×`), `glycine_b3lyp_force 6.1866 s` (`—` / `1.20×`).
- **Targets now met on full clock:** `benzene_rhf_sp_t4` cached contraction `0.297 s` (`2.30 ns/int/cyc`, target `≤ 4.0`); `glycine_b3lyp_sp` (12T) `ao_values_on_grid = 0.217 s` (target `≤ 0.30 s`). Zero regressions vs `e6dcbaa`.
